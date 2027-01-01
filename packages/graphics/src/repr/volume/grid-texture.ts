/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 * @author Alexander Rose <alexander.rose@weirdbyte.de>
 */

import type { Vec3 } from '@molstar/core/math/linear-algebra';
import type { RuntimeContext } from '@molstar/core/task';
import type { GraphicsContext } from '@molstar/graphics/gl/context';
import type { Texture } from '@molstar/graphics/gl/texture';
import type { Grid } from '@molstar/model/model/volume';
import { createGridLayers } from './util.js';

/** What the values of a grid's texture are stored as: 1, 4 or 2 bytes a cell */
export type GridTextureType = 'byte' | 'float' | 'halfFloat';

/** A holder's reference to a grid's texture (`acquireGridTexture`) */
export interface GridTexture {
  /** the values normalized by the grid's min and max, one channel, a texel a cell, x fastest, filtered linearly */
  readonly texture: Texture;
  /** Destroys the texture when it was the last holder; idempotent */
  readonly release: () => void;
}

type Entry = {
  readonly texture: Texture;
  holders: number;
  /** the fill under way, undefined once the texture holds the grid */
  filling: Promise<void> | undefined;
};

/** Gone with their context (a restore or a backend switch gives another): its holders acquire the new one's */
const contextEntries = new WeakMap<GraphicsContext, WeakMap<Grid, Map<GridTextureType, Entry>>>();

function getEntries(graphics: GraphicsContext, grid: Grid) {
  let grids = contextEntries.get(graphics);
  if (!grids) contextEntries.set(graphics, (grids = new WeakMap()));
  let entries = grids.get(grid);
  if (!entries) grids.set(grid, (entries = new Map()));
  return entries;
}

function createTexture(graphics: GraphicsContext, type: GridTextureType) {
  switch (type) {
    case 'byte':
      return graphics.resources.texture('volume-uint8', 'r', 'ubyte', 'linear');
    case 'halfFloat':
      return graphics.resources.texture('volume-float16', 'r', 'fp16', 'linear');
    case 'float':
      return graphics.resources.texture('volume-float32', 'r', 'float', 'linear');
  }
}

/** Whether `acquireGridTexture` has the texture already, filled */
export function hasGridTexture(graphics: GraphicsContext, grid: Grid, type: GridTextureType) {
  const entry = contextEntries.get(graphics)?.get(grid)?.get(type);
  return !!entry && !entry.filling;
}

/** About the cells converted between two looks at the time: about a millisecond of them */
const FillCells = 1 << 18;

/** Writes the grid's values a few layers at a time, yielding between them; no array of the whole grid is made */
async function fill(runtime: RuntimeContext, texture: Texture, grid: Grid, type: GridTextureType) {
  const [width, height, depth] = grid.cells.space.dimensions as Vec3;
  const count = Math.max(1, Math.floor(FillCells / (width * height)));
  const layers = createGridLayers(grid, type, Math.min(count, depth));
  texture.define(width, height, depth);
  for (let z = 0; z < depth; z += count) {
    const n = Math.min(count, depth - z);
    texture.loadLayers!(layers(z, n), z, n);
    if (runtime.shouldUpdate) await runtime.update({ message: 'Filling volume texture', current: z + n, max: depth });
  }
}

function hold(entries: Map<GridTextureType, Entry>, type: GridTextureType, entry: Entry): GridTexture {
  let released = false;
  return {
    texture: entry.texture,
    release: () => {
      if (released) return;
      released = true;
      entry.holders -= 1;
      if (entry.holders > 0) return;
      if (entries.get(type) === entry) entries.delete(type);
      entry.texture.destroy();
    },
  };
}

/**
 * The 3d texture of `grid` on `graphics` as `type`, one for all that draw it: made by the first to ask, awaited by those
 * that ask while it is filled, let go by the last to release it. A fill that is aborted or fails leaves none: who asked
 * for it gets the error, another who waits fills its own. The caller checked that the context has 3d textures of the
 * grid's size and `type`
 */
export async function acquireGridTexture(
  runtime: RuntimeContext,
  graphics: GraphicsContext,
  grid: Grid,
  type: GridTextureType,
): Promise<GridTexture> {
  const entries = getEntries(graphics, grid);
  for (let entry = entries.get(type); entry; entry = entries.get(type)) {
    // held while it is waited for, so that it stays when the others let go meanwhile
    entry.holders += 1;
    if (!entry.filling) return hold(entries, type, entry);
    try {
      await entry.filling;
      return hold(entries, type, entry);
    } catch {
      // whose fill it was has the error, and has dropped the entry
    }
  }

  const texture = createTexture(graphics, type);
  const entry: Entry = { texture, holders: 1, filling: undefined };
  entry.filling = fill(runtime, texture, grid, type);
  entries.set(type, entry);
  try {
    await entry.filling;
    entry.filling = undefined;
    return hold(entries, type, entry);
  } catch (e) {
    entries.delete(type);
    texture.destroy();
    throw e;
  }
}

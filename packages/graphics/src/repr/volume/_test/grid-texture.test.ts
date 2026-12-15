/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

import { describe, expect, it, vi } from 'vitest';
import { Mat4, Tensor } from '@molstar/core/math/linear-algebra';
import { RuntimeContext } from '@molstar/core/task';
import { ParamDefinition as PD } from '@molstar/core/util/param-definition';
import type { GraphicsContext } from '@molstar/graphics/gl/context';
import { CustomProperties } from '@molstar/model/model/custom-property';
import type { Grid, Volume } from '@molstar/model/model/volume';
import { Theme } from '@molstar/graphics/theme/theme';
import { DirectVolumeParams, DirectVolumeVisual } from '../direct-volume.js';
import { acquireGridTexture } from '../grid-texture.js';
import { createVolumeTexture3d } from '../util.js';

function createGrid(dimensions = [3, 4, 5]): Grid {
  const space = Tensor.Space(dimensions, [2, 1, 0], Float32Array);
  const data = space.create();
  for (let i = 0; i < data.length; ++i) data[i] = i;
  return {
    transform: { kind: 'matrix', matrix: Mat4.identity() },
    cells: Tensor.create(space, Tensor.Data1(data)),
    stats: { min: 0, max: data.length - 1, mean: 0, sigma: 1 },
  } as Grid;
}

/** A context whose textures keep what is written to them */
function createGraphics() {
  const textures: { written: number[]; destroy: ReturnType<typeof vi.fn> }[] = [];
  const graphics = {
    capabilities: { texture3d: true, halfFloatTexture: true },
    resources: {
      limits: { max3dTextureSize: 2048 },
      ownsTexture: (t: never) => textures.includes(t),
      texture: () => {
        let layer = 0;
        const texture = {
          getWidth: () => 1,
          getHeight: () => 1,
          getDepth: () => 1,
          written: [] as number[],
          define: (w: number, h: number) => (layer = w * h),
          loadLayers: (data: ArrayLike<number>, z: number, count: number) => {
            expect(data.length).toBe(layer * count);
            for (let i = 0; i < data.length; ++i) texture.written[z * layer + i] = data[i];
          },
          destroy: vi.fn(),
        };
        textures.push(texture);
        return texture;
      },
    },
  } as unknown as GraphicsContext;
  return { graphics, textures };
}

/** A runtime that yields at every look until it is let go on or aborted */
function createPaused() {
  let resume!: () => void;
  let abort!: (e: unknown) => void;
  const gate = new Promise<void>((resolve, reject) => ((resume = resolve), (abort = reject)));
  const runtime = { shouldUpdate: true, isSynchronous: false, update: () => gate } as RuntimeContext;
  return { runtime, resume, abort };
}

const sync = RuntimeContext.Synchronous;

describe("a grid's shared texture", () => {
  it('is filled in layers with the values of the whole array', async () => {
    // more cells than a fill converts at once, and layers that do not divide into them
    const grid = createGrid([300, 200, 37]);
    const { graphics, textures } = createGraphics();
    for (const type of ['byte', 'halfFloat', 'float'] as const) {
      await acquireGridTexture(sync, graphics, grid, type);
      const { array } = createVolumeTexture3d({ grid } as any, type);
      const { written } = textures[textures.length - 1];
      expect(written.length).toBe(array.length);
      expect(written.every((v, i) => v === array[i])).toBe(true);
    }
  });

  it('is one for a context, grid and type, let go with its last holder', async () => {
    const { graphics, textures } = createGraphics();
    const grid = createGrid();
    const a = await acquireGridTexture(sync, graphics, grid, 'halfFloat');
    const b = await acquireGridTexture(sync, graphics, grid, 'halfFloat');
    expect(b.texture).toBe(a.texture);
    const others = [
      await acquireGridTexture(sync, graphics, grid, 'byte'),
      await acquireGridTexture(sync, graphics, createGrid(), 'halfFloat'),
      await acquireGridTexture(sync, createGraphics().graphics, grid, 'halfFloat'),
    ];
    for (const o of others) expect(o.texture).not.toBe(a.texture);

    a.release();
    a.release();
    expect(a.texture.destroy).not.toHaveBeenCalled();
    b.release();
    expect(a.texture.destroy).toHaveBeenCalledTimes(1);
    // made again after
    const c = await acquireGridTexture(sync, graphics, grid, 'halfFloat');
    expect(c.texture).not.toBe(a.texture);
    expect(textures.length).toBe(4);
  });

  it('is filled once for those that ask meanwhile, and stays for them when the first lets go', async () => {
    const { graphics, textures } = createGraphics();
    const grid = createGrid();
    const { runtime, resume } = createPaused();
    const first = acquireGridTexture(runtime, graphics, grid, 'byte');
    const second = acquireGridTexture(sync, graphics, grid, 'byte');
    void first.then((t) => t.release());
    resume();
    const held = await second;
    expect(textures.length).toBe(1);
    expect(textures[0].destroy).not.toHaveBeenCalled();
    held.release();
    expect(textures[0].destroy).toHaveBeenCalledTimes(1);
  });

  it('is dropped by a fill aborted, and filled again by one who waited', async () => {
    const { graphics, textures } = createGraphics();
    const grid = createGrid();
    const { runtime, abort } = createPaused();
    const first = acquireGridTexture(runtime, graphics, grid, 'byte');
    const others = [0, 1].map(() => acquireGridTexture(sync, graphics, grid, 'byte'));
    abort(new Error('aborted'));
    await expect(first).rejects.toThrow('aborted');
    const [a, b] = await Promise.all(others);
    expect(a.texture).toBe(b.texture);
    expect(textures.length).toBe(2);
    expect(textures[0].destroy).toHaveBeenCalledTimes(1);
    a.release();
    b.release();
    expect(textures[1].destroy).toHaveBeenCalledTimes(1);
  });

  describe('of direct volumes', () => {
    const props = PD.getDefaultValues(DirectVolumeParams);
    const createVolume = (grid: Grid): Volume => ({
      grid,
      instances: [{ transform: Mat4.identity() }],
      sourceData: { kind: 'test', name: 'test', data: {} } as never,
      customProperties: new CustomProperties(),
      _propertyData: Object.create(null),
      _localPropertyData: Object.create(null),
    });

    it('is one, of the data type drawn, let go as they are', async () => {
      const { graphics, textures } = createGraphics();
      const volume = createVolume(createGrid());
      const visuals = [DirectVolumeVisual(0), DirectVolumeVisual(1)];
      const draw = (i: number, dataType: 'byte' | 'halfFloat') =>
        visuals[i].createOrUpdate(
          { graphics, runtime: sync },
          Theme.createEmpty(),
          { ...props, dataType },
          {
            volume,
            key: 0,
          },
        );
      const alive = () => textures.filter((t) => t.destroy.mock.calls.length === 0).length;
      await draw(0, 'byte');
      await draw(1, 'byte');
      expect(textures.length).toBe(1);
      await draw(0, 'halfFloat');
      expect(alive()).toBe(2);
      await draw(1, 'halfFloat');
      expect(textures.length).toBe(2);
      expect(alive()).toBe(1);
      for (const v of visuals) v.destroy();
      expect(alive()).toBe(0);
    });

    it('is let go when it arrives after its visual was destroyed', async () => {
      const { graphics, textures } = createGraphics();
      const { runtime, resume } = createPaused();
      const visual = DirectVolumeVisual(0);
      const volume = createVolume(createGrid());
      const made = visual.createOrUpdate({ graphics, runtime }, Theme.createEmpty(), props, { volume, key: 0 });
      visual.destroy();
      resume();
      await made;
      expect(visual.renderObject).toBeUndefined();
      expect(textures.map((t) => t.destroy.mock.calls.length)).toEqual([1]);
    });
  });
});

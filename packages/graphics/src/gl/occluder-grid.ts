/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author Alexander Rose <alexander.rose@weirdbyte.de>
 */

import { getLodFadeWidths } from './lod-range.js';
import type { Vec3 } from '@molstar/core/math/linear-algebra/3d/vec3';
import type { ValueCell } from '@molstar/core/util/value-cell';
import { type ClipStorageValues, isSameStorageClip } from './clip-storage.js';
import type { GraphicsContext } from './context.js';

/**
 * What an object's content hides, as optical densities (1/Å) on a grid over its box (`dimensions` cells, x fastest):
 * the depth pyramid primed from it (`HiZPass.setOccluder`), a ray's depth where its optical depth reaches the
 * occlusion's threshold, so the GPU's occlusion holds through the gaps between molecules (the pyramid's farthest depth
 * otherwise their background)
 */
export interface OccluderGrid {
  readonly min: Vec3;
  readonly max: Vec3;
  readonly dimensions: readonly [number, number, number];
  readonly density: Float32Array;
  /** its state of `density` where the array is written in place (a new version each time) */
  readonly version?: number;
  /**
   * what changed from version `from` (the same `density`): the boxes of cells written, `[x0, y0, z0, x1, y1, z1)` six a
   * box: its upload those cells' alone where the last uploaded is that version
   */
  readonly update?: { readonly from: number; readonly boxes: Int32Array };
}

/** per object's state (its render object's and renderable's, the same object: a merged object's values copied) its grid */
const grids = new WeakMap<object, OccluderGrid>();
/** per object's state what it draws: the same object for those that draw the same (a list's representations) */
const contents = new WeakMap<object, object>();

/** `grid` the occluder of the object of `state` (`GraphicsRenderObject.state`; none: none) */
export function setOccluderGrid(state: object, grid: OccluderGrid | undefined) {
  if (grid) grids.set(state, grid);
  else grids.delete(state);
}

/**
 * What the object of `state` draws (a list), with a grid or none: the grid of one hides where they together draw it
 * (`getSceneOccluder`); none: what its own grid is of alone
 */
export function setOccluderContent(state: object, content: object | undefined) {
  if (content) contents.set(state, content);
  else contents.delete(state);
}

/**
 * An object's distance range (`uLodRange` as distances: min, max, overlap; no max where 0), and whether its instances
 * fade whole
 */
export interface OccluderLod {
  readonly lod: ArrayLike<number>;
  readonly byInstance: boolean;
  /** the overlap before the max where not that after the min (`getLodFadeWidths`) */
  readonly fadeOut?: number;
}

/** a min or a max past every distance of a scene (Å; `VisualBands.BehindCamera`, `BaseGeometry.UnboundedLodMax`) */
const Unbounded = 1e5;

/**
 * The distances from the camera plane (near, far) the content of a grid is drawn whole at by the objects of `lods`:
 * what their ranges leave out hides nothing. Ranges that hand over (`VisualBands.handOver`) are one; of several apart
 * the longest. By instances every distance or none: a copy is drawn or not by its center, and one not drawn reaches
 * into the distances others are drawn at, by its size, not known here; so none across the two ways to fade either
 */
export function getOccluderRange(lods: readonly OccluderLod[]): [near: number, far: number] | undefined {
  if (lods.some(({ lod }) => lod[0] === 0 && lod[1] === 0)) return [0, Infinity];
  const byFragment = joinRanges(lods.filter((l) => !l.byInstance));
  if (byFragment && byFragment[0] <= 0 && byFragment[1] === Infinity) return [0, Infinity];
  const byInstance = joinRanges(lods.filter((l) => l.byInstance));
  if (byInstance && byInstance[0] <= -Unbounded && byInstance[1] === Infinity) return [0, Infinity];
  return byFragment && [Math.max(0, byFragment[0]), byFragment[1]];
}

/** The longest range from the camera plane on that `lods` draw whole, one after another */
function joinRanges(lods: readonly OccluderLod[]): [near: number, far: number] | undefined {
  const ranges = lods
    .map(({ lod, fadeOut }) => ({
      min: lod[0],
      max: lod[1] > 0 && lod[1] < Unbounded ? lod[1] : Infinity,
      fadeIn: Math.max(0, lod[2]),
      fadeOut: Math.max(0, fadeOut ?? lod[2]),
    }))
    .sort((a, b) => a.min - b.min);
  let best: [number, number] | undefined;
  for (let i = 0; i < ranges.length; ++i) {
    let { max, fadeOut } = ranges[i];
    for (let j = i + 1; j < ranges.length; ++j) {
      const next = ranges[j];
      // whole past the last: from where the last begins to fade, the next's fade in done by the last's end
      const eps = 1e-4 * Math.max(1, Math.abs(next.min));
      if (next.min > max - fadeOut + eps || next.min + next.fadeIn > max + eps) continue;
      if (next.max - next.fadeOut > max - fadeOut) {
        max = next.max;
        fadeOut = next.fadeOut;
      }
    }
    const range: [number, number] = [ranges[i].min + ranges[i].fadeIn, max - fadeOut];
    if (range[1] > Math.max(0, range[0]) && (!best || isLonger(range, best))) best = range;
  }
  return best;
}

function isLonger(a: readonly [number, number], b: readonly [number, number]) {
  if (a[1] === Infinity && b[1] === Infinity) return a[0] < b[0];
  return a[1] - Math.max(0, a[0]) > b[1] - Math.max(0, b[0]);
}

/** What an object is asked by `getSceneOccluder`: a renderable's */
export interface OccluderObject {
  readonly state: object;
  readonly values: ClipStorageValues & {
    readonly uLodRange: ValueCell<ArrayLike<number>>;
    readonly dLodFadeInstance: ValueCell<boolean>;
  };
}

export interface SceneOccluder {
  readonly grid: OccluderGrid;
  /** of an object it is of: its clip objects (what they remove hides nothing) */
  readonly clip?: ClipStorageValues;
  readonly range: readonly [near: number, far: number];
}

/** `range` (`uLodRange`) as distances in a view of `layerScale`, none where not known */
function getOccluderLod(range: ArrayLike<number>, byInstance: boolean, layerScale?: number): OccluderLod | undefined {
  if (!range[3] || (range[0] === 0 && range[1] === 0)) return { lod: range, byInstance };
  if (!layerScale) return;
  const k = 1 / layerScale;
  const [fadeIn, fadeOut] = getLodFadeWidths(range[0], range[1], range[2], 'screen');
  return { lod: [range[0] * k, range[1] * k, fadeIn * k], fadeOut: fadeOut * k, byInstance };
}

/**
 * What `objects` (those that hide: visible, wholly opaque, at rest) hide: of the contents with a grid
 * (`setOccluderContent`), each cut by the same clip objects, the one drawn whole over the most distances (the first of
 * several alike). `every`: only one drawn at every distance. `layerScale`: the view's (`LodView.layerScale`), none:
 * objects with a range by size on screen are not known to hide
 */
export function getSceneOccluder(
  objects: Iterable<OccluderObject>,
  every = false,
  layerScale?: number,
): SceneOccluder | undefined {
  const groups: { content: object; clip: ClipStorageValues; grid?: OccluderGrid; lods: OccluderLod[] }[] = [];
  for (const { state, values } of objects) {
    const grid = grids.get(state);
    const content = contents.get(state) ?? grid;
    if (!content) continue;
    let group = groups.find((g) => g.content === content && isSameStorageClip(g.clip, values));
    if (!group) groups.push((group = { content, clip: values, lods: [] }));
    group.grid ??= grid;
    const lod = getOccluderLod(values.uLodRange.ref.value, values.dLodFadeInstance.ref.value, layerScale);
    if (lod) group.lods.push(lod);
  }
  let best: SceneOccluder | undefined;
  for (const { grid, clip, lods } of groups) {
    const range = grid && getOccluderRange(lods);
    if (!range || (every && (range[0] > 0 || range[1] < Infinity))) continue;
    if (!best || isLonger(range, best.range)) best = { grid, clip, range };
  }
  return best;
}

export function getOccluderGrid(state: object): OccluderGrid | undefined {
  return grids.get(state);
}

/** whether `graphics` primes its occlusion from a grid (`HiZPass.setOccluder`: WebGPU's): one worth computing */
export function usesOccluderGrid(graphics: GraphicsContext | undefined) {
  return graphics?.capabilities.backend === 'webgpu';
}

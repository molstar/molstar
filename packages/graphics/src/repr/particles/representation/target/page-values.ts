/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author Alexander Rose <alexander.rose@weirdbyte.de>
 */

import { GridPositions } from '@molstar/core/math/geometry/grid-positions';
import type { Box3D } from '@molstar/core/math/geometry/primitives/box3d';
import { Vec3 } from '@molstar/core/math/linear-algebra/3d/vec3';
import type { ParticleList } from '@molstar/model/model/particles/particle-list';
import type { ParticleTiles } from '@molstar/model/model/particles/particle-tiles';

// The values (positions, rotations) of a store page's particles as uploaded, and what its record says of them: its
// grid and its box.

/** The values of a store: one format for all its pages (the first list's) */
export interface PageStoreFormat {
  readonly positions: 'grid' | 'float32';
  readonly rotations: 'none' | 'float32' | 'snorm16';
}

/** A page's values as uploaded: views of its list's arrays (their format the store's) or converted copies */
export interface PageValues {
  /** two words a particle (a grid's) or three (float32) */
  readonly positions: Uint32Array | Float32Array;
  readonly rotations?: Float32Array | Int16Array;
}

/** the format of `list`'s own values */
export function getFormat(list: ParticleList): PageStoreFormat {
  return {
    positions: GridPositions.is(list.coordinates) ? 'grid' : 'float32',
    rotations: !list.rotations ? 'none' : list.rotations instanceof Int16Array ? 'snorm16' : 'float32',
  };
}

/**
 * The format of a store of all of `lists` (a list with templates': its top list's and its templates', set before its
 * first is added): the positions the largest list's (the others converted), the rotations the first list's with
 * rotations (a list without them its identities)
 */
export function getStoreFormatOf(lists: readonly ParticleList[]): PageStoreFormat {
  let largest = lists[0];
  for (const l of lists) if (l.count > largest.count) largest = l;
  const rotated = lists.find((l) => l.rotations);
  return {
    positions: getFormat(largest).positions,
    rotations: rotated ? getFormat(rotated).rotations : 'none',
  };
}

const Snorm = 32767;

/** particles `[lo, hi)`'s values in `format`: views of the list's where its format is the store's, else converted */
export function getPageValues(list: ParticleList, format: PageStoreFormat, lo: number, hi: number): PageValues {
  const { coordinates, rotations } = list;
  let positions: Uint32Array | Float32Array;
  if (format.positions === 'grid') {
    // a list of float positions on a grid of its own (its record's origin and step)
    const grid = GridPositions.is(coordinates) ? coordinates : getOwnGrid(list);
    positions = grid.data.subarray(lo * 2, hi * 2);
  } else if (GridPositions.is(coordinates)) {
    positions = new Float32Array((hi - lo) * 3);
    const v = Vec3();
    for (let i = lo; i < hi; ++i) {
      GridPositions.get(coordinates, i, v);
      positions.set(v, (i - lo) * 3);
    }
  } else {
    positions = coordinates.subarray(lo * 3, hi * 3);
  }
  let rot: Float32Array | Int16Array | undefined;
  if (format.rotations === 'snorm16') {
    rot = rotations
      ? rotations instanceof Int16Array
        ? rotations.subarray(lo * 4, hi * 4)
        : Int16Array.from(rotations.subarray(lo * 4, hi * 4), (x) => Math.round(Math.max(-1, Math.min(1, x)) * Snorm))
      : identityRotations(hi - lo, true);
  } else if (format.rotations === 'float32') {
    rot = rotations
      ? rotations instanceof Float32Array
        ? rotations.subarray(lo * 4, hi * 4)
        : Float32Array.from(rotations.subarray(lo * 4, hi * 4), (x) => x / Snorm)
      : identityRotations(hi - lo, false);
  } else if (rotations) {
    throw new Error('particle page store: a list with rotations in a store without');
  }
  return { positions, rotations: rot };
}

/** a float list's positions on a grid of its own (made once a list) */
const ownGrids = new WeakMap<ParticleList, GridPositions>();
function getOwnGrid(list: ParticleList) {
  let grid = ownGrids.get(list);
  if (!grid) ownGrids.set(list, (grid = GridPositions.fromFloat(list.coordinates as Float32Array)));
  return grid;
}

function identityRotations(n: number, snorm: boolean) {
  const out = snorm ? new Int16Array(n * 4) : new Float32Array(n * 4);
  for (let i = 0; i < n; ++i) out[i * 4 + 3] = snorm ? Snorm : 1;
  return out;
}

/** the list's grid's origin and step into record `o` (a step 0 for float positions) */
export function writeGrid(list: ParticleList, f: Float32Array, o: number) {
  const coordinates = list.coordinates;
  const grid = GridPositions.is(coordinates) ? coordinates : ownGrids.get(list);
  f[o] = grid ? grid.origin[0] : 0;
  f[o + 1] = grid ? grid.origin[1] : 0;
  f[o + 2] = grid ? grid.origin[2] : 0;
  f[o + 3] = grid ? grid.step : 0;
}

/**
 * The box of a deferred list's page `[lo, hi)` (its particles not read): its tiles' centers' boxes' union (the
 * directory's, those whose particles it holds: conservative); `tile` the first of them to look at, the next page's
 * returned
 */
export function writeTilesBox(
  directory: NonNullable<ReturnType<typeof ParticleTiles.getDirectory>>,
  tile: number,
  lo: number,
  hi: number,
  f: Float32Array,
  o: number,
) {
  const { ranges, boxes } = directory;
  const tiles = ranges.length / 3;
  let t = tile;
  while (t < tiles && ranges[t * 3 + 1] + ranges[t * 3 + 2] <= lo) t += 1;
  const next = t;
  const box = [Infinity, Infinity, Infinity, -Infinity, -Infinity, -Infinity];
  for (; t < tiles && ranges[t * 3 + 1] < hi; ++t) {
    for (let a = 0; a < 3; ++a) {
      box[a] = Math.min(box[a], boxes[t * 6 + a]);
      box[3 + a] = Math.max(box[3 + a], boxes[t * 6 + 3 + a]);
    }
  }
  for (let a = 0; a < 3; ++a) {
    f[o + 8 + a] = box[a];
    f[o + 12 + a] = box[3 + a];
  }
  return next;
}

/** `box` as a record's box (at `o`) */
export function writeGivenBox(box: Box3D, f: Float32Array, o: number) {
  f[o + 8] = box.min[0];
  f[o + 9] = box.min[1];
  f[o + 10] = box.min[2];
  f[o + 12] = box.max[0];
  f[o + 13] = box.max[1];
  f[o + 14] = box.max[2];
}

/** the extent of a page's positions into its record's box (a grid's steps' extent, then placed) */
export function writeBox(
  positions: Uint32Array | Float32Array,
  format: PageStoreFormat,
  f: Float32Array,
  o: number,
  n: number,
) {
  const min = [Infinity, Infinity, Infinity];
  const max = [-Infinity, -Infinity, -Infinity];
  if (format.positions === 'grid') {
    const w = positions as Uint32Array;
    let x0 = Infinity,
      y0 = Infinity,
      z0 = Infinity,
      x1 = -Infinity,
      y1 = -Infinity,
      z1 = -Infinity;
    for (let j = 0; j < n; ++j) {
      const w0 = w[j * 2];
      const w1 = w[j * 2 + 1];
      const x = w0 & 0x1fffff;
      const y = (w0 >>> 21) | ((w1 & 0x3ff) << 11);
      const z = (w1 >>> 10) & 0x1fffff;
      if (x < x0) x0 = x;
      if (y < y0) y0 = y;
      if (z < z0) z0 = z;
      if (x > x1) x1 = x;
      if (y > y1) y1 = y;
      if (z > z1) z1 = z;
    }
    const step = f[o + 3];
    min[0] = f[o] + step * x0;
    min[1] = f[o + 1] + step * y0;
    min[2] = f[o + 2] + step * z0;
    max[0] = f[o] + step * x1;
    max[1] = f[o + 1] + step * y1;
    max[2] = f[o + 2] + step * z1;
  } else {
    const v = positions as Float32Array;
    for (let j = 0; j < n; ++j) {
      for (let a = 0; a < 3; ++a) {
        const x = v[j * 3 + a];
        if (x < min[a]) min[a] = x;
        if (x > max[a]) max[a] = x;
      }
    }
  }
  f[o + 8] = min[0];
  f[o + 9] = min[1];
  f[o + 10] = min[2];
  f[o + 12] = max[0];
  f[o + 13] = max[1];
  f[o + 14] = max[2];
}

/** particle `j`'s position (`f` at `o` its page's record: its grid) */
export function readPosition(
  positions: Uint32Array | Float32Array,
  format: PageStoreFormat,
  f: Float32Array,
  o: number,
  j: number,
  out: Vec3,
) {
  if (format.positions === 'grid') {
    const w = positions as Uint32Array;
    const w0 = w[j * 2];
    const w1 = w[j * 2 + 1];
    const step = f[o + 3];
    out[0] = f[o] + step * (w0 & 0x1fffff);
    out[1] = f[o + 1] + step * ((w0 >>> 21) | ((w1 & 0x3ff) << 11));
    out[2] = f[o + 2] + step * ((w1 >>> 10) & 0x1fffff);
  } else {
    out[0] = positions[j * 3];
    out[1] = positions[j * 3 + 1];
    out[2] = positions[j * 3 + 2];
  }
  return out;
}

const _q = [0, 0, 0, 1];
/** particle `j`'s unit quaternion (the identity without rotations, or of length 0) */
export function readRotation(rotations: Float32Array | Int16Array | undefined, format: PageStoreFormat, j: number) {
  if (!rotations || format.rotations === 'none') {
    _q[0] = _q[1] = _q[2] = 0;
    _q[3] = 1;
    return _q;
  }
  let x = rotations[j * 4],
    y = rotations[j * 4 + 1],
    z = rotations[j * 4 + 2],
    w = rotations[j * 4 + 3];
  const n = Math.sqrt(x * x + y * y + z * z + w * w);
  if (n > 0) {
    x /= n;
    y /= n;
    z /= n;
    w /= n;
  } else {
    x = y = z = 0;
    w = 1;
  }
  _q[0] = x;
  _q[1] = y;
  _q[2] = z;
  _q[3] = w;
  return _q;
}

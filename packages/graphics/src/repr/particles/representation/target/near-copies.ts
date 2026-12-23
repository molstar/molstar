/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author Alexander Rose <alexander.rose@weirdbyte.de>
 */

import { OrderedSet, SortedArray } from '@molstar/core/data/int';
import { GridPositions } from '@molstar/core/math/geometry/grid-positions';
import { Result } from '@molstar/core/math/geometry/lookup3d/common';
import { GridLookup3D } from '@molstar/core/math/geometry/lookup3d/grid';
import { Box3D } from '@molstar/core/math/geometry/primitives/box3d';
import { Sphere3D } from '@molstar/core/math/geometry/primitives/sphere3d';
import type { Frustum3D } from '@molstar/core/math/geometry/primitives/frustum3d';
import type { Plane3D } from '@molstar/core/math/geometry/primitives/plane3d';
import { Vec3 } from '@molstar/core/math/linear-algebra';
import { Mat4 } from '@molstar/core/math/linear-algebra/3d/mat4';
import type { ParticleList } from '@molstar/model/model/particles/particle-list';

// The copies of a target a finer level of detail is made of: those near a view alone (a level's member of all its
// target's copies costs by them all where it is added, tens of thousands for the few drawn at the level). A level
// draws a copy by its depth from the camera plane, so the copies it may draw are those in the view's volume up to
// the level's end; a sphere about that volume, twice as large, holds them while the view moves within it.

/** a sphere of the scene the copies within are a level's, or all of them (a view without an end: orthographic) */
export type NearRegion = { readonly center: Vec3; readonly radius: number } | 'all';

/** the time between two makings of a level's visuals for a view still within its region (ms) */
export const NearRemakeMs = 100;
/** a region's radius by its volume's (`getNearRegion`): what a view moves within before its copies are others */
const NearHold = 2;
/** the part of a region's radius a view's volume stays within while the region is not made again */
export const NearFresh = 0.85;
/** a level's end past its range's: its copies' own extent, and the band a coarser level fades in over */
export const NearEnd = 1.15;
/** no view's volume ends beyond: a level drawn at every depth (an orthographic view's, the coarsest's) */
const NearEndMax = 1e8;

const n0 = Vec3();
const n1 = Vec3();
const n2 = Vec3();

/** the point of three planes (normal and constant each) into `out` at `o`; false where they have none */
function setPlanesPoint(a: Plane3D, b: Plane3D, cn: Vec3, cc: number, out: Float32Array, o: number) {
  const det = Vec3.dot(a.normal, Vec3.cross(n0, b.normal, cn));
  if (Math.abs(det) < 1e-9) return false;
  Vec3.cross(n1, cn, a.normal);
  Vec3.cross(n2, a.normal, b.normal);
  for (let k = 0; k < 3; ++k) out[o + k] = -(a.constant * n0[k] + b.constant * n1[k] + cc * n2[k]) / det;
  return true;
}

/**
 * The corners of a view's volume from its camera plane to the depth `end` into `out` (8 of x, y, z: the sides of
 * `frustum` cut by the plane and by the one at `end`); false for a volume without an end
 */
export function setNearCorners(cameraPlane: Plane3D, frustum: Frustum3D, end: number, out: Float32Array) {
  if (!(end > 0) || end >= NearEndMax) return false;
  const { normal, constant } = cameraPlane;
  let o = 0;
  for (let d = 0; d < 2; ++d) {
    const c = constant - d * end;
    for (let h = 0; h < 2; ++h) {
      for (let v = 2; v < 4; ++v) {
        if (!setPlanesPoint(frustum[h as 0], frustum[v as 2], normal, c, out, o)) return false;
        o += 3;
      }
    }
  }
  for (let k = 0; k < 24; ++k) if (!Number.isFinite(out[k])) return false;
  return true;
}

/** The region of a view's volume (`setNearCorners`): a sphere about its corners, larger by `NearHold` */
export function getNearRegion(corners: Float32Array): NearRegion {
  const center = Vec3();
  for (let o = 0; o < 24; o += 3)
    Vec3.set(center, center[0] + corners[o], center[1] + corners[o + 1], center[2] + corners[o + 2]);
  Vec3.scale(center, center, 1 / 8);
  let radius = 0;
  for (let o = 0; o < 24; o += 3) {
    radius = Math.max(
      radius,
      Math.hypot(corners[o] - center[0], corners[o + 1] - center[1], corners[o + 2] - center[2]),
    );
  }
  return { center, radius: radius * NearHold };
}

/** whether a view's volume (its corners) is within the part `factor` of `region`'s radius (convex: its corners are) */
export function isNearWithin(corners: Float32Array, region: NearRegion, factor: number) {
  if (region === 'all') return true;
  const { center } = region;
  const r = region.radius * factor;
  for (let o = 0; o < 24; o += 3) {
    if (Math.hypot(corners[o] - center[0], corners[o + 1] - center[1], corners[o + 2] - center[2]) > r) return false;
  }
  return true;
}

const position = Vec3();
const local = Vec3();
const inverse = Mat4();

/** the copies from which a target's are looked up by a grid over them, not read each (`getNearIndices`) */
const LookupCopies = 2048;
/**
 * the one result the copies' grids are queried into: not each grid's own, which keeps as many plain numbers as it once
 * found (a grid kept per target: their millions of copies on the JS heap); emptied past `FoundKept`
 */
const found = Result.create<number>();
const FoundKept = 1 << 16;

type CopyLookup = { readonly indices: OrderedSet<number>; readonly lookup: GridLookup3D<number> };
/** by list and key (a target's): a grid over its copies' positions, made once */
const copyLookups = new WeakMap<ParticleList, Map<number, CopyLookup>>();

function getCopyLookup(particles: ParticleList, key: number, indices: OrderedSet<number>) {
  let byKey = copyLookups.get(particles);
  if (!byKey) copyLookups.set(particles, (byKey = new Map()));
  const kept = byKey.get(key);
  if (kept && (kept.indices === indices || OrderedSet.areEqual(kept.indices, indices))) return kept.lookup;
  const n = OrderedSet.size(indices);
  const x = new Float32Array(n);
  const y = new Float32Array(n);
  const z = new Float32Array(n);
  const box = Box3D.setEmpty(Box3D());
  for (let i = 0; i < n; ++i) {
    GridPositions.get(particles.coordinates, OrderedSet.getAt(indices, i), position);
    x[i] = position[0];
    y[i] = position[1];
    z[i] = position[2];
    Box3D.add(box, position);
  }
  const boundary = { box, sphere: Sphere3D.fromBox3D(Sphere3D(), box) };
  const lookup = GridLookup3D({ x, y, z, indices: OrderedSet.ofBounds(0, n) }, boundary);
  byKey.set(key, { indices, lookup });
  return lookup;
}

/**
 * Those of the particles `indices` within `region` (their positions placed by `transform`, the representation's) or
 * no further from it than `pad` (a copy's extent); `indices` themselves where all are, the nearest one where none is
 * (a member is of a copy at least: beyond the level's end, it draws none of it)
 */
export function getNearIndices(
  particles: ParticleList,
  indices: OrderedSet<number>,
  region: NearRegion,
  pad: number,
  transform: Mat4,
  /** what the indices are kept by (a target's id): a grid over many copies made once for it, not all read each time */
  key?: number,
  /** none where none is within (a far-only target's surface: let go then), not the nearest one */
  noneOutside = false,
): OrderedSet<number> {
  if (region === 'all') return indices;
  const n = OrderedSet.size(indices);
  if (n === 0) return indices;
  // the region in the list's frame
  let radius = region.radius + pad;
  Vec3.copy(local, region.center);
  if (!Mat4.isIdentity(transform) && Mat4.tryInvert(inverse, transform)) {
    Vec3.transformMat4(local, local, inverse);
    radius *= Mat4.getMaxScaleOnAxis(inverse);
  }
  const { coordinates } = particles;
  if (key !== undefined && n >= LookupCopies) {
    // made again as a view moves on: by the cells the region covers
    const lookup = getCopyLookup(particles, key, indices);
    lookup.find(local[0], local[1], local[2], radius, found);
    let out: Int32Array | undefined;
    if (found.count === 0 && noneOutside) {
      out = new Int32Array(0);
    } else if (found.count === 0) {
      lookup.nearest(local[0], local[1], local[2], 1, undefined, found);
      out = Int32Array.of(OrderedSet.getAt(indices, found.count > 0 ? found.indices[0] : 0));
    } else if (found.count < n) {
      out = new Int32Array(found.count);
      for (let i = 0; i < found.count; ++i) out[i] = OrderedSet.getAt(indices, found.indices[i]);
      out.sort();
    }
    if (found.indices.length > FoundKept) {
      found.indices.length = 0;
      found.squaredDistances.length = 0;
    }
    Result.reset(found);
    return out ? SortedArray.ofSortedArray(out) : indices;
  }
  const r2 = radius * radius;
  const near: number[] = [];
  let nearest = -1;
  let nearestD = Infinity;
  // a pass over a target's copies each time a view leaves a level's region: the set's and the positions' reads here
  const first = OrderedSet.isInterval(indices) ? OrderedSet.start(indices) : -1;
  const sorted = first < 0 ? (indices as SortedArray<number>) : undefined;
  const plain = coordinates instanceof Float32Array ? coordinates : undefined;
  const [lx, ly, lz] = local;
  for (let i = 0; i < n; ++i) {
    const index = sorted ? sorted[i] : first + i;
    let d: number;
    if (plain) {
      const dx = plain[index * 3] - lx;
      const dy = plain[index * 3 + 1] - ly;
      const dz = plain[index * 3 + 2] - lz;
      d = dx * dx + dy * dy + dz * dz;
    } else {
      GridPositions.get(coordinates, index, position);
      d = Vec3.squaredDistance(position, local);
    }
    if (d <= r2) near.push(index);
    else if (d < nearestD) {
      nearestD = d;
      nearest = index;
    }
  }
  if (near.length === n) return indices;
  if (near.length === 0 && !noneOutside) near.push(nearest);
  return SortedArray.ofSortedArray(Int32Array.from(near));
}

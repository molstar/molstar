/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author Alexander Rose <alexander.rose@weirdbyte.de>
 * @author David Sehnal <david.sehnal@gmail.com>
 */

import { ValueCell } from '@molstar/core/util';
import { Vec4 } from '@molstar/core/math/linear-algebra';
import type { Sphere3D } from '@molstar/core/math/geometry/primitives/sphere3d';
import { BoundaryHelper } from '@molstar/core/math/geometry/boundary-helper';
import type { MemberCells } from './merged-member-cells.js';
import type { MergedSourceCounts } from './merged.js';

const boundaryHelper = new BoundaryHelper('98');
/** the members up to which a union of their spheres keeps each one's extremes (`sphereExtents`: 3 kB a sphere) */
const MaxSphereExtents = 4096;
/** a member's sphere's extremes along the helper's directions, by its cell and of its version (`unionSpheres`) */
const sphereExtents = new WeakMap<ValueCell<Sphere3D>, { version: number; extents: BoundaryHelper.SphereExtents }>();
function getSphereExtents(cell: ValueCell<Sphere3D>) {
  let entry = sphereExtents.get(cell);
  if (!entry) {
    entry = { version: -1, extents: boundaryHelper.getSphereExtents(cell.ref.value) };
    entry.version = cell.ref.version;
    sphereExtents.set(cell, entry);
  } else if (entry.version !== cell.ref.version) {
    boundaryHelper.getSphereExtents(cell.ref.value, entry.extents);
    entry.version = cell.ref.version;
  }
  return entry.extents;
}

/** What a merged object's bounds (`createMergedBounds`) read of it */
export interface MergedBoundsHost {
  readonly memberCells: readonly MemberCells[];
  /** whether the instances are kept elsewhere (`MergedInstanceSource`) */
  readonly source: boolean;
  readonly counts: MergedSourceCounts | undefined;
  /** the merged object's own cells: its spheres written */
  readonly own: { readonly [k: string]: ValueCell<any> };
  /** the members a sync reads (`readList`) */
  readList(): ArrayLike<number>;
  /** the members a sync reads the count and bounds of alone (`countList`) */
  countList(): ArrayLike<number>;
}

/** A merged object's bounding spheres by its members' */
export function createMergedBounds(host: MergedBoundsHost) {
  const { memberCells, source, counts, own } = host;
  const n = memberCells.length;

  /**
   * the members' spheres (their cells), those drawing nothing left out (as the scene leaves out such objects, `Scene`).
   * Of a few thousand members at most by each sphere's extremes kept with its cell (`sphereExtents`): an object made
   * again with a member more or less (a part of a structure by the view) reads the others' again, not every extremum
   * of every member against every direction (300 members: 19 ms a union, two an object)
   */
  function unionSpheres(out: Sphere3D, sphereCell: (i: number) => ValueCell<Sphere3D>) {
    const kept = n <= MaxSphereExtents;
    boundaryHelper.reset();
    for (let i = 0; i < n; ++i) {
      if (!memberCells[i].drawCount.ref.value) continue;
      const cell = sphereCell(i);
      const s = cell.ref.value;
      if (!s.radius) continue;
      if (kept) boundaryHelper.includeExtents(getSphereExtents(cell));
      else boundaryHelper.includeSphere(s);
    }
    boundaryHelper.finishedIncludeStep();
    for (let i = 0; i < n; ++i) {
      if (!memberCells[i].drawCount.ref.value) continue;
      const s = sphereCell(i).ref.value;
      if (s.radius) boundaryHelper.radiusSphere(s);
    }
    return boundaryHelper.getSphere(out);
  }

  // by the cells resolved once (`memberCells`): a member's values object's named reads slow
  const placedSphereCell = (i: number) => memberCells[i].boundingSphere as ValueCell<Sphere3D>;
  const invariantSphereCell = (i: number) => memberCells[i].invariantBoundingSphere as ValueCell<Sphere3D>;
  const placedSphere = (i: number) => memberCells[i].boundingSphere.ref.value as Sphere3D;
  const invariantSphere = (i: number) => memberCells[i].invariantBoundingSphere.ref.value as Sphere3D;

  /** with a source: per member its placed and invariant spheres (center, radius), of `readList` read again a sync */
  const placedSpheres = new Float64Array(source ? n * 4 : 0);
  const invariantSpheres = new Float64Array(source ? n * 4 : 0);
  /**
   * a source's: whether a member's sphere read changed since its object's spheres were last unioned
   * (`updateBoundingSpheres`: a pass over every member, not again for a step's counts alone)
   */
  let spheresDirty = true;
  function readSpheres() {
    const readList = host.readList();
    for (let k = 0; k < readList.length; ++k) {
      const i = readList[k];
      const p = placedSphere(i);
      const v = invariantSphere(i);
      const o = i * 4;
      // NaN as itself (a member of no bounds)
      if (
        !Object.is(placedSpheres[o], p.center[0]) ||
        !Object.is(placedSpheres[o + 1], p.center[1]) ||
        !Object.is(placedSpheres[o + 2], p.center[2]) ||
        !Object.is(placedSpheres[o + 3], p.radius) ||
        !Object.is(invariantSpheres[o], v.center[0]) ||
        !Object.is(invariantSpheres[o + 1], v.center[1]) ||
        !Object.is(invariantSpheres[o + 2], v.center[2]) ||
        !Object.is(invariantSpheres[o + 3], v.radius)
      ) {
        spheresDirty = true;
      }
      placedSpheres[o] = p.center[0];
      placedSpheres[o + 1] = p.center[1];
      placedSpheres[o + 2] = p.center[2];
      placedSpheres[o + 3] = p.radius;
      invariantSpheres[o] = v.center[0];
      invariantSpheres[o + 1] = v.center[1];
      invariantSpheres[o + 2] = v.center[2];
      invariantSpheres[o + 3] = v.radius;
    }
    readCountSpheres();
  }

  /** the placed spheres of `countList` from the source's copies (`MergedInstanceSource.counts`), whether one changed */
  function readCountSpheres() {
    let changed = false;
    if (!counts) return changed;
    const { spheres } = counts;
    const countList = host.countList();
    for (let k = 0; k < countList.length; ++k) {
      const o = countList[k] * 4;
      for (let j = 0; j < 4; ++j) {
        // NaN as itself (a member of no bounds of its own: its copy's NaN)
        if (!Object.is(placedSpheres[o + j], spheres[o + j])) {
          placedSpheres[o + j] = spheres[o + j];
          changed = true;
        }
      }
    }
    if (changed) spheresDirty = true;
    return changed;
  }

  /**
   * The box of the spheres' boxes as a sphere: a source's (its members' spheres boxes of their particles, thousands of
   * members at each change of their counts; the boundary helper's tighter sphere costs a pass more and more a sphere)
   */
  function unionSpheresBox(out: Sphere3D, spheres: Float64Array) {
    let x0 = Infinity;
    let y0 = Infinity;
    let z0 = Infinity;
    let x1 = -Infinity;
    let y1 = -Infinity;
    let z1 = -Infinity;
    for (let o = 0; o < spheres.length; o += 4) {
      const cx = spheres[o];
      const cy = spheres[o + 1];
      const cz = spheres[o + 2];
      const r = spheres[o + 3];
      if (cx - r < x0) x0 = cx - r;
      if (cy - r < y0) y0 = cy - r;
      if (cz - r < z0) z0 = cz - r;
      if (cx + r > x1) x1 = cx + r;
      if (cy + r > y1) y1 = cy + r;
      if (cz + r > z1) z1 = cz + r;
    }
    const c = out.center;
    if (!(x1 >= x0)) {
      c[0] = c[1] = c[2] = 0;
      out.radius = 0;
      return out;
    }
    c[0] = (x0 + x1) / 2;
    c[1] = (y0 + y1) / 2;
    c[2] = (z0 + z1) / 2;
    // about the box's center, as far as the farthest sphere reaches: not the box's own sphere (a sphere's box's corner
    // a third again as far, √3 its radius: a page store's object, its sphere one member's, so far too large)
    let radius = 0;
    for (let o = 0; o < spheres.length; o += 4) {
      const r = spheres[o + 3];
      if (!(r >= 0)) continue;
      const d = Math.hypot(spheres[o] - c[0], spheres[o + 1] - c[1], spheres[o + 2] - c[2]) + r;
      if (d > radius) radius = d;
    }
    out.radius = radius;
    return out;
  }

  /** as placed: the object's transient transform (`uObjectTransform`) moves what is drawn, not these */
  function updateBoundingSpheres() {
    if (source) {
      readSpheres();
      if (!spheresDirty) return;
      spheresDirty = false;
    }
    const ibs = source
      ? unionSpheresBox(own.invariantBoundingSphere.ref.value, invariantSpheres)
      : unionSpheres(own.invariantBoundingSphere.ref.value, invariantSphereCell);
    ValueCell.update(
      own.boundingSphere,
      source
        ? unionSpheresBox(own.boundingSphere.ref.value, placedSpheres)
        : unionSpheres(own.boundingSphere.ref.value, placedSphereCell),
    );
    ValueCell.update(own.invariantBoundingSphere, ibs);
    ValueCell.update(own.uInvariantBoundingSphere, Vec4.fromSphere(own.uInvariantBoundingSphere.ref.value, ibs));
  }

  return { readCountSpheres, updateBoundingSpheres };
}

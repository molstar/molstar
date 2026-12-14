/**
 * Copyright (c) 2020-2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author Alexander Rose <alexander.rose@weirdbyte.de>
 * @author David Sehnal <david.sehnal@gmail.com>
 */

import { type ReadonlyVec3, Vec3 } from '../linear-algebra/3d/vec3.js';
import { CentroidHelper } from './centroid-helper.js';
import { Sphere3D } from './primitives/sphere3d.js';
import { Box3D } from './primitives/box3d.js';
import { memoize1 } from '@molstar/core/util/memoize';
import { hash3 } from '@molstar/core/data/util/hash-functions';

// avoiding namespace lookup improved performance in Chrome (Aug 2020)
const v3dot = Vec3.dot;
const v3copy = Vec3.copy;
const v3scaleAndSub = Vec3.scaleAndSub;
const v3scaleAndAdd = Vec3.scaleAndAdd;

// implementing http://www.ep.liu.se/ecp/034/009/ecp083409.pdf; the 'ritter' mode: J. Ritter, "An efficient bounding
// sphere", Graphics Gems (1990)

/**
 * A bounding sphere and box in two passes over the positions (and balls): `include*`, `finishedIncludeStep`, then
 * `radius*`. The quality `'6' | '14' | '26' | '98'` takes the extreme points in that many directions and the sphere
 * about their centroid: tighter with more directions, slower. `'ritter'` takes the extreme points on the three axes,
 * the sphere of the farthest pair of them, grown in the radius pass to each point (and ball) outside it: about as
 * tight as `'6'` and faster (no dot products, no refinement of the extrema, a square root only for a point outside).
 * Every mode's sphere holds every point and ball of the radius pass; its box is the box of its extrema.
 */
export class BoundaryHelper {
  private readonly dir: ReadonlyArray<Vec3>;
  private readonly dirLength: number;
  private readonly ritter: boolean;
  /** The 'ritter' mode's sphere: set by `finishedIncludeStep`, grown by the radius pass */
  private readonly ritterCenter = Vec3();
  private ritterRadius = 0;

  private minDist: number[] = [];
  private maxDist: number[] = [];
  private extrema: Vec3[] = [];
  centroidHelper = new CentroidHelper();

  private computeExtrema(i: number, p: Vec3) {
    const d = v3dot(this.dir[i], p);

    if (d < this.minDist[i]) {
      this.minDist[i] = d;
      v3copy(this.extrema[i * 2], p);
    }
    if (d > this.maxDist[i]) {
      this.maxDist[i] = d;
      v3copy(this.extrema[i * 2 + 1], p);
    }
  }

  private computeSphereExtrema(i: number, center: Vec3, radius: number) {
    const di = this.dir[i];
    const d = v3dot(di, center);

    if (d - radius < this.minDist[i]) {
      this.minDist[i] = d - radius;
      v3scaleAndSub(this.extrema[i * 2], center, di, radius);
    }
    if (d + radius > this.maxDist[i]) {
      this.maxDist[i] = d + radius;
      v3scaleAndAdd(this.extrema[i * 2 + 1], center, di, radius);
    }
  }

  includeSphere(s: Sphere3D) {
    if (Sphere3D.hasExtrema(s) && s.extrema.length > 1) {
      const r = Sphere3D.getExtremaRadius(s);
      if (r > 0) {
        for (const e of s.extrema) this.includePositionRadius(e, r);
      } else {
        for (const e of s.extrema) this.includePosition(e);
      }
    } else {
      this.includePositionRadius(s.center, s.radius);
    }
  }

  /**
   * `s`'s extremes along the helper's directions (`out`, or new ones): what `includeSphere` finds of it, for
   * `includeExtents` to include in its place. Kept by who includes the same spheres again and again (a union of many
   * of which few change): two comparisons a direction, not every extremum of the sphere against every direction
   */
  getSphereExtents(s: Sphere3D, out?: BoundaryHelper.SphereExtents): BoundaryHelper.SphereExtents {
    const n = this.dirLength;
    const extents = out ?? { dist: new Float64Array(n * 2), points: new Float64Array(n * 6) };
    const { dist, points } = extents;
    for (let i = 0; i < n; ++i) {
      dist[i * 2] = Infinity;
      dist[i * 2 + 1] = -Infinity;
    }
    const include = (center: Vec3, radius: number) => {
      for (let i = 0; i < n; ++i) {
        const di = this.dir[i];
        const d = v3dot(di, center);
        if (d - radius < dist[i * 2]) {
          dist[i * 2] = d - radius;
          const o = i * 6;
          points[o] = center[0] - di[0] * radius;
          points[o + 1] = center[1] - di[1] * radius;
          points[o + 2] = center[2] - di[2] * radius;
        }
        if (d + radius > dist[i * 2 + 1]) {
          dist[i * 2 + 1] = d + radius;
          const o = i * 6 + 3;
          points[o] = center[0] + di[0] * radius;
          points[o + 1] = center[1] + di[1] * radius;
          points[o + 2] = center[2] + di[2] * radius;
        }
      }
    };
    if (Sphere3D.hasExtrema(s) && s.extrema.length > 1) {
      const r = Sphere3D.getExtremaRadius(s);
      for (const e of s.extrema) include(e, r > 0 ? r : 0);
    } else {
      include(s.center, s.radius);
    }
    return extents;
  }

  /** A sphere by its extremes (`getSphereExtents`, of a helper of the same directions): as `includeSphere` of it */
  includeExtents(extents: BoundaryHelper.SphereExtents) {
    const { dist, points } = extents;
    for (let i = 0; i < this.dirLength; ++i) {
      if (dist[i * 2] < this.minDist[i]) {
        this.minDist[i] = dist[i * 2];
        const e = this.extrema[i * 2];
        const o = i * 6;
        e[0] = points[o];
        e[1] = points[o + 1];
        e[2] = points[o + 2];
      }
      if (dist[i * 2 + 1] > this.maxDist[i]) {
        this.maxDist[i] = dist[i * 2 + 1];
        const e = this.extrema[i * 2 + 1];
        const o = i * 6 + 3;
        e[0] = points[o];
        e[1] = points[o + 1];
        e[2] = points[o + 2];
      }
    }
  }

  includePosition(p: Vec3) {
    if (this.ritter) {
      this.ritterIncludeAxes(p, 0);
      return;
    }
    for (let i = 0; i < this.dirLength; ++i) {
      this.computeExtrema(i, p);
    }
  }

  includePositionRadius(center: Vec3, radius: number) {
    if (this.ritter) {
      this.ritterIncludeAxes(center, radius);
      return;
    }
    for (let i = 0; i < this.dirLength; ++i) {
      this.computeSphereExtrema(i, center, radius);
    }
  }

  finishedIncludeStep() {
    if (this.ritter) {
      this.ritterInitialSphere();
      return;
    }
    if (this.dirLength < 49) {
      this.refineExtrema();
    }

    for (let i = 0; i < this.extrema.length; i++) {
      this.centroidHelper.includeStep(this.extrema[i]);
    }
    this.centroidHelper.finishedIncludeStep();
  }

  /** `computeSphereExtrema` on the axes (the directions of `'6'`), without the dot products: half the include pass */
  private ritterIncludeAxes(p: Vec3, radius: number) {
    const { minDist, maxDist, extrema } = this;
    for (let i = 0; i < 3; ++i) {
      const d = p[i];
      if (d - radius < minDist[i]) {
        minDist[i] = d - radius;
        v3copy(extrema[i * 2], p);
        extrema[i * 2][i] -= radius;
      }
      if (d + radius > maxDist[i]) {
        maxDist[i] = d + radius;
        v3copy(extrema[i * 2 + 1], p);
        extrema[i * 2 + 1][i] += radius;
      }
    }
  }

  /** The sphere of the farthest pair of axis extrema (the pair of an axis is its minimum and maximum) */
  private ritterInitialSphere() {
    let best = 0;
    let bestDist = -1;
    for (let i = 0; i < this.dirLength; ++i) {
      const d = this.maxDist[i] - this.minDist[i];
      if (d > bestDist) {
        bestDist = d;
        best = i;
      }
    }
    const a = this.extrema[best * 2];
    const b = this.extrema[best * 2 + 1];
    Vec3.scale(this.ritterCenter, Vec3.add(this.ritterCenter, a, b), 0.5);
    this.ritterRadius = Vec3.distance(a, b) / 2;
  }

  /** Grows the 'ritter' sphere to hold the ball of `radius` (0: a point) about `p`, keeping what it held */
  private ritterGrow(p: Vec3, radius: number) {
    const c = this.ritterCenter;
    const dx = p[0] - c[0];
    const dy = p[1] - c[1];
    const dz = p[2] - c[2];
    const r = this.ritterRadius;
    const dSq = dx * dx + dy * dy + dz * dz;
    // the common case, inside: no square root
    if (radius === 0 ? dSq <= r * r : radius <= r && dSq <= (r - radius) * (r - radius)) return;
    const d = Math.sqrt(dSq);
    if (d + radius <= r) return;
    if (radius >= d + r) {
      // the ball holds the sphere: it is the sphere
      v3copy(c, p);
      this.ritterRadius = radius;
      return;
    }
    // the smallest sphere holding the sphere and the ball: its center on the line between theirs
    const grown = (r + d + radius) / 2;
    const t = (grown - r) / d;
    c[0] += dx * t;
    c[1] += dy * t;
    c[2] += dz * t;
    this.ritterRadius = grown;
  }

  private refineExtrema() {
    const dir98 = getEposDir('98');
    const minDist: number[] = [];
    const maxDist: number[] = [];
    const extrema: Vec3[] = [];

    for (let i = 0, il = dir98.length; i < il; ++i) {
      minDist[i] = Infinity;
      maxDist[i] = -Infinity;
      extrema[i * 2] = Vec3();
      extrema[i * 2 + 1] = Vec3();

      const di = dir98[i];
      for (let j = 0, jl = this.extrema.length; j < jl; ++j) {
        const p = this.extrema[j];
        const d = v3dot(di, p);

        if (d < minDist[i]) {
          minDist[i] = d;
          v3copy(extrema[i * 2], p);
        }
        if (d > maxDist[i]) {
          maxDist[i] = d;
          v3copy(extrema[i * 2 + 1], p);
        }
      }
    }

    this.extrema = extrema;
  }

  radiusSphere(s: Sphere3D) {
    if (Sphere3D.hasExtrema(s) && s.extrema.length > 1) {
      const r = Sphere3D.getExtremaRadius(s);
      if (r > 0) {
        for (const e of s.extrema) this.radiusPositionRadius(e, r);
      } else {
        for (const e of s.extrema) this.radiusPosition(e);
      }
    } else {
      this.radiusPositionRadius(s.center, s.radius);
    }
  }

  radiusPosition(p: Vec3) {
    if (this.ritter) this.ritterGrow(p, 0);
    else this.centroidHelper.radiusStep(p);
  }

  radiusPositionRadius(center: Vec3, radius: number) {
    if (this.ritter) this.ritterGrow(center, radius);
    else this.centroidHelper.radiusSphereStep(center, radius);
  }

  getSphere(sphere?: Sphere3D) {
    if (this.ritter) {
      if (!sphere) sphere = Sphere3D();
      Sphere3D.set(sphere, this.ritterCenter, this.ritterRadius);
      return Sphere3D.setExtrema(sphere, getDistinct(this.extrema));
    }
    return Sphere3D.setExtrema(this.centroidHelper.getSphere(sphere), getDistinct(this.extrema));
  }

  getBox(box?: Box3D) {
    return Box3D.fromVec3Array(box || Box3D(), this.extrema);
  }

  reset() {
    // discard any extrema added by a previous `refineExtrema` call
    this.extrema.length = this.dirLength * 2;

    for (let i = 0; i < this.dirLength; ++i) {
      this.minDist[i] = Infinity;
      this.maxDist[i] = -Infinity;
      this.extrema[i * 2] = Vec3();
      this.extrema[i * 2 + 1] = Vec3();
    }
    this.centroidHelper.reset();
    Vec3.set(this.ritterCenter, 0, 0, 0);
    this.ritterRadius = 0;
  }

  constructor(quality: EposQuality) {
    this.ritter = quality === 'ritter';
    this.dir = getEposDir(quality === 'ritter' ? '6' : quality);
    this.dirLength = this.dir.length;
    this.reset();
  }
}

/**
 * The distinct points of `points` (exact equality), in their order: a point extreme in several directions is kept once,
 * so that a sphere keeps no more extrema than the points it bounds
 */
function getDistinct(points: Vec3[]): Vec3[] {
  // one pass over an open-addressed table (reused) keyed by the coordinates' bits: called for every sphere a helper
  // returns (a particle list's thousands of targets, 98 extrema each), where a sort by x cost ~20 us a call
  const n = points.length;
  let size = 16;
  while (size < n * 2) size *= 2;
  if (distinctTable.length < size) distinctTable = new Int32Array(size);
  const table = distinctTable;
  const mask = size - 1;
  table.fill(-1, 0, size);
  const out: Vec3[] = [];
  for (let i = 0; i < n; ++i) {
    const p = points[i];
    // +0: -0 the same bits as 0, as `===` has them equal
    let h = hash3(coordBits(p[0] + 0), coordBits(p[1] + 0), coordBits(p[2] + 0)) & mask;
    let distinct = true;
    while (table[h] >= 0) {
      const q = out[table[h]];
      if (q[0] === p[0] && q[1] === p[1] && q[2] === p[2]) {
        distinct = false;
        break;
      }
      h = (h + 1) & mask;
    }
    if (distinct) {
      table[h] = out.length;
      out.push(p);
    }
  }
  return out;
}

let distinctTable = new Int32Array(256);
const bitsFloat = new Float64Array(1);
const bitsInt = new Int32Array(bitsFloat.buffer);
function coordBits(v: number) {
  bitsFloat[0] = v;
  return bitsInt[0] ^ bitsInt[1];
}

export namespace BoundaryHelper {
  /** A sphere's extremes along a helper's directions: per direction its least and greatest distance and their points */
  export interface SphereExtents {
    readonly dist: Float64Array;
    readonly points: Float64Array;
  }
}

type EposQuality = '6' | '14' | '26' | '98' | 'ritter';

const getEposDir = memoize1((quality: Exclude<EposQuality, 'ritter'>): ReadonlyArray<ReadonlyVec3> => {
  let dir: number[][];
  switch (quality) {
    case '6':
      dir = [...Type001];
      break;
    case '14':
      dir = [...Type001, ...Type111];
      break;
    case '26':
      dir = [...Type001, ...Type111, ...Type011];
      break;
    case '98':
      dir = [...Type001, ...Type111, ...Type011, ...Type012, ...Type112, ...Type122];
      break;
  }
  return dir.map((a) => {
    const v = Vec3.create(a[0], a[1], a[2]);
    return Vec3.normalize(v, v);
  });
});

const Type001 = [
  [1, 0, 0],
  [0, 1, 0],
  [0, 0, 1],
];

const Type111 = [
  [1, 1, 1],
  [-1, 1, 1],
  [-1, -1, 1],
  [1, -1, 1],
];

const Type011 = [
  [1, 1, 0],
  [1, -1, 0],
  [1, 0, 1],
  [1, 0, -1],
  [0, 1, 1],
  [0, 1, -1],
];

const Type012 = [
  [0, 1, 2],
  [0, 2, 1],
  [1, 0, 2],
  [2, 0, 1],
  [1, 2, 0],
  [2, 1, 0],
  [0, 1, -2],
  [0, 2, -1],
  [1, 0, -2],
  [2, 0, -1],
  [1, -2, 0],
  [2, -1, 0],
];

const Type112 = [
  [1, 1, 2],
  [2, 1, 1],
  [1, 2, 1],
  [1, -1, 2],
  [1, 1, -2],
  [1, -1, -2],
  [2, -1, 1],
  [2, 1, -1],
  [2, -1, -1],
  [1, -2, 1],
  [1, 2, -1],
  [1, -2, -1],
];

const Type122 = [
  [2, 2, 1],
  [1, 2, 2],
  [2, 1, 2],
  [2, -2, 1],
  [2, 2, -1],
  [2, -2, -1],
  [1, -2, 2],
  [1, 2, -2],
  [1, -2, -2],
  [2, -1, 2],
  [2, 1, -2],
  [2, -1, -2],
];

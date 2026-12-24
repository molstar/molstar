/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

import type { NumberArray } from '@molstar/core/util/type-helpers';

// Polylines as flat coordinates, `x, y(, z)` for each point; a closed one repeats its first point as its last.

/** The coordinates of a polyline's point */
export type PolylineDimension = 2 | 3;

function segmentLength(points: ArrayLike<number>, dimension: PolylineDimension, i: number): number {
  const a = i * dimension;
  const b = a + dimension;
  const dx = points[b] - points[a];
  const dy = points[b + 1] - points[a + 1];
  const dz = dimension === 3 ? points[b + 2] - points[a + 2] : 0;
  return Math.sqrt(dx * dx + dy * dy + dz * dz);
}

/** The arc length of a polyline, 0 for one of no or one point */
export function polylineLength(points: ArrayLike<number>, dimension: PolylineDimension): number {
  const last = Math.floor(points.length / dimension) - 1;
  let length = 0;
  for (let i = 0; i < last; ++i) length += segmentLength(points, dimension, i);
  return length;
}

/** The squared distance of point `p` to the segment between points `a` and `b` */
function segmentDistanceSq(
  points: ArrayLike<number>,
  dimension: PolylineDimension,
  p: number,
  a: number,
  b: number,
): number {
  const p0 = p * dimension;
  const a0 = a * dimension;
  const b0 = b * dimension;
  const is3D = dimension === 3;
  const ux = points[b0] - points[a0];
  const uy = points[b0 + 1] - points[a0 + 1];
  const uz = is3D ? points[b0 + 2] - points[a0 + 2] : 0;
  let dx = points[p0] - points[a0];
  let dy = points[p0 + 1] - points[a0 + 1];
  let dz = is3D ? points[p0 + 2] - points[a0 + 2] : 0;
  const lengthSq = ux * ux + uy * uy + uz * uz;
  if (lengthSq > 0) {
    const t = Math.max(0, Math.min(1, (dx * ux + dy * uy + dz * uz) / lengthSq));
    dx -= t * ux;
    dy -= t * uy;
    dz -= t * uz;
  }
  return dx * dx + dy * dy + dz * dz;
}

/**
 * The points to keep so that no point of the polyline is farther than `tolerance` from the line through those kept
 * (Ramer, Douglas and Peucker): their indices, ascending, the first and the last point always among them. Indices and
 * not coordinates, so that what is stored for each point can be taken by them too.
 *
 * A distance is to the segment, not to the line through it: a polyline that turns back beyond its ends, or a closed
 * one, whose ends are one point, keeps the points out there.
 *
 * The time is about `n log n` where the points kept split the polyline evenly, and quadratic at worst, where each split
 * takes off a point at an end. A tolerance that is negative or not a number throws a `RangeError`.
 */
export function simplifyPolyline(
  points: ArrayLike<number>,
  dimension: PolylineDimension,
  tolerance: number,
): Uint32Array {
  if (!(tolerance >= 0)) throw new RangeError(`simplifyPolyline: the tolerance is ${tolerance}`);
  const count = Math.floor(points.length / dimension);
  if (count === 0) return new Uint32Array(0);

  const toleranceSq = tolerance * tolerance;
  const keep = new Uint8Array(count);
  keep[0] = keep[count - 1] = 1;
  let kept = count > 1 ? 2 : 1;
  // the spans still to split, as pairs of ends
  const stack = [0, count - 1];
  while (stack.length > 0) {
    const b = stack.pop()!;
    const a = stack.pop()!;
    let farthest = -1;
    let maxSq = toleranceSq;
    for (let p = a + 1; p < b; ++p) {
      const distanceSq = segmentDistanceSq(points, dimension, p, a, b);
      if (distanceSq > maxSq) {
        maxSq = distanceSq;
        farthest = p;
      }
    }
    if (farthest < 0) continue;
    keep[farthest] = 1;
    kept++;
    stack.push(a, farthest, farthest, b);
  }

  const indices = new Uint32Array(kept);
  for (let i = 0, k = 0; i < count; ++i) if (keep[i]) indices[k++] = i;
  return indices;
}

/**
 * Fills `out` with points equally spaced by arc length along the polyline, as many as it holds: the first and the last
 * are the polyline's own, exactly. For points about a spacing apart, size `out` from `polylineLength`.
 *
 * The spacing is along the polyline, so two points with a corner between them are nearer than it in space. A single
 * point of `out` is the first; a polyline of one point or of no length gives its first point throughout, and one of no
 * points leaves `out` as it is. `out` is never `points`, which is read while `out` is written.
 */
export function resamplePolyline<T extends NumberArray>(
  out: T,
  points: ArrayLike<number>,
  dimension: PolylineDimension,
): T {
  const last = Math.floor(points.length / dimension) - 1;
  const outLast = Math.floor(out.length / dimension) - 1;
  if (last < 0 || outLast < 0) return out;

  const total = polylineLength(points, dimension);
  // the segment at hand, where it starts and how long it is
  let segment = 0;
  let start = 0;
  let length = last > 0 ? segmentLength(points, dimension, 0) : 0;
  for (let i = 0; i < outLast; ++i) {
    const at = (i / outLast) * total;
    while (segment < last - 1 && start + length < at) {
      start += length;
      length = segmentLength(points, dimension, ++segment);
    }
    const t = length > 0 ? Math.min(1, (at - start) / length) : 0;
    for (let c = 0; c < dimension; ++c) {
      const from = points[segment * dimension + c];
      out[i * dimension + c] = t > 0 ? from + t * (points[(segment + 1) * dimension + c] - from) : from;
    }
  }
  const end = outLast > 0 ? last : 0;
  for (let c = 0; c < dimension; ++c) out[outLast * dimension + c] = points[end * dimension + c];
  return out;
}

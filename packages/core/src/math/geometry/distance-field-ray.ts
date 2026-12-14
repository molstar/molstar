/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

import { Vec3 } from '../linear-algebra/3d/vec3.js';
import type { Ray3D } from './primitives/ray3d.js';

/**
 * Samples of a signed distance on a grid along the axes, negative inside. For a grid that is turned or sheared,
 * transform the ray into it.
 */
export interface DistanceGrid {
  /** The samples on each axis, two or more */
  readonly size: ArrayLike<number>;
  /** The position of the first sample */
  readonly origin: ArrayLike<number>;
  /** The distance between samples on each axis */
  readonly spacing: ArrayLike<number>;
  /** The samples, x fastest: `x + y * size[0] + z * size[0] * size[1]` */
  readonly values: ArrayLike<number>;
}

export interface DistanceFieldRayHit {
  /** In lengths of the ray's direction, which need not be a unit vector */
  distance: number;
  position: Vec3;
  /** The interpolated field's, not normalized: out of the surface, its length about 1 for a distance */
  gradient: Vec3;
}

export function DistanceFieldRayHit(): DistanceFieldRayHit {
  return { distance: 0, position: Vec3(), gradient: Vec3() };
}

/** Halvings of the part of a cell a root is in: to a billionth of it */
const RootSteps = 30;

// The query at hand, in typed arrays as a double returned or passed by a call that is not inlined is an allocation
/** The ray in the grid's own coordinates, where the samples are at the whole numbers */
const start = new Float64Array(3);
const step = new Float64Array(3);
/** The cell the ray is in, and the distance at which it leaves it along each axis */
const cell = new Int32Array(3);
const leave = new Float64Array(3);
/** The part of the ray in the cell, from and to */
const span = new Float64Array(2);
/** The first root of the cubic, as a share of the span */
const root = new Float64Array(1);
/** The field in the cell, `k0 + k1 u + k2 v + k3 w + k4 uv + k5 uw + k6 vw + k7 uvw` */
const field = new Float64Array(8);
/** The field along the ray in the cell, a cubic's coefficients from the constant up */
const cubic = new Float64Array(4);

/** The cell the ray is in where the span starts, kept inside the grid against a rounding, and where it leaves it */
function enterCell(size: ArrayLike<number>) {
  for (let c = 0; c < 3; ++c) {
    cell[c] = Math.max(0, Math.min(size[c] - 2, Math.floor(start[c] + span[0] * step[c])));
    setLeave(c);
  }
}

function setLeave(c: number) {
  // two stores: the engine boxes a double that one expression joins with a constant
  if (step[c] === 0) leave[c] = Infinity;
  else leave[c] = (cell[c] + (step[c] > 0 ? 1 : 0) - start[c]) / step[c];
}

function setField({ size, values }: DistanceGrid) {
  const dy = size[0];
  const dz = size[0] * size[1];
  const i = cell[0] + cell[1] * dy + cell[2] * dz;
  const a = values[i];
  const x = values[i + 1];
  const y = values[i + dy];
  const z = values[i + dz];
  const xy = values[i + dy + 1];
  const xz = values[i + dz + 1];
  const yz = values[i + dz + dy];
  field[0] = a;
  field[1] = x - a;
  field[2] = y - a;
  field[3] = z - a;
  field[4] = xy - x - y + a;
  field[5] = xz - x - z + a;
  field[6] = yz - y - z + a;
  field[7] = values[i + dz + dy + 1] - xy - xz - yz + x + y + z - a;
}

/** `sign` times the field along the span, as a cubic over 0 to 1 */
function setCubic(sign: number) {
  const t0 = span[0];
  const t1 = span[1];
  const u = start[0] + t0 * step[0] - cell[0];
  const v = start[1] + t0 * step[1] - cell[1];
  const w = start[2] + t0 * step[2] - cell[2];
  const du = (t1 - t0) * step[0];
  const dv = (t1 - t0) * step[1];
  const dw = (t1 - t0) * step[2];
  const k0 = field[0];
  const k1 = field[1];
  const k2 = field[2];
  const k3 = field[3];
  const k4 = field[4];
  const k5 = field[5];
  const k6 = field[6];
  const k7 = field[7];
  cubic[0] = sign * (k0 + k1 * u + k2 * v + k3 * w + k4 * u * v + k5 * u * w + k6 * v * w + k7 * u * v * w);
  cubic[1] =
    sign *
    (k1 * du +
      k2 * dv +
      k3 * dw +
      k4 * (u * dv + v * du) +
      k5 * (u * dw + w * du) +
      k6 * (v * dw + w * dv) +
      k7 * (u * v * dw + u * w * dv + v * w * du));
  cubic[2] = sign * (k4 * du * dv + k5 * du * dw + k6 * dv * dw + k7 * (u * dv * dw + v * du * dw + w * du * dv));
  cubic[3] = sign * k7 * du * dv * dw;
}

function cubicAt(s: number) {
  return cubic[0] + s * (cubic[1] + s * (cubic[2] + s * cubic[3]));
}

/** Whether the cubic is not positive somewhere in 0 to 1; `root` is the first place */
function findRoot(): boolean {
  root[0] = 0;
  if (cubic[0] <= 0) return true;
  // between the zeros of its derivative it only rises or only falls, so its ends tell whether it has a root there
  const a = 3 * cubic[3];
  const b = 2 * cubic[2];
  const c = cubic[1];
  const discriminant = b * b - 4 * a * c;
  let s0 = 2;
  let s1 = 2;
  if (discriminant > 0) {
    // the form with no difference of near numbers; an infinite or undefined zero is none
    const q = -0.5 * (b + (b < 0 ? -1 : 1) * Math.sqrt(discriminant));
    s0 = Math.min(q / a, c / q);
    s1 = Math.max(q / a, c / q);
  }
  let from = 0;
  for (let i = 0; i < 3; ++i) {
    const to = i === 0 ? s0 : i === 1 ? s1 : 1;
    if (!(to > from && to <= 1)) continue;
    if (cubicAt(to) <= 0) {
      let lo = from;
      let hi = to;
      for (let k = 0; k < RootSteps; ++k) {
        const s = 0.5 * (lo + hi);
        if (cubicAt(s) > 0) lo = s;
        else hi = s;
      }
      root[0] = hi;
      return true;
    }
    from = to;
  }
  return false;
}

/** Writes the hit at the root */
function setHit(out: DistanceFieldRayHit, ray: Ray3D, spacing: ArrayLike<number>) {
  const t = span[0] + root[0] * (span[1] - span[0]);
  const u = start[0] + t * step[0] - cell[0];
  const v = start[1] + t * step[1] - cell[1];
  const w = start[2] + t * step[2] - cell[2];
  out.distance = t;
  Vec3.scaleAndAdd(out.position, ray.origin, ray.direction, t);
  out.gradient[0] = (field[1] + field[4] * v + field[5] * w + field[7] * v * w) / spacing[0];
  out.gradient[1] = (field[2] + field[4] * u + field[6] * w + field[7] * u * w) / spacing[1];
  out.gradient[2] = (field[3] + field[5] * u + field[6] * v + field[7] * u * v) / spacing[2];
}

/**
 * The first point along the ray where the sampled distance, interpolated trilinearly, is zero, and the gradient there.
 * Returns false and leaves `out` as it is when there is none in the grid.
 *
 * - In a cell the field along the ray is a cubic, and its first root is solved for: no crossing is stepped over,
 *   however little of the surface is crossed.
 * - Between cells the ray skips the distance over √3. Samples of a distance differ by no more than the space between
 *   them, so each partial derivative of the interpolation is at most 1 and its gradient at most √3. Of samples that
 *   differ by more a crossing can be skipped; finite samples are the caller's to give.
 * - A crossing counts either way: from inside, the hit is where the ray leaves, and the gradient is along the ray.
 *   Nothing is known past the grid, so its faces are no surface where they cut the inside.
 *   Where the field is 0 at the start the hit is there, at 0; a rounding off it, the start is on one side.
 * - A query allocates nothing.
 */
export function intersectDistanceField(out: DistanceFieldRayHit, ray: Ray3D, grid: DistanceGrid): boolean {
  const { size, spacing } = grid;
  // the part of the ray in the grid
  let t = 0;
  let end = Infinity;
  for (let c = 0; c < 3; ++c) {
    if (!(size[c] >= 2)) return false;
    start[c] = (ray.origin[c] - grid.origin[c]) / spacing[c];
    step[c] = ray.direction[c] / spacing[c];
    if (step[c] === 0) {
      if (!(start[c] >= 0 && start[c] <= size[c] - 1)) return false;
      continue;
    }
    const a = -start[c] / step[c];
    const b = (size[c] - 1 - start[c]) / step[c];
    t = Math.max(t, Math.min(a, b));
    end = Math.min(end, Math.max(a, b));
  }
  // not finite for a direction of no length
  if (!(t <= end && end < Infinity)) return false;

  const skip = 1 / (Math.sqrt(3) * Vec3.magnitude(ray.direction));
  const shortest = 1 / Math.max(Math.abs(step[0]), Math.abs(step[1]), Math.abs(step[2]));
  span[0] = t;
  enterCell(size);
  // the side the ray starts on, kept so that a root a rounding hides between two cells is found in the second
  let sign = 0;
  while (true) {
    const axis = leave[0] <= leave[1] ? (leave[0] <= leave[2] ? 0 : 2) : leave[1] <= leave[2] ? 1 : 2;
    span[1] = Math.max(span[0], Math.min(end, leave[axis]));
    setField(grid);
    if (sign === 0) {
      setCubic(1);
      sign = cubic[0] < 0 ? -1 : 1;
    }
    setCubic(sign);
    if (findRoot()) {
      setHit(out, ray, spacing);
      return true;
    }
    if (span[1] >= end) return false;

    // the field where the span ends, over the steepest it can fall
    const ahead = (cubic[0] + cubic[1] + cubic[2] + cubic[3]) * skip;
    // The march ends: a skip that advances does so by about `shortest` or more, so there are no more of them than cells
    // the ray is long, and between two of them each step takes one cell index further the one way it goes. Far from the
    // ray's origin a skip can be lost in the distance's rounding, and the ray then steps.
    if (ahead > shortest && span[1] + ahead > span[1]) {
      span[0] = span[1] + ahead;
      if (span[0] >= end) return false;
      enterCell(size);
    } else {
      span[0] = span[1];
      cell[axis] += step[axis] > 0 ? 1 : -1;
      if (cell[axis] < 0 || cell[axis] > size[axis] - 2) return false;
      setLeave(axis);
    }
  }
}

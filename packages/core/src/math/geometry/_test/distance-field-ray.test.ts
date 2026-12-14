/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

import { describe, expect, it } from 'vitest';
import { PCG } from '@molstar/core/data/util/hash-functions';
import { Vec3 } from '../../linear-algebra/3d/vec3.js';
import { type DistanceGrid, DistanceFieldRayHit, intersectDistanceField } from '../distance-field-ray.js';
import { Ray3D } from '../primitives/ray3d.js';

type Field = (x: number, y: number, z: number) => number;

function sample(size: number[], origin: number[], spacing: number[], field: Field): DistanceGrid {
  const values = new Float64Array(size[0] * size[1] * size[2]);
  let i = 0;
  for (let z = 0; z < size[2]; ++z) {
    for (let y = 0; y < size[1]; ++y) {
      for (let x = 0; x < size[0]; ++x) {
        values[i++] = field(origin[0] + x * spacing[0], origin[1] + y * spacing[1], origin[2] + z * spacing[2]);
      }
    }
  }
  return { size, origin, spacing, values };
}

const Radius = 5;
const sphere: Field = (x, y, z) => Math.hypot(x, y, z) - Radius;
const Half = [4, 3, 5];
const box: Field = (x, y, z) => {
  const q = [Math.abs(x) - Half[0], Math.abs(y) - Half[1], Math.abs(z) - Half[2]];
  return Math.hypot(...q.map((v) => Math.max(v, 0))) + Math.min(Math.max(...q), 0);
};
/** Cells of three sizes, the grid 16 long about the origin */
const Spacing = [0.5, 0.4, 0.25];
const gridOf = (field: Field) => sample([33, 41, 65], [-8, -8, -8], Spacing, field);
const Diagonal = Math.hypot(...Spacing);

/** The field interpolated at a point, by its eight samples' weights; undefined outside the grid */
function valueAt({ size, origin, spacing, values }: DistanceGrid, p: ArrayLike<number>) {
  const at = [0, 1, 2].map((c) => (p[c] - origin[c]) / spacing[c]);
  if (at.some((v, c) => v < 0 || v > size[c] - 1)) return undefined;
  const cell = at.map((v, c) => Math.min(size[c] - 2, Math.floor(v)));
  let sum = 0;
  for (let k = 0; k < 8; ++k) {
    const corner = [k & 1, (k >> 1) & 1, k >> 2];
    const weight = corner.reduce((w, o, c) => w * (o === 1 ? at[c] - cell[c] : 1 - at[c] + cell[c]), 1);
    const [x, y, z] = corner.map((o, c) => o + cell[c]);
    sum += weight * values[x + y * size[0] + z * size[0] * size[1]];
  }
  return sum;
}

/** The first change of sign of the interpolated field along the ray at steps of `dt`, up to `end` */
function firstCrossing(grid: DistanceGrid, { origin, direction }: Ray3D, dt: number, end: number) {
  let sign = 0;
  for (let t = 0; t <= end; t += dt) {
    const value = valueAt(grid, Vec3.scaleAndAdd(Vec3(), origin, direction, t));
    if (value === undefined) continue;
    if (sign === 0) sign = Math.sign(value);
    if (value * sign < 0) return t;
  }
  return undefined;
}

describe('intersectDistanceField', () => {
  /** A ray from `distance` away, at a point within `spread` of the origin, its direction of some length */
  function inwards(rng: PCG, distance: number, spread: number): Ray3D {
    const unit = () => Vec3.create(rng.float() - 0.5, rng.float() - 0.5, rng.float() - 0.5);
    const from = Vec3.setMagnitude(Vec3(), unit(), distance);
    const to = Vec3.scale(Vec3(), unit(), 2 * spread);
    return Ray3D.create(from, Vec3.scale(Vec3(), Vec3.sub(Vec3(), to, from), 0.2 + rng.float()));
  }

  it('hits a sampled sphere within a cell of the sphere, the gradient outwards', () => {
    const grid = gridOf(sphere);
    const hit = DistanceFieldRayHit();
    const rng = new PCG(1);
    // from outside the grid, inside it, and inside the sphere
    for (const distance of [30, 7, 2]) {
      let hits = 0;
      for (let i = 0; i < 300; ++i) {
        const ray = inwards(rng, distance, 4);
        // the sphere's own distance along the ray, the far one from inside
        const a = Vec3.squaredMagnitude(ray.direction);
        const b = Vec3.dot(ray.origin, ray.direction);
        const root = Math.sqrt(b * b - a * (distance * distance - Radius * Radius));
        // past a glancing angle a small error of the surface is a long way along the ray
        if (!(root > 0.4 * Radius * Math.sqrt(a))) continue;
        hits++;
        const expected = (-b + (distance > Radius ? -root : root)) / a;
        expect(intersectDistanceField(hit, ray, grid)).toBe(true);
        expect(Math.abs(hit.distance - expected) * Math.sqrt(a)).toBeLessThan(Diagonal / 4);
        const p = Vec3.scaleAndAdd(Vec3(), ray.origin, ray.direction, hit.distance);
        expect(Vec3.distance(hit.position, p)).toBeLessThan(1e-9);
        expect(Math.abs(sphere(p[0], p[1], p[2]))).toBeLessThan(Diagonal / 10);
        expect(Vec3.magnitude(hit.gradient)).toBeCloseTo(1, 1);
        expect(Vec3.angle(hit.gradient, p)).toBeLessThan(0.1);
      }
      expect(hits).toBeGreaterThan(100);
    }
  });

  it('hits a sampled box within a cell of the box, the gradient its face normal', () => {
    const grid = gridOf(box);
    const hit = DistanceFieldRayHit();
    const rng = new PCG(2);
    for (let i = 0; i < 300; ++i) {
      const ray = inwards(rng, 20, 2.5);
      const p = Vec3();
      const bounds = { min: Vec3.create(-4, -3, -5), max: Vec3.create(4, 3, 5) };
      expect(Ray3D.intersectBox3D(p, ray, bounds)).toBe(true);
      expect(intersectDistanceField(hit, ray, grid)).toBe(true);
      expect(Math.abs(box(hit.position[0], hit.position[1], hit.position[2]))).toBeLessThan(Diagonal / 2);
      // away from the edges, where a face is met alone
      const over = Half.map((h, c) => Math.abs(p[c]) - h);
      const face = over.indexOf(Math.max(...over));
      if (over.some((v, c) => c !== face && v > -1)) continue;
      expect(Vec3.distance(hit.position, p)).toBeLessThan(Diagonal / 2);
      const normal = Vec3();
      normal[face] = Math.sign(p[face]);
      expect(Vec3.distance(hit.gradient, normal)).toBeLessThan(1e-6);
    }
  });

  /** Checks `count` rays against the oracle, which is most of the time */
  function checkFirstCrossings(count: number) {
    // blobs of about a cell, whose samples are still a distance's: no two differ by more than their spacing
    const rng = new PCG(3);
    const blobs = Array.from({ length: 60 }, () => [1, 2, 3].map(() => 10 * (rng.float() - 0.5)));
    const grid = sample([21, 21, 21], [-5, -5, -5], [0.5, 0.5, 0.5], (x, y, z) =>
      Math.min(...blobs.map((b) => Math.hypot(x - b[0], y - b[1], z - b[2]) - 0.45)),
    );
    const hit = DistanceFieldRayHit();
    const seen = [0, 0];
    for (let i = 0; i < count; ++i) {
      const ray = inwards(rng, 9, 4);
      // a thousandth of a cell a step
      const dt = 0.0005 / Vec3.magnitude(ray.direction);
      const expected = firstCrossing(grid, ray, 4 * dt, 20 / Vec3.magnitude(ray.direction));
      const isHit = intersectDistanceField(hit, ray, grid);
      seen[+isHit]++;
      if (expected === undefined) {
        // a crossing shorter than the oracle's steps is the only one it passes over
        if (isHit) expect(Math.abs(valueAt(grid, hit.position)!)).toBeLessThan(1e-9);
        continue;
      }
      expect(isHit).toBe(true);
      expect(hit.distance).toBeLessThan(expected + dt);
      expect(Math.abs(valueAt(grid, hit.position)!)).toBeLessThan(1e-8);
      if (hit.distance < expected - 4.1 * dt) {
        // likewise: the field only touches the other side there
        const beyond = valueAt(grid, Vec3.scaleAndAdd(Vec3(), ray.origin, ray.direction, hit.distance + 4 * dt))!;
        expect(Math.abs(beyond)).toBeLessThan(0.01);
      }
    }
    expect(Math.min(...seen)).toBeGreaterThan(count / 16);
  }

  it('finds the first crossing of the interpolated field, however little is crossed', () => checkFirstCrossings(40));

  it('finds the first crossing of the interpolated field: many rays', { tags: ['medium'] }, () =>
    checkFirstCrossings(400),
  );

  it('steps over no crossing of a field as steep as samples of a distance let it be', () => {
    // along a diagonal the samples' neighbours differ by their spacing on all three axes: a gradient of √3
    const rng = new PCG(7);
    const hit = DistanceFieldRayHit();
    for (let i = 0; i < 200; ++i) {
      const [a, b, c] = [1, 2, 3].map(() => (rng.float() < 0.5 ? -1 : 1));
      const m = 4 + 4 * rng.float();
      const grid = sample([21, 21, 21], [-10, -10, -10], [1, 1, 1], (x, y, z) => m + a * x + b * y + c * z);
      // down the gradient, the field m - 3 t
      const ray = Ray3D.create(Vec3(), Vec3.create(-a, -b, -c));
      expect(intersectDistanceField(hit, ray, grid)).toBe(true);
      expect(hit.distance).toBeCloseTo(m / 3, 8);
    }
  });

  it('ends where a skip is lost in the rounding of the distance', () => {
    const at = (x: number) =>
      sample([64, 9, 9], [x, 0, 0], [1, 1, 1], (px, y, z) => Math.hypot(px - x - 60, y - 4, z - 4) - 2);
    const hit = DistanceFieldRayHit();
    const along = (x: number) => Ray3D.create(Vec3.create(x, 4, 4), Vec3.create(1, 0, 0));
    // the surface is at 58 of the grid; the places along the ray are whole numbers, then 16 apart
    expect(intersectDistanceField(hit, along(-(2 ** 40)), at(0))).toBe(true);
    expect(hit.distance - 2 ** 40).toBeCloseTo(58, 2);
    expect(intersectDistanceField(hit, along(0), at(2 ** 40))).toBe(true);
    expect(hit.distance - 2 ** 40).toBeCloseTo(58, 2);
    // whatever is said of it, it is said
    expect(typeof intersectDistanceField(hit, along(-1e17), at(0))).toBe('boolean');
    expect(typeof intersectDistanceField(hit, along(0), at(1e17))).toBe('boolean');
  });

  it('crosses along the axes, through the samples themselves', () => {
    const grid = gridOf(sphere);
    const hit = DistanceFieldRayHit();
    for (const axis of [0, 1, 2]) {
      for (const way of [1, -1]) {
        const direction = Vec3();
        direction[axis] = 2 * way;
        const out = Vec3.normalize(Vec3(), direction);
        const ray = Ray3D.create(Vec3.scale(Vec3(), out, -20), direction);
        expect(intersectDistanceField(hit, ray, grid)).toBe(true);
        expect(hit.distance).toBeCloseTo(7.5, 6);
        // from inside, the way out
        expect(intersectDistanceField(hit, Ray3D.create(Vec3(), direction), grid)).toBe(true);
        expect(hit.distance).toBeCloseTo(2.5, 6);
        expect(Vec3.dot(hit.gradient, direction)).toBeGreaterThan(0);
        // from the surface itself, at once, where a sample is 0 there: else a rounding gives the side
        if (axis === 1) continue;
        const on = Ray3D.create(Vec3.scale(Vec3(), out, -Radius), direction);
        expect(intersectDistanceField(hit, on, grid)).toBe(true);
        expect(hit.distance).toBeCloseTo(0, 6);
      }
    }
  });

  it('misses no surface that lies on the faces of the cells', () => {
    // the samples at the plane are 0 but for a rounding, which the cells on its two sides make differently
    const normal = Vec3.create(1, 0, 0);
    const rng = new PCG(4);
    const hit = DistanceFieldRayHit();
    for (const at of [0.3, 0.7, 1.1]) {
      const plane = sample([18, 18, 18], [0, 0, 0], [0.1, 0.1, 0.1], (x) => x - at);
      for (let i = 0; i < 1000; ++i) {
        // from far off, where a place on the ray is rounded the most
        const to = Vec3.create(1.6, 0.6 + 0.4 * rng.float(), 0.6 + 0.4 * rng.float());
        const from = Vec3.create(-50 * rng.float(), to[1] + rng.float() - 0.5, to[2] + rng.float() - 0.5);
        expect(intersectDistanceField(hit, Ray3D.create(from, Vec3.sub(Vec3(), to, from)), plane)).toBe(true);
        expect(hit.position[0]).toBeCloseTo(at, 8);
        expect(Vec3.distance(hit.gradient, normal)).toBeLessThan(1e-9);
      }
    }
  });

  it('takes no face of the grid for a surface', () => {
    // the grid is cut through the sphere at x = 0
    const grid = sample([11, 21, 21], [0, -10, -10], [1, 1, 1], sphere);
    const hit = DistanceFieldRayHit();
    expect(intersectDistanceField(hit, Ray3D.create(Vec3.create(-5, 0, 0), Vec3.create(1, 0, 0)), grid)).toBe(true);
    expect(hit.distance).toBeCloseTo(10, 6);
    // inside the sphere, then out of the grid
    expect(intersectDistanceField(hit, Ray3D.create(Vec3.create(2, 0, 0), Vec3.create(-1, 0, 0)), grid)).toBe(false);
  });

  it('leaves the hit as it was when the ray misses', () => {
    const grid = gridOf(sphere);
    const out = DistanceFieldRayHit();
    const before = structuredClone(out);
    const misses: [Vec3, Vec3][] = [
      // past the sphere, past the grid, away from it, beside it along an axis, no direction, one unknown
      [Vec3.create(-20, 6, 0), Vec3.create(1, 0, 0)],
      [Vec3.create(-20, 9, 0), Vec3.create(1, 0.1, 0)],
      [Vec3.create(-20, 0, 0), Vec3.create(-1, 0, 0)],
      [Vec3.create(-20, 9, 0), Vec3.create(1, 0, 0)],
      [Vec3.create(7, 0, 0), Vec3()],
      [Vec3(), Vec3.create(NaN, 1, 0)],
    ];
    for (const [origin, direction] of misses) {
      expect(intersectDistanceField(out, Ray3D.create(origin, direction), grid)).toBe(false);
    }
    const ray = Ray3D.create(Vec3.create(-20, 0, 0), Vec3.create(1, 0, 0));
    expect(intersectDistanceField(out, ray, sample([1, 41, 65], [0, -8, -8], Spacing, sphere))).toBe(false);
    expect(out).toEqual(before);
  });
});

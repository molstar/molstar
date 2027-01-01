/**
 * Copyright (c) 2026 Mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author Alexander Rose <alexander.rose@weirdbyte.de>
 */

import { describe, expect, it } from 'vitest';
import { Mat4, Vec3 } from '../../linear-algebra.js';
import { isGridRegionBelow, measureGridRegion } from '../grid-region.js';

const dim = [40, 32, 24];

/** an ellipsoid of half axes `r` about `c`, its values from 1 at the middle to 0 at its surface and below */
function createEllipsoid(c: number[], r: number[], strides: number[], sign = 1) {
  const data = new Float32Array(dim[0] * dim[1] * dim[2]);
  for (let z = 0; z < dim[2]; ++z) {
    for (let y = 0; y < dim[1]; ++y) {
      for (let x = 0; x < dim[0]; ++x) {
        const v = 1 - Math.hypot((x - c[0]) / r[0], (y - c[1]) / r[1], (z - c[2]) / r[2]);
        data[x * strides[0] + y * strides[1] + z * strides[2]] = sign * v;
      }
    }
  }
  return data;
}

const xFastest = [1, dim[0], dim[0] * dim[1]];
const zFastest = [dim[1] * dim[2], dim[2], 1];

describe('what a value encloses of a grid', () => {
  const center = [21, 14, 12];
  const radii = [14, 9, 6];
  const transform = Mat4.mul(
    Mat4(),
    Mat4.fromTranslation(Mat4(), Vec3.create(5, -3, 8)),
    Mat4.fromScaling(Mat4(), Vec3.create(2, 2, 2)),
  );

  it('is measured where the grid is placed', () => {
    const region = measureGridRegion(createEllipsoid(center, radii, xFastest), dim, xFastest, 0, false, transform);
    const volume = (4 / 3) * Math.PI * radii[0] * radii[1] * radii[2];
    expect(region.count / volume).toBeGreaterThan(0.97);
    expect(region.count / volume).toBeLessThan(1.03);
    const { origin, dirA, dirB, dirC } = region.octahedron;
    [47, 25, 32].forEach((v, k) => {
      expect(origin[k]).toBeCloseTo(v, 3);
    });
    // its longest axis along x, then y, then z, in proportion
    expect(Math.abs(dirA[0]) / Vec3.magnitude(dirA)).toBeCloseTo(1, 3);
    expect(Vec3.magnitude(dirA) / Vec3.magnitude(dirB)).toBeCloseTo(14 / 9, 1);
    expect(Vec3.magnitude(dirB) / Vec3.magnitude(dirC)).toBeCloseTo(9 / 6, 1);
    expect(region.reach).toBeCloseTo(28, 0);
  });

  it('has an octahedron that covers as much of a view', () => {
    const r = 9;
    const region = measureGridRegion(createEllipsoid(center, [r, r, r], xFastest), dim, xFastest, 0, false, transform);
    const { dirA, dirB, dirC } = region.octahedron;
    const half = Math.cbrt(Vec3.magnitude(dirA) * Vec3.magnitude(dirB) * Vec3.magnitude(dirC));
    const covered = (Math.sqrt(3) * half * half) / (Math.PI * (2 * r) ** 2);
    expect(covered).toBeGreaterThan(0.95);
    expect(covered).toBeLessThan(1.05);
  });

  it('is the same whatever the order of the data, and below a value as above it', () => {
    const a = measureGridRegion(createEllipsoid(center, radii, xFastest), dim, xFastest, 0.2, false, transform);
    const b = measureGridRegion(createEllipsoid(center, radii, zFastest), dim, zFastest, 0.2, false, transform);
    const c = measureGridRegion(createEllipsoid(center, radii, xFastest, -1), dim, xFastest, -0.2, true, transform);
    for (const other of [b, c]) {
      expect(other.count).toBe(a.count);
      expect(other.reach).toBeCloseTo(a.reach, 6);
      for (const k of ['dirA', 'dirB', 'dirC'] as const) {
        expect(Vec3.magnitude(other.octahedron[k])).toBeCloseTo(Vec3.magnitude(a.octahedron[k]), 2);
      }
    }
  });

  it('is of finite axes where one point is enclosed, and of none where nothing is', () => {
    const data = createEllipsoid(center, radii, xFastest);
    const one = measureGridRegion(data, dim, xFastest, 1, false, transform);
    expect(one.count).toBe(1);
    expect(one.reach).toBe(0);
    for (const k of ['dirA', 'dirB', 'dirC'] as const) {
      expect(Vec3.isFinite(one.octahedron[k])).toBe(true);
      expect(Vec3.magnitude(one.octahedron[k])).toBeGreaterThan(0);
    }
    const none = measureGridRegion(data, dim, xFastest, 2, false, transform);
    expect([none.count, none.reach]).toEqual([0, 0]);
  });

  it('is the side that is not around it, whatever the sign of the value', () => {
    const offset = (data: Float32Array, by: number) => data.map((v) => v + by);
    const bright = createEllipsoid(center, radii, xFastest);
    const dark = createEllipsoid(center, radii, zFastest, -1);
    const isBelow = (data: Float32Array, strides: number[], value: number, otherwise = value < 0) =>
      isGridRegionBelow(data, dim, strides, value, otherwise);
    expect(isBelow(bright, xFastest, 0.2)).toBe(false);
    expect(isBelow(offset(bright, -9), xFastest, -8.8)).toBe(false);
    expect(isBelow(dark, zFastest, -0.2)).toBe(true);
    expect(isBelow(offset(dark, 9), zFastest, 8.8)).toBe(true);
    // one that fills more than half of its box, but no face of it
    const filling = createEllipsoid([19.5, 15.5, 11.5], [20.5, 16.5, 12.5], xFastest);
    expect(measureGridRegion(filling, dim, xFastest, 0, false, transform).count).toBeGreaterThan(filling.length / 2);
    expect(isBelow(filling, xFastest, 0)).toBe(false);
    // as many points of the faces on both sides
    const halves = Float32Array.from({ length: bright.length }, (_, i) => (i % dim[0] < dim[0] / 2 ? 1 : 0));
    for (const otherwise of [true, false]) expect(isBelow(halves, xFastest, 0.5, otherwise)).toBe(otherwise);
  });

  it('is nothing at or below the least value, and of values all the same', () => {
    const bright = createEllipsoid(center, radii, xFastest).map((v) => Math.max(v, 0));
    for (const [data, value] of [
      [bright, 0],
      [bright, -1],
      [bright.map(() => 3), 3],
      [bright.map(() => NaN), 3],
    ] as const) {
      const below = isGridRegionBelow(data, dim, xFastest, value, value < 0);
      const { count, reach } = measureGridRegion(data, dim, xFastest, value, below, transform);
      expect([count, reach]).toEqual([0, 0]);
    }
  });
});

/**
 * Copyright (c) 2023-2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author Gianluca Tomasello <giagitom@gmail.com>
 * @author Alexander Rose <alexander.rose@weirdbyte.de>
 */

import { describe, expect, it } from 'vitest';
import { NumberArray } from '@molstar/core/util/type-helpers';
import { Vec3 } from '../3d/vec3.js';
import { PrincipalAxes } from '../matrix/principal-axes.js';
import { Matrix } from '../matrix/matrix.js';
import { svd } from '../matrix/svd.js';
import { PCG } from '@molstar/core/data/util/hash-functions';

/** the moments axes through `Matrix`, as `calculateMomentsAxes` computed them before it accumulated the covariance directly */
function matrixMomentsAxes(positions: NumberArray) {
  const points = Matrix.fromArray(positions, 3, positions.length / 3);
  const n = points.rows;
  const A = Matrix.create(3, 3);
  const W = Matrix.create(1, 3);
  const U = Matrix.create(3, 3);
  const V = Matrix.create(3, 3);
  const mean = Matrix.meanRows(points);
  const pointsM = Matrix.subRows(Matrix.clone(points), mean);
  const pointsT = Matrix.transpose(Matrix.create(n, 3), pointsM);
  Matrix.multiplyABt(A, pointsT, pointsT);
  svd(A, W, U, V);
  const s = (i: number) => Math.sqrt(W.data[i] / (n / 3));
  return {
    origin: [mean[0], mean[1], mean[2]],
    dirA: [U.data[0] * s(0), U.data[3] * s(0), U.data[6] * s(0)],
    dirB: [U.data[1] * s(1), U.data[4] * s(1), U.data[7] * s(1)],
    dirC: [U.data[2] * s(2), U.data[5] * s(2), U.data[8] * s(2)],
  };
}

describe('PrincipalAxes', () => {
  it('same-cartesian-plane', () => {
    const positions: NumberArray = [
      // same y coordinate
      0.1945, -0.0219, -0.0416, -0.0219, -0.0219, -0.0119,
    ];
    const pa = PrincipalAxes.ofPositions(positions);
    expect(Vec3.isFinite(pa.boxAxes.origin)).toBe(true);
    expect(Vec3.equals(pa.boxAxes.origin, pa.momentsAxes.origin)).toBe(true);
  });

  it('same-point', () => {
    const positions: NumberArray = [
      // same coordinates
      0.1945, -0.0219, -0.0416, 0.1945, -0.0219, -0.0416,
    ];
    const pa = PrincipalAxes.ofPositions(positions);
    expect(Vec3.isFinite(pa.boxAxes.origin)).toBe(true);
    expect(Vec3.equals(pa.boxAxes.origin, pa.momentsAxes.origin)).toBe(true);
  });

  it('moments axes: the same as through Matrix, to the bit, for number and float32 arrays', () => {
    const pcg = new PCG(3);
    for (const count of [2, 3, 7, 50, 400]) {
      const values = Array.from({ length: count * 3 }, (_, i) => (pcg.float() - 0.5) * (i % 3 === 0 ? 40 : 10) + 100);
      for (const positions of [values, Float32Array.from(values)]) {
        const a = PrincipalAxes.calculateMomentsAxes(positions);
        const b = matrixMomentsAxes(positions);
        expect(Array.from(a.origin)).toEqual(b.origin);
        expect(Array.from(a.dirA)).toEqual(b.dirA);
        expect(Array.from(a.dirB)).toEqual(b.dirB);
        expect(Array.from(a.dirC)).toEqual(b.dirC);
      }
    }
  });

  it('moments axes of a covariance: an elongated cloud along its long axis', () => {
    // points along x, spread 3, and a little along y
    const mean = Vec3.create(1, 2, 3);
    const cov = [9 * 4, 0, 0, 1 * 4, 0, 0];
    const axes = PrincipalAxes.momentsAxesOfCovariance(mean, cov, 4);
    expect(Array.from(axes.origin)).toEqual([1, 2, 3]);
    expect(Math.abs(axes.dirA[0])).toBeCloseTo(Math.sqrt(27), 5);
    expect(Math.abs(axes.dirB[1])).toBeCloseTo(Math.sqrt(3), 5);
    expect(Vec3.magnitude(axes.dirC)).toBeCloseTo(0, 5);
  });

  it('box axes: the tight box of the points along their moments axes', () => {
    const pcg = new PCG(5);
    const positions = Float32Array.from({ length: 900 }, (_, i) => (pcg.float() - 0.3) * [40, 15, 6][i % 3] + 50);
    const { boxAxes } = PrincipalAxes.ofPositions(positions);
    for (const dir of [boxAxes.dirA, boxAxes.dirB, boxAxes.dirC]) {
      const half = Vec3.magnitude(dir);
      const unit = Vec3.normalize(Vec3(), dir);
      let min = Infinity;
      let max = -Infinity;
      for (let i = 0; i < positions.length; i += 3) {
        const d = Vec3.dot(unit, Vec3.sub(Vec3(), Vec3.fromArray(Vec3(), positions, i), boxAxes.origin));
        min = Math.min(min, d);
        max = Math.max(max, d);
      }
      expect(max).toBeCloseTo(half, 3);
      expect(min).toBeCloseTo(-half, 3);
    }
  });
});

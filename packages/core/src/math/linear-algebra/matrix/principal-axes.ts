/**
 * Copyright (c) 2018-2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author Alexander Rose <alexander.rose@weirdbyte.de>
 * @author Gianluca Tomasello <giagitom@gmail.com>
 */

import { Matrix } from './matrix.js';
import { Vec3 } from '../3d/vec3.js';
import { svd } from './svd.js';
import type { NumberArray } from '@molstar/core/util/type-helpers';
import { Axes3D } from '../../geometry/primitives/axes3d.js';
import { EPSILON } from '../3d/common.js';

export { PrincipalAxes };

interface PrincipalAxes {
  momentsAxes: Axes3D;
  boxAxes: Axes3D;
}

namespace PrincipalAxes {
  export function ofPositions(positions: NumberArray): PrincipalAxes {
    const momentsAxes = calculateMomentsAxes(positions);
    const boxAxes = calculateBoxAxes(positions, momentsAxes);
    return { momentsAxes, boxAxes };
  }

  export function calculateMomentsAxes(positions: NumberArray): Axes3D {
    if (positions.length === 3) {
      return Axes3D.create(
        Vec3.fromArray(Vec3(), positions, 0),
        Vec3.create(1, 0, 0),
        Vec3.create(0, 1, 0),
        Vec3.create(0, 0, 1),
      );
    }

    const n = positions.length / 3;
    let mx = 0,
      my = 0,
      mz = 0;
    for (let i = 0, il = positions.length; i < il; i += 3) {
      mx += positions[i];
      my += positions[i + 1];
      mz += positions[i + 2];
    }
    const mean = Vec3.create(mx / n, my / n, mz / n);

    const c = tmpCovariance;
    c.fill(0);
    for (let i = 0, il = positions.length; i < il; i += 3) {
      const dx = Math.fround(positions[i] - mean[0]),
        dy = Math.fround(positions[i + 1] - mean[1]),
        dz = Math.fround(positions[i + 2] - mean[2]);
      c[0] += dx * dx;
      c[1] += dx * dy;
      c[2] += dx * dz;
      c[3] += dy * dy;
      c[4] += dy * dz;
      c[5] += dz * dz;
    }
    return momentsAxesOfCovariance(mean, c, n);
  }

  const tmpCovariance = new Float64Array(6);
  const tmpA = Matrix.create(3, 3);
  const tmpW = Matrix.create(1, 3);
  const tmpU = Matrix.create(3, 3);
  const tmpV = Matrix.create(3, 3);

  /**
   * The moments axes of `count` (more than one) points from their `mean` and their unnormalised
   * covariance `[xx, xy, xz, yy, yz, zz]` (sums of products of the coordinates minus the mean),
   * for callers that accumulate it without building a positions array (a group of atoms read
   * through their indices). `calculateMomentsAxes` rounds the centred coordinates to float32
   * (`Math.fround`) before the products; a caller doing the same gets the same axes.
   */
  export function momentsAxesOfCovariance(mean: Vec3, covariance: ArrayLike<number>, count: number): Axes3D {
    // the covariance and `svd`'s matrices are float32 (`Matrix.create`'s default)
    const A = tmpA.data;
    A[0] = covariance[0];
    A[1] = covariance[1];
    A[2] = covariance[2];
    A[3] = covariance[1];
    A[4] = covariance[3];
    A[5] = covariance[4];
    A[6] = covariance[2];
    A[7] = covariance[4];
    A[8] = covariance[5];
    // `svd` only writes `W`, `U` and `V`, so they are reused
    svd(tmpA, tmpW, tmpU, tmpV);
    const U = tmpU.data,
      W = tmpW.data;
    const n3 = count / 3;

    const origin = Vec3.clone(mean);
    const dirA = Vec3.create(U[0], U[3], U[6]);
    const dirB = Vec3.create(U[1], U[4], U[7]);
    const dirC = Vec3.create(U[2], U[5], U[8]);
    Vec3.scale(dirA, dirA, Math.sqrt(W[0] / n3));
    Vec3.scale(dirB, dirB, Math.sqrt(W[1] / n3));
    Vec3.scale(dirC, dirC, Math.sqrt(W[2] / n3));

    return Axes3D.create(origin, dirA, dirB, dirC);
  }

  export function calculateNormalizedAxes(momentsAxes: Axes3D): Axes3D {
    const a = Axes3D.clone(momentsAxes);
    if (Vec3.magnitude(a.dirC) < EPSILON) {
      Vec3.cross(a.dirC, a.dirA, a.dirB);
    }
    return Axes3D.normalize(a, a);
  }

  const tmpBoxVec = Vec3();
  /**
   * Get the scale/length for each dimension for a box around the axes
   * to enclose the given positions
   */
  export function calculateBoxAxes(positions: NumberArray, momentsAxes: Axes3D): Axes3D {
    if (positions.length === 3) {
      return Axes3D.clone(momentsAxes);
    }

    let d1a = -Infinity;
    let d1b = -Infinity;
    let d2a = -Infinity;
    let d2b = -Infinity;
    let d3a = -Infinity;
    let d3b = -Infinity;

    const center = momentsAxes.origin;
    const a = calculateNormalizedAxes(momentsAxes);

    // the points' distances from the center along each axis (unit vectors), inlined: the same as their projections'
    const [cx, cy, cz] = center;
    const [ax, ay, az] = a.dirA;
    const [bx, by, bz] = a.dirB;
    const [ex, ey, ez] = a.dirC;
    for (let i = 0, il = positions.length; i < il; i += 3) {
      const x = positions[i] - cx;
      const y = positions[i + 1] - cy;
      const z = positions[i + 2] - cz;
      const d1 = x * ax + y * ay + z * az;
      const d2 = x * bx + y * by + z * bz;
      const d3 = x * ex + y * ey + z * ez;
      if (d1 > 0) {
        if (d1 > d1a) d1a = d1;
      } else if (-d1 > d1b) d1b = -d1;
      if (d2 > 0) {
        if (d2 > d2a) d2a = d2;
      } else if (-d2 > d2b) d2b = -d2;
      if (d3 > 0) {
        if (d3 > d3a) d3a = d3;
      } else if (-d3 > d3b) d3b = -d3;
    }

    return boxAxesOfExtents(momentsAxes, [-d1b, d1a, -d2b, d2a, -d3b, d3a]);
  }

  /**
   * The box axes of points from their `momentsAxes` and the least and largest of their distances from its origin along
   * each of its normalized axes (`calculateNormalizedAxes`: a, b, then c), for callers that read the points without a
   * positions array
   */
  export function boxAxesOfExtents(momentsAxes: Axes3D, extents: ArrayLike<number>): Axes3D {
    const center = momentsAxes.origin;
    const a = calculateNormalizedAxes(momentsAxes);
    const d1a = extents[1];
    const d1b = -extents[0];
    const d2a = extents[3];
    const d2b = -extents[2];
    const d3a = extents[5];
    const d3b = -extents[4];

    const dirA = Vec3.setMagnitude(Vec3(), a.dirA, (d1a + d1b) / 2);
    const dirB = Vec3.setMagnitude(Vec3(), a.dirB, (d2a + d2b) / 2);
    const dirC = Vec3.setMagnitude(Vec3(), a.dirC, (d3a + d3b) / 2);

    const okDirA = Vec3.isFinite(dirA);
    const okDirB = Vec3.isFinite(dirB);
    const okDirC = Vec3.isFinite(dirC);

    const origin = Vec3();
    const addCornerHelper = function (d1: number, d2: number, d3: number) {
      Vec3.copy(tmpBoxVec, center);

      if (okDirA) Vec3.scaleAndAdd(tmpBoxVec, tmpBoxVec, a.dirA, d1);
      if (okDirB) Vec3.scaleAndAdd(tmpBoxVec, tmpBoxVec, a.dirB, d2);
      if (okDirC) Vec3.scaleAndAdd(tmpBoxVec, tmpBoxVec, a.dirC, d3);
      Vec3.add(origin, origin, tmpBoxVec);
    };
    addCornerHelper(d1a, d2a, d3a);
    addCornerHelper(d1a, d2a, -d3b);
    addCornerHelper(d1a, -d2b, -d3b);
    addCornerHelper(d1a, -d2b, d3a);
    addCornerHelper(-d1b, -d2b, -d3b);
    addCornerHelper(-d1b, -d2b, d3a);
    addCornerHelper(-d1b, d2a, d3a);
    addCornerHelper(-d1b, d2a, -d3b);
    Vec3.scale(origin, origin, 1 / 8);

    return Axes3D.create(origin, dirA, dirB, dirC);
  }
}

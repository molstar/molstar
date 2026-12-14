/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author Alexander Rose <alexander.rose@weirdbyte.de>
 */

import { describe, expect, it } from 'vitest';
import { Interval, OrderedSet } from '@molstar/core/data/int';
import { Frustum3D } from '@molstar/core/math/geometry/primitives/frustum3d';
import { Plane3D } from '@molstar/core/math/geometry/primitives/plane3d';
import { Mat4, Vec3 } from '@molstar/core/math/linear-algebra';
import type { ParticleList } from '@molstar/model/model/particles/particle-list';
import { getNearIndices, getNearRegion, isNearWithin, NearFresh, setNearCorners } from '../target/near-copies.js';

/** a perspective view from `eye` down -z (fov 90 degrees, square), its camera plane through the eye */
function view(eye: Vec3) {
  const projection = Mat4.perspective(Mat4(), -0.1, 0.1, 0.1, -0.1, 0.1, 10000);
  const camera = Mat4.lookAt(Mat4(), eye, Vec3.add(Vec3(), eye, Vec3.create(0, 0, -1)), Vec3.create(0, 1, 0));
  const frustum = Frustum3D.fromProjectionMatrix(Frustum3D(), Mat4.mul(Mat4(), projection, camera));
  const plane = Plane3D.fromNormalAndCoplanarPoint(Plane3D(), Vec3.create(0, 0, -1), eye);
  return { frustum, plane };
}

describe("a level's copies near a view", () => {
  it("has the corners of a view's volume to a depth, none for one without an end", () => {
    const { frustum, plane } = view(Vec3.create(5, 0, 0));
    const corners = new Float32Array(24);
    expect(setNearCorners(plane, frustum, 100, corners)).toBe(true);
    // the eye four times, then the square at the depth: 100 to each side at 90 degrees
    for (let k = 0; k < 4; ++k) {
      expect(Array.from(corners.subarray(k * 3, k * 3 + 3)).map((x) => Math.round(x) + 0)).toEqual([5, 0, 0]);
    }
    const far = [4, 5, 6, 7].map((k) => Array.from(corners.subarray(k * 3, k * 3 + 3)).map((x) => Math.round(x)));
    expect(far.map((c) => c[2])).toEqual([-100, -100, -100, -100]);
    expect(new Set(far.map((c) => `${c[0] - 5},${c[1]}`))).toEqual(
      new Set(['100,100', '100,-100', '-100,100', '-100,-100']),
    );
    expect(setNearCorners(plane, frustum, 1e9, corners)).toBe(false);
    expect(setNearCorners(plane, frustum, -1, corners)).toBe(false);
  });

  it('holds a view that moves a little, not one that moves off', () => {
    const corners = new Float32Array(24);
    const at = (x: number) => {
      const { frustum, plane } = view(Vec3.create(x, 0, 0));
      setNearCorners(plane, frustum, 100, corners);
      return corners;
    };
    const region = getNearRegion(at(0));
    expect(region).not.toBe('all');
    expect(isNearWithin(at(0), region, NearFresh)).toBe(true);
    expect(isNearWithin(at(30), region, NearFresh)).toBe(true);
    expect(isNearWithin(at(250), region, 1)).toBe(false);
    // every region holds every view
    expect(isNearWithin(at(1e6), 'all', 1)).toBe(true);
  });

  it('takes the copies within a region, placed by the transform; all for all, the nearest for none', () => {
    const coordinates = new Float32Array(10 * 3);
    for (let i = 0; i < 10; ++i) coordinates[i * 3] = i * 10;
    const particles = { coordinates } as unknown as ParticleList;
    const indices = Interval.ofBounds(0, 10) as OrderedSet<number>;
    const region = { center: Vec3.create(40, 0, 0), radius: 12 };
    const none = Mat4.identity();
    expect(getNearIndices(particles, indices, 'all', 0, none)).toBe(indices);
    const near = getNearIndices(particles, indices, region, 0, none);
    expect(OrderedSet.toArray(near)).toEqual([3, 4, 5]);
    expect(OrderedSet.toArray(getNearIndices(particles, indices, region, 10, none))).toEqual([2, 3, 4, 5, 6]);
    expect(getNearIndices(particles, indices, { center: region.center, radius: 100 }, 0, none)).toBe(indices);
    // none within: the nearest
    expect(
      OrderedSet.toArray(getNearIndices(particles, indices, { center: Vec3.create(200, 0, 0), radius: 5 }, 0, none)),
    ).toEqual([9]);
    // the list moved 20 along x
    const moved = Mat4.fromTranslation(Mat4(), Vec3.create(20, 0, 0));
    expect(OrderedSet.toArray(getNearIndices(particles, indices, region, 0, moved))).toEqual([1, 2, 3]);
  });

  it('takes the same copies of many by a grid over them as by reading each', () => {
    const n = 5000;
    const coordinates = new Float32Array(n * 3);
    let seed = 7;
    const random = () => (seed = (seed * 16807) % 2147483647) / 2147483647;
    for (let i = 0; i < n * 3; ++i) coordinates[i] = random() * 1000;
    const particles = { coordinates } as unknown as ParticleList;
    const indices = Interval.ofBounds(0, n) as OrderedSet<number>;
    const moved = Mat4.fromTranslation(Mat4(), Vec3.create(20, -10, 5));
    for (const transform of [Mat4.identity(), moved]) {
      for (const region of [
        { center: Vec3.create(500, 500, 500), radius: 150 },
        { center: Vec3.create(0, 0, 0), radius: 300 },
        { center: Vec3.create(500, 500, 500), radius: 5000 },
        { center: Vec3.create(-4000, 0, 0), radius: 10 },
      ]) {
        const read = getNearIndices(particles, indices, region, 12, transform);
        const looked = getNearIndices(particles, indices, region, 12, transform, 1);
        expect(OrderedSet.toArray(looked)).toEqual(OrderedSet.toArray(read));
      }
    }
  });
});

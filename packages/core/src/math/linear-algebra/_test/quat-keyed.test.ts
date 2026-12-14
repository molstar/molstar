/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

import { describe, expect, it } from 'vitest';
import { Quat } from '../3d/quat.js';
import { Vec3 } from '../3d/vec3.js';

describe('Quat.fromKeyedUniform', () => {
  it('is of unit length, the same for a key in any order, another for another key, seed or draw', () => {
    const q = Quat();
    const forward: Quat[] = [];
    for (let k = 0; k < 200; ++k) {
      expect(Quat.fromKeyedUniform(q, 3, k)).toBe(q);
      expect(Quat.magnitude(q)).toBeCloseTo(1, 12);
      forward.push(Quat.clone(q));
    }
    for (let k = 199; k >= 0; --k) expect(Quat.fromKeyedUniform(Quat(), 3, k)).toEqual(forward[k]);
    const first = forward[0];
    expect(forward.slice(1).some((r) => Quat.exactEquals(r, first))).toBe(false);
    expect(Quat.fromKeyedUniform(Quat(), 4, 0)).not.toEqual(first);
    expect(Quat.fromKeyedUniform(Quat(), 3, 0, 3)).not.toEqual(first);
  });

  it('is uniform over the rotations', () => {
    const n = 20_000;
    const q = Quat();
    const v = Vec3();
    const bins = 10;
    const heights = new Array(bins).fill(0);
    const angles = new Array(bins).fill(0);
    const outer = Array.from({ length: 4 }, () => [0, 0, 0, 0]);
    for (let k = 0; k < n; ++k) {
      Quat.fromKeyedUniform(q, 17, k);
      for (let i = 0; i < 4; ++i) for (let j = 0; j < 4; ++j) outer[i][j] += (q[i] * q[j]) / n;
      // the image of an axis is uniform on the sphere: its height is uniform in [-1, 1] (Archimedes)
      Vec3.transformQuat(v, Vec3.create(1, 0, 0), q);
      heights[Math.min(bins - 1, Math.floor(((v[2] + 1) / 2) * bins))]++;
      // the angle of a uniform rotation has the distribution function (a - sin a) / pi
      const a = 2 * Math.acos(Math.min(1, Math.abs(q[3])));
      angles[Math.min(bins - 1, Math.floor(((a - Math.sin(a)) / Math.PI) * bins))]++;
    }
    for (let i = 0; i < 4; ++i) for (let j = 0; j < 4; ++j) expect(outer[i][j]).toBeCloseTo(i === j ? 0.25 : 0, 2);
    // the 99.99th percentile of a chi-square of 9 degrees of freedom is 33.7
    const chi = (counts: number[]) => counts.reduce((c, k) => c + (k - n / bins) ** 2 / (n / bins), 0);
    expect(chi(heights)).toBeLessThan(33.7);
    expect(chi(angles)).toBeLessThan(33.7);
  });
});

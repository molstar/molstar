/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author Alexander Rose <alexander.rose@weirdbyte.de>
 */

import { describe, expect, it } from 'vitest';
import { Box3D } from '@molstar/core/math/geometry/primitives/box3d';
import { Vec3 } from '@molstar/core/math/linear-algebra';
import { estimateGaussianSurfaceVertexCount } from '../visual/gaussian-surface-mesh.js';
import { estimateMolecularSurfaceVertexCount } from '../visual/molecular-surface-mesh.js';
import { estimateBlobSurfaceVertexCount } from '../visual/util/blob-surface-gpu.js';

describe("a Gaussian surface's estimated vertex count", () => {
  const compute = { maxStorageBufferSize: 2 ** 31 - 4 };

  it('is by its atoms and its grid, fewer an atom at coarse grids', () => {
    const at = (resolution: number) =>
      (estimateGaussianSurfaceVertexCount(compute, 1000, resolution) * resolution ** 2) / 1000;
    expect(at(1)).toBeCloseTo(75);
    expect(at(6)).toBeCloseTo(75);
    // at least the medians measured, with the ranges' headroom well above them
    for (const [resolution, median] of [
      [8, 40],
      [16, 23],
      [32, 13],
    ]) {
      expect(at(resolution)).toBeGreaterThan(median);
      expect(at(resolution)).toBeLessThan(75);
    }
  });

  it('is of as many as the buffers of the device take, not of a fixed number', () => {
    // a target of 1.7 M atoms at 2 Å: 26 M, its range of 1.5 times the estimate
    const large = estimateGaussianSurfaceVertexCount(compute, 1_703_696, 2);
    expect(large * 1.5).toBeGreaterThan(26_188_776);
    for (const maxStorageBufferSize of [2 ** 27, 2 ** 31 - 4]) {
      const count = estimateGaussianSurfaceVertexCount({ maxStorageBufferSize }, 1e9, 1);
      // the range's bytes: 12 a triangle
      expect((count / 3) * 1.5 * 12).toBeLessThanOrEqual(maxStorageBufferSize / 2);
    }
  });
});

describe("a molecular surface's estimated vertex count", () => {
  it('is by its atoms and its grid, up to the buffers of the device', () => {
    const count = (maxStorageBufferSize: number, atoms: number, resolution: number) =>
      estimateMolecularSurfaceVertexCount({ maxStorageBufferSize }, atoms, resolution);
    expect(count(2 ** 31 - 4, 1000, 2)).toBeCloseTo(17_500);
    // beyond 8 M
    expect(count(2 ** 31 - 4, 400_000, 1)).toBeCloseTo(28_000_000);
    expect((count(2 ** 27, 1e9, 1) / 3) * 1.5 * 12).toBeLessThanOrEqual(2 ** 26);
  });
});

describe("a blob surface's estimated vertex count", () => {
  const limits = { maxStorageBufferSize: 2 ** 31 - 4 };
  const props = { blobSize: 30, radiusOffset: 0, resolution: 5 };
  /** balls of `count` atoms within 10 Å, `distance` apart along x */
  const balls = (n: number, count: number, distance: number) => {
    const data = new Float32Array(n * count * 4);
    const box = Box3D.create(Vec3.create(-10, -10, -10), Vec3.create((n - 1) * distance + 10, 10, 10));
    for (let i = 0; i < n * count; ++i) {
      const a = i * 2.4;
      const r = 10 * Math.cbrt(((i % count) + 0.5) / count);
      data.set([Math.floor(i / count) * distance + r * Math.cos(a), r * Math.sin(a), 0, 1.7], 4 * i);
    }
    return { count: n * count, data, box, maxRadius: 1.7 };
  };
  const estimate = (atoms: ReturnType<typeof balls>, p: Partial<typeof props> = {}) =>
    estimateBlobSurfaceVertexCount(limits, atoms, { ...props, ...p });

  it('is by its blobs, not its atoms or its box', () => {
    const one = estimate(balls(1, 1000, 0));
    expect(one).toBeGreaterThan(0);
    expect(estimate(balls(1, 100, 0))).toBe(one);
    // two blobs far apart: each its surface, whatever is between them
    const far = estimate(balls(2, 100, 3000));
    expect(far / one).toBeGreaterThan(1.9);
    expect(far / one).toBeLessThan(2 * 1.5 + 0.1);
    expect(estimate(balls(2, 100, 30000))).toBe(far);
  });

  it('is of the cells of its grid, more with a larger offset', () => {
    const atoms = balls(3, 200, 60);
    expect(estimate(atoms, { resolution: 2.5 }) / estimate(atoms)).toBeCloseTo(4, 1);
    expect(estimate(atoms, { radiusOffset: 5 })).toBeGreaterThan(estimate(atoms));
    expect(estimate({ ...atoms, count: 0 })).toBe(0);
  });

  it('is up to the buffers of the device', () => {
    const atoms = balls(10, 100, 100);
    expect(estimate(atoms, { resolution: 0.05 })).toBeGreaterThan(2 ** 23);
    const count = estimateBlobSurfaceVertexCount({ maxStorageBufferSize: 2 ** 27 }, atoms, {
      ...props,
      resolution: 0.01,
    });
    expect((count / 3) * 1.5 * 12).toBeLessThanOrEqual(2 ** 26);
  });
});

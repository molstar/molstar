/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author Alexander Rose <alexander.rose@weirdbyte.de>
 */

import { describe, expect, it } from 'vitest';
import { PCG } from '@molstar/core/data/util/hash-functions';
import { NearestGrid3D } from '../lookup3d/nearest-grid.js';

function bruteNearestSq(px: Float64Array, py: Float64Array, pz: Float64Array, x: number, y: number, z: number) {
  let bestSq = Infinity;
  for (let i = 0; i < px.length; ++i) {
    const dSq = (px[i] - x) ** 2 + (py[i] - y) ** 2 + (pz[i] - z) ** 2;
    if (dSq < bestSq) bestSq = dSq;
  }
  return bestSq;
}

function points(n: number, spread: (r: () => number) => [number, number, number], seed: number) {
  const pcg = new PCG(seed);
  const r = () => pcg.float();
  const x = new Float64Array(n),
    y = new Float64Array(n),
    z = new Float64Array(n);
  for (let i = 0; i < n; ++i) [x[i], y[i], z[i]] = spread(r);
  return { x, y, z };
}

/** every query's answer is at the brute-force nearest distance (ties may pick either point) */
function expectExact(
  p: { x: Float64Array; y: Float64Array; z: Float64Array },
  grid: NearestGrid3D,
  queries: number,
  range: [number, number],
  seed: number,
) {
  const pcg = new PCG(seed);
  const q = () => range[0] + pcg.float() * (range[1] - range[0]);
  for (let j = 0; j < queries; ++j) {
    const x = q(),
      y = q(),
      z = q();
    const i = grid.nearest(x, y, z);
    expect(i).toBeGreaterThanOrEqual(0);
    const dSq = (p.x[i] - x) ** 2 + (p.y[i] - y) ** 2 + (p.z[i] - z) ** 2;
    expect(dSq).toBe(bruteNearestSq(p.x, p.y, p.z, x, y, z));
  }
}

describe('NearestGrid3D', () => {
  it('matches brute force on a uniform cloud, with and without a cell size', () => {
    const p = points(500, (r) => [r() * 100, r() * 100, r() * 100], 1);
    for (const cellSize of [undefined, 3, 12, 50]) {
      const grid = new NearestGrid3D(500, cellSize);
      grid.build(p.x, p.y, p.z);
      expectExact(p, grid, 300, [-10, 110], 2);
    }
  });

  it('matches brute force for queries far outside the grid', () => {
    const p = points(100, (r) => [r() * 10, r() * 10, r() * 10], 3);
    const grid = new NearestGrid3D(100, 2);
    grid.build(p.x, p.y, p.z);
    expectExact(p, grid, 100, [-500, 500], 4);
  });

  it('matches brute force on a sparse spread (coarsened cells)', () => {
    // two far-apart clumps: a fine cell would make a huge, empty grid
    const p = points(200, (r) => (r() < 0.5 ? [r(), r(), r()] : [1e4 + r(), 1e4 + r(), r()]), 5);
    const grid = new NearestGrid3D(200, 0.1);
    grid.build(p.x, p.y, p.z);
    expectExact(p, grid, 100, [-2, 3], 6);
    expectExact(p, grid, 100, [1e4 - 2, 1e4 + 3], 7);
    expectExact(p, grid, 20, [-10, 1e4 + 10], 8);
  });

  it('matches brute force on a flat and a linear spread', () => {
    const flat = points(300, (r) => [r() * 50, r() * 50, 0], 7);
    const flatGrid = new NearestGrid3D(300);
    flatGrid.build(flat.x, flat.y, flat.z);
    expectExact(flat, flatGrid, 200, [-5, 55], 8);

    const line = points(300, (r) => [r() * 50, 0, 0], 9);
    const lineGrid = new NearestGrid3D(300);
    lineGrid.build(line.x, line.y, line.z);
    expectExact(line, lineGrid, 200, [-5, 55], 10);
  });

  it('handles a single point, coincident points and no points', () => {
    const one = new NearestGrid3D(1);
    one.build([4], [5], [6]);
    expect(one.nearest(-100, 0, 100)).toBe(0);

    const same = new NearestGrid3D(3);
    same.build([1, 1, 1], [2, 2, 2], [3, 3, 3]);
    expect([0, 1, 2]).toContain(same.nearest(0, 0, 0));

    const none = new NearestGrid3D(0);
    none.build([], [], []);
    expect(none.nearest(0, 0, 0)).toBe(-1);
  });

  it('stays exact with any hint', () => {
    const p = points(400, (r) => [r() * 60, r() * 60, r() * 60], 11);
    const grid = new NearestGrid3D(400, 6);
    grid.build(p.x, p.y, p.z);
    const pcg = new PCG(12);
    for (let j = 0; j < 300; ++j) {
      const x = pcg.float() * 60,
        y = pcg.float() * 60,
        z = pcg.float() * 60;
      // a random hint: mostly far from the query
      const i = grid.nearest(x, y, z, Math.floor(pcg.float() * 400));
      const dSq = (p.x[i] - x) ** 2 + (p.y[i] - y) ** 2 + (p.z[i] - z) ** 2;
      expect(dSq).toBe(bruteNearestSq(p.x, p.y, p.z, x, y, z));
    }
  });

  it('leaves out non-finite points and answers a non-finite query with its hint', () => {
    const grid = new NearestGrid3D(4, 5);
    grid.build([0, Number.NaN, 10, Infinity], [0, 0, 0, 0], [0, 0, 0, 0]);
    expect(grid.nearest(1, 0, 0)).toBe(0);
    expect(grid.nearest(9, 0, 0)).toBe(2);
    // a hint that was left out is no starting point
    expect(grid.nearest(9, 0, 0, 1)).toBe(2);
    expect(grid.nearest(Number.NaN, 0, 0, 2)).toBe(2);
    expect(grid.nearest(Number.NaN, 0, 0)).toBe(-1);

    const none = new NearestGrid3D(2);
    none.build([Number.NaN, 1], [0, Number.NaN], [0, 0]);
    expect(none.nearest(0, 0, 0)).toBe(-1);
  });

  it('treats a cell size that is not positive and finite as unset', () => {
    // coplanar: a zero cell size would make a zero-thickness grid
    const p = points(50, (r) => [r() * 20, r() * 20, 0], 13);
    for (const cellSize of [0, -1, Number.NaN, Infinity]) {
      const grid = new NearestGrid3D(50, cellSize);
      grid.build(p.x, p.y, p.z);
      expectExact(p, grid, 50, [-5, 25], 14);
    }
  });

  it('answers queries far outside the grid and among near-coincident points at once', () => {
    const grid = new NearestGrid3D(2, 2);
    grid.build([0, 1], [0, 0], [0, 0]);
    expect(grid.nearest(1e12, 0, 0)).toBe(1);
    expect(grid.nearest(-1e12, 5, 5)).toBe(0);
    const close = new NearestGrid3D(2);
    close.build([0, 1e-10], [0, 0], [0, 0]);
    expect(close.nearest(1, 1, 0)).toBe(1);
    // about 1e16 cells away (cells of 1e-10): past where the rounds stop, the points are scanned
    expect(close.nearest(-1e6, 0, 0)).toBe(0);
    expect(close.nearest(1e6, 0, 0)).toBe(1);
  });

  it('keeps the cell count under its cap for a linear spread', () => {
    // 1e11 apart with 1-unit cells would be 1e11 cells
    const grid = new NearestGrid3D(2, 1);
    grid.build([0, 1e11], [0, 0], [0, 0]);
    expect(grid.nearest(1e11 - 3, 0, 0)).toBe(1);
    expect((grid as unknown as { cellStart: Int32Array }).cellStart.length).toBeLessThanOrEqual(8 * 2 + 4096 + 1);
  });

  it('rebuilds in place when the points move', () => {
    const grid = new NearestGrid3D(2, 1);
    grid.build([0, 10], [0, 0], [0, 0]);
    expect(grid.nearest(1, 0, 0)).toBe(0);
    grid.build([100, 2], [0, 0], [0, 0]);
    expect(grid.nearest(1, 0, 0)).toBe(1);
  });
});

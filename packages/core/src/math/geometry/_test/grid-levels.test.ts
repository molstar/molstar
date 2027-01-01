/**
 * Copyright (c) 2026 Mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author Alexander Rose <alexander.rose@weirdbyte.de>
 */

import { describe, expect, it } from 'vitest';
import {
  countGridArea,
  createCoarserGrid,
  getCoarserWeights,
  getGridArea,
  getGridLevelIsoValue,
  getGridLevels,
  GridAreaDepths,
  type GridAreaRange,
  GridAreaLines,
} from '../grid-levels.js';

type Dim = readonly [number, number, number];

const stridesOf = (n: Dim) => [1, n[0], n[0] * n[1]];

function createGrid(dim: Dim, value: (x: number, y: number, z: number) => number) {
  const data = new Float32Array(dim[0] * dim[1] * dim[2]);
  let o = 0;
  for (let z = 0; z < dim[2]; ++z) {
    for (let y = 0; y < dim[1]; ++y) for (let x = 0; x < dim[0]; ++x) data[o++] = value(x, y, z);
  }
  return data;
}

function getRange(data: ArrayLike<number>, below = false): GridAreaRange {
  let mean = 0;
  for (let i = 0; i < data.length; ++i) mean += data[i] / data.length;
  let sum = 0;
  for (let i = 0; i < data.length; ++i) sum += (data[i] - mean) ** 2;
  return { mean, sigma: Math.sqrt(sum / data.length), below };
}

/** a ball of radius `r` at the middle of a grid of `n`³, its values falling off to 0 */
const createBall = (n: number, r: number, sign = 1) =>
  createGrid([n, n, n], (x, y, z) => {
    const c = (n - 1) / 2;
    return sign * Math.exp(-((Math.hypot(x - c, y - c, z - c) / r) ** 2) * Math.LN2);
  });

describe('grid levels', () => {
  it('halves the points per axis over the same box, down to a few cells', () => {
    const levels = getGridLevels([256, 256, 256], false);
    expect(levels.map((l) => l.dim[0])).toEqual([256, 129, 65, 33, 17, 9]);
    for (const { dim, step } of levels) expect((dim[0] - 1) * step[0]).toBeCloseTo(255, 6);
  });

  it('halves the points of a period, an axis of odd counts too', () => {
    const levels = getGridLevels([80, 100, 144], true);
    expect(levels.map((l) => l.dim)).toEqual([
      [80, 100, 144],
      [40, 50, 72],
      [20, 25, 36],
      [10, 13, 18],
      [5, 7, 9],
    ]);
    for (const { dim, step } of levels) {
      [80, 100, 144].forEach((n, k) => {
        expect(dim[k] * step[k]).toBeCloseTo(n, 6);
      });
    }
  });

  it('has one level where the grid is a few cells already, and keeps an axis of one point', () => {
    expect(getGridLevels([9, 9, 9], false)).toHaveLength(1);
    expect(getGridLevels([64, 64, 1], false).map((l) => l.dim[2])).toEqual([1, 1, 1, 1]);
  });

  it('weighs at most three points an axis, their sum 1', () => {
    for (const periodic of [true, false]) {
      for (const n of [5, 8, 13, 256, 271]) {
        const m = getGridLevels([n, 1, 1], periodic, 1)[1].dim[0];
        for (let i = 0; i < m; ++i) {
          const { first, weights } = getCoarserWeights(i, n, m, periodic);
          expect(weights.length).toBeLessThanOrEqual(3);
          expect(weights.reduce((a, b) => a + b, 0)).toBeCloseTo(1, 6);
          if (!periodic) {
            expect(first).toBeGreaterThanOrEqual(0);
            expect(first + weights.length).toBeLessThanOrEqual(n);
          }
        }
      }
    }
  });

  it('keeps the mean of a period, and a value that is the same everywhere', () => {
    const dim: Dim = [12, 9, 7];
    const data = createGrid(dim, (x, y, z) => Math.sin(x * 1.3) + Math.cos(y * 2.1) * z);
    const mean = (d: ArrayLike<number>) => Array.from(d).reduce((a, b) => a + b, 0) / d.length;
    const [, { dim: coarser }] = getGridLevels(dim, true, 1);
    expect(mean(createCoarserGrid(data, dim, stridesOf(dim), coarser, true))).toBeCloseTo(mean(data), 5);
    const same = createCoarserGrid(new Float32Array(data.length).fill(3), dim, stridesOf(dim), [7, 5, 4], false);
    for (const v of same) expect(v).toBeCloseTo(3, 5);
  });

  it('reads the data by its strides', () => {
    const dim: Dim = [9, 8, 7];
    const value = (x: number, y: number, z: number) => x * 5 + y * y - z * x;
    const data = createGrid(dim, value);
    // z fastest
    const turned = createGrid([7, 8, 9], (z, y, x) => value(x, y, z));
    const strides = [7 * 8, 7, 1];
    const a = createCoarserGrid(data, dim, stridesOf(dim), [5, 5, 4], false);
    const b = createCoarserGrid(turned, dim, strides, [5, 5, 4], false);
    a.forEach((v, i) => {
      expect(b[i]).toBeCloseTo(v, 4);
    });
    const range = getRange(data);
    expect(countGridArea(turned, dim, strides, false, range)).toEqual(
      countGridArea(data, dim, stridesOf(dim), false, range),
    );
  });
});

describe('the area a value encloses', () => {
  it('is what a ball covers of the lines', () => {
    const n = 48;
    const data = createBall(n, 12);
    const range = getRange(data);
    const counts = countGridArea(data, [n, n, n], stridesOf([n, n, n]), false, range);
    const disc = (Math.PI * 12 ** 2) / (n - 1) ** 2;
    expect(getGridArea(counts, 0, 0.5, range) / disc).toBeGreaterThan(0.97);
    expect(getGridArea(counts, 0, 0.5, range) / disc).toBeLessThan(1.03);
    // every line counted once a slab
    for (let d = 0; d < GridAreaDepths; ++d) {
      expect(getGridArea(counts, d, -10, range)).toBeCloseTo(1, 6);
    }
    expect(counts.reduce((a, b) => a + b, 0)).toBe(3 * GridAreaLines ** 2 * (2 ** GridAreaDepths - 1));
  });

  for (const sign of [1, -1]) {
    it(`is kept at every level by a value of its own (${sign > 0 ? 'above' : 'below'} the mean)`, () => {
      let dim: Dim = [64, 64, 64];
      let data: Float32Array = createBall(64, 9, sign);
      const range = getRange(data, sign < 0);
      const finest = countGridArea(data, dim, stridesOf(dim), false, range);
      const area = getGridArea(finest, 0, sign * 0.5, range);
      let last = 0.5;
      for (const level of getGridLevels(dim, false).slice(1)) {
        data = createCoarserGrid(data, dim, stridesOf(dim), level.dim, false);
        dim = level.dim;
        const counts = countGridArea(data, dim, stridesOf(dim), false, range);
        const value = getGridLevelIsoValue(finest, counts, sign * 0.5, range)!;
        expect(getGridArea(counts, 0, value, range) / area).toBeCloseTo(1, 2);
        // a ball's middle is averaged away
        expect(sign * value).toBeLessThanOrEqual(last + 0.01);
        last = sign * value;
      }
    });
  }

  it('is told in slabs where nearly every line is covered', () => {
    // balls about every point of a lattice: a line through the box meets one nearly always
    const dim: Dim = [48, 48, 48];
    const wave = (v: number) => Math.cos((v * 2 * Math.PI) / 12);
    const data = createGrid(dim, (x, y, z) => wave(x + 0.3 * y) + wave(y + 0.3 * z) + wave(z + 0.3 * x));
    const range = getRange(data);
    const finest = countGridArea(data, dim, stridesOf(dim), false, range);
    expect(getGridArea(finest, 0, 0.8, range)).toBeGreaterThan(0.9);
    const [, level] = getGridLevels(dim, false);
    const coarser = createCoarserGrid(data, dim, stridesOf(dim), level.dim, false);
    const counts = countGridArea(coarser, level.dim, stridesOf(level.dim), false, range);
    const value = getGridLevelIsoValue(finest, counts, 0.8, range)!;
    expect(value).toBeLessThan(0.8);
    expect(getGridArea(counts, 5, value, range) / getGridArea(finest, 5, 0.8, range)).toBeGreaterThan(0.9);
    expect(getGridArea(counts, 5, value, range) / getGridArea(finest, 5, 0.8, range)).toBeLessThan(1.1);
  });

  it('has no value where the finest encloses nothing, nor trouble with one value everywhere', () => {
    const dim: Dim = [16, 16, 16];
    const data = createBall(16, 4);
    const range = getRange(data);
    const counts = countGridArea(data, dim, stridesOf(dim), false, range);
    expect(getGridLevelIsoValue(counts, counts, 1e6, range)).toBeUndefined();
    const flat = new Float32Array(16 ** 3).fill(2);
    const none = getRange(flat);
    const same = countGridArea(flat, dim, stridesOf(dim), false, none);
    expect(same.reduce((a, b) => a + b, 0)).toBe(3 * GridAreaLines ** 2 * (2 ** GridAreaDepths - 1));
  });
});

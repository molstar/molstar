/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author Alexander Rose <alexander.rose@weirdbyte.de>
 */

import { describe, expect, it } from 'vitest';
import { PCG } from '@molstar/core/data/util/hash-functions';
import { createLodCover } from '../lod-cover.js';
import { getLodPixelLevelsValue } from '../lod-levels.js';

const Strides = [1, 7, 49, 343];

/** The points of a grid of `n` an axis with `has`, in an order without a pattern */
function createPoints(n: number, has: (x: number, y: number, z: number) => boolean) {
  const random = new PCG(7);
  const points: number[][] = [];
  for (let x = 0; x < n; ++x)
    for (let y = 0; y < n; ++y) for (let z = 0; z < n; ++z) if (has(x, y, z)) points.push([x, y, z, 0]);
  for (let i = points.length - 1; i > 0; --i) {
    const j = Math.floor(random.float() * (i + 1));
    [points[i], points[j]] = [points[j], points[i]];
  }
  return { positions: Float32Array.from(points.flat()), count: points.length };
}

/** What every `stride`-th point of `radius` covers, in points' squares, along a direction that is none measured */
function getCovered({ positions, count }: ReturnType<typeof createPoints>, stride: number, radius: number) {
  const u = [0.8, -0.6, 0];
  const v = [0.36, 0.48, -0.8];
  const size = 400;
  const unit = 0.25;
  const view = new Uint8Array(size * size);
  for (let i = 0; i < count; i += stride) {
    const at = (w: number[]) =>
      (positions[i * 4] * w[0] + positions[i * 4 + 1] * w[1] + positions[i * 4 + 2] * w[2]) / unit + size / 2;
    const x = at(u);
    const y = at(v);
    const r = radius / unit;
    for (let b = Math.ceil(y - r); b <= y + r; ++b) {
      for (let a = Math.ceil(x - r); a <= x + r; ++a) {
        if ((a - x) ** 2 + (b - y) ** 2 <= r * r && a >= 0 && b >= 0 && a < size && b < size) view[b * size + a] = 1;
      }
    }
  }
  return view.reduce((sum, c) => sum + c, 0) * unit ** 2;
}

describe('the size of fewer items', () => {
  const noise = new PCG(3);
  const shapes = {
    'a ball of them, hiding each other': createPoints(30, (x, y, z) => Math.hypot(x - 15, y - 15, z - 15) < 13),
    'noise, apart from each other': createPoints(40, () => noise.float() < 0.04),
  };
  for (const [name, points] of Object.entries(shapes)) {
    for (const radius of [0.5, 1]) {
      it(`covers as much as all of them: ${name}, of radius ${radius}`, () => {
        const scales = createLodCover(points.positions, points.count).getScales(Strides, radius);
        expect(scales[0]).toBe(1);
        const all = getCovered(points, 1, radius);
        Strides.forEach((stride, j) => {
          expect(scales[j]).toBeLessThanOrEqual(Math.sqrt(stride) + 1e-6);
          expect(Math.abs(getCovered(points, stride, radius * scales[j]) / all - 1)).toBeLessThan(0.12);
        });
      });
    }
  }

  it('is that of as many as there are', () => {
    const of = (n: number, has: (x: number, y: number, z: number) => boolean) => {
      const { positions, count } = createPoints(n, has);
      return createLodCover(positions, count);
    };
    expect(of(1, () => false).getScales(Strides, 1)).toEqual([1, 1, 1, 1]);
    // one alone is as large at every level, and none grows once one alone is left
    expect(of(1, () => true).getScales(Strides, 1)).toEqual([1, 1, 1, 1]);
    const eight = of(2, () => true);
    const scales = eight.getScales([1, 7, 49, 343], 1);
    expect(scales[2]).toBe(scales[3]);
    expect(scales[3]).toBeLessThanOrEqual(Math.sqrt(8));
    // by their volume without a size
    expect(eight.getScales([1, 8, 64], 0)).toEqual([1, 2, 2]);
  });

  it('is not by chance where they cover next to nothing: each as large as what it stands for', () => {
    const random = new PCG(5);
    const { positions, count } = createPoints(60, () => random.float() < 0.01);
    for (const radius of [0.02, 0.0201]) {
      const scales = createLodCover(positions, count).getScales(Strides, radius);
      // (of the few left at the last, each stands for no more than the whole number of them leaves it)
      scales.forEach((s, j) => expect(s).toBeCloseTo(Math.sqrt(count / Math.ceil(count / Strides[j])), 6));
    }
  });

  it('is measured of large ones in as little time as of small ones', () => {
    const { positions, count } = createPoints(60, () => true);
    let reads = 0;
    const counted = new Proxy(positions, {
      get: (target, key) => {
        reads += 1;
        return target[key as unknown as number];
      },
    });
    const scales = createLodCover(counted, count).getScales(Strides, 10);
    // (a pass over all for the extents, one for the lines, a direction; the levels' own)
    expect(reads).toBeLessThan(3 * 3 * count * 3 * 1.3);
    expect(scales[3]).toBeGreaterThan(1);
    expect(scales[3]).toBeLessThan(3);
  });

  it('scales the levels, each from where the finer one is the pixel size', () => {
    const points = shapes['noise, apart from each other'];
    const cover = createLodCover(points.positions, points.count);
    const of = (cover?: ReturnType<typeof createLodCover>, overcover = 0) =>
      getLodPixelLevelsValue(points.count, 3, 0.5, 1, 1, undefined, { overcover }, cover);
    const without = of();
    const value = of(cover);
    expect(value.cover).toBe(cover);
    // the strides of items of the size they have, not those that draw small ones as large as large ones
    expect(value.map((l) => l[4])).toEqual(Strides);
    expect(without[1][4]).toBe(56);
    const scales = cover.getScales(
      value.map((l) => l[4]),
      0.5,
    );
    value.forEach((l, j) => {
      expect(l[3]).toBeCloseTo(scales[j], 6);
      // (spheres of 0.5 Å, 3 pixels)
      expect(l[0]).toBeCloseTo(j === 0 ? 0 : (2 * 0.5 * scales[j - 1]) / 3, 6);
      if (j > 0) expect(value[j - 1][1]).toBe(l[0]);
    });
    expect(value[2][3]).toBeGreaterThan(1.2 * Math.cbrt(49));
    // larger still by the levels' own overcover
    expect(of(cover, 1)[3][3] / value[3][3]).toBeCloseTo(of(undefined, 1)[3][3] / without[3][3], 3);
    // of several sizes as without, the measure kept for where they are of one again
    const several = getLodPixelLevelsValue(points.count, 3, 0.5, 1, 1, undefined, {}, cover, false);
    expect(several.map((l) => [...l])).toEqual(getLodPixelLevelsValue(points.count, 3, 0.5, 1, 1).map((l) => [...l]));
    expect(several.cover).toBe(cover);
    // kept where levels are off, for as they are on again
    expect(getLodPixelLevelsValue(points.count, 0, 1, 1, 1, undefined, undefined, cover).cover).toBe(cover);
  });
});

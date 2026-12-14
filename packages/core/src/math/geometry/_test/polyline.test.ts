/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

import { describe, expect, it } from 'vitest';
import { PCG } from '@molstar/core/data/util/hash-functions';
import { polylineLength, resamplePolyline, simplifyPolyline } from '../polyline.js';

const Dimensions = [2, 3] as const;

/** The points of a flat line, one by one */
const split = (line: ArrayLike<number>, dimension: number) =>
  Array.from({ length: line.length / dimension }, (_, i) =>
    Array.from({ length: dimension }, (_, c) => line[i * dimension + c]),
  );
const distance = (a: number[], b: number[]) => Math.hypot(...a.map((v, c) => v - b[c]));

/** The distance of `p` to the segment `ab`, by a ternary search along it: no projection, unlike what it checks */
function segmentDistance(p: number[], a: number[], b: number[]) {
  const at = (t: number) =>
    distance(
      p,
      a.map((v, c) => v + t * (b[c] - v)),
    );
  let lo = 0;
  let hi = 1;
  for (let i = 0; i < 80; ++i) {
    const third = (hi - lo) / 3;
    if (at(lo + third) < at(hi - third)) hi -= third;
    else lo += third;
  }
  return Math.min(at(0), at(1), at((lo + hi) / 2));
}

/** A seeded walk that bends, doubles back and repeats points */
function walk(count: number, dimension: number, seed: number) {
  const rng = new PCG(seed);
  const line: number[] = [];
  const at = Array.from({ length: dimension }, () => 10 * rng.float() - 5);
  const step = Array.from({ length: dimension }, () => rng.float() - 0.5);
  for (let i = 0; i < count; ++i) {
    line.push(...at);
    if (rng.float() < 0.1) continue;
    const back = rng.float() < 0.05 ? -1 : 1;
    for (let c = 0; c < dimension; ++c) {
      step[c] = back * (0.9 * step[c] + 0.2 * (rng.float() - 0.5));
      at[c] += step[c];
    }
  }
  return line;
}

describe('simplifyPolyline', () => {
  for (const dimension of Dimensions) {
    it(`keeps every point within the tolerance, in ${dimension}D`, () => {
      let dropped = 0;
      for (let seed = 1; seed <= 8; ++seed) {
        const line = walk(120, dimension, seed);
        // closed, its ends one point
        if (seed % 2 === 0) line.push(...line.slice(0, dimension));
        const points = split(line, dimension);
        let before = points.length;
        for (const tolerance of [0, 0.02, 0.2, 1]) {
          const kept = simplifyPolyline(line, dimension, tolerance);
          expect(kept[0]).toBe(0);
          expect(kept[kept.length - 1]).toBe(points.length - 1);
          for (let k = 1; k < kept.length; ++k) {
            expect(kept[k]).toBeGreaterThan(kept[k - 1]);
            for (let i = kept[k - 1] + 1; i < kept[k]; ++i) {
              expect(segmentDistance(points[i], points[kept[k - 1]], points[kept[k]])).toBeLessThan(tolerance + 1e-6);
              dropped++;
            }
          }
          expect(kept.length).toBeLessThanOrEqual(before);
          before = kept.length;
        }
        expect(before).toBeLessThan(points.length / 4);
      }
      expect(dropped).toBeGreaterThan(1000);
    });
  }

  it('drops what lies on the line, and keeps a corner farther than the tolerance', () => {
    expect([...simplifyPolyline([0, 0, 1, 0, 2, 0, 5, 0], 2, 0)]).toEqual([0, 3]);
    expect([...simplifyPolyline([0, 0, 1, 1, 2, 0], 2, 1)]).toEqual([0, 2]);
    expect([...simplifyPolyline([0, 0, 1, 1, 2, 0], 2, 0.99)]).toEqual([0, 1, 2]);
    // past the segment's end, though on its line
    expect([...simplifyPolyline([0, 0, 0, 9, 0, 0, 2, 0, 0], 3, 1)]).toEqual([0, 1, 2]);
    // a square, closed
    expect([...simplifyPolyline([0, 0, 2, 0, 2, 2, 0, 2, 0, 0], 2, 0.5)]).toEqual([0, 1, 2, 3, 4]);
  });

  it('takes no points, one point and repeated points', () => {
    expect([...simplifyPolyline([], 3, 1)]).toEqual([]);
    expect([...simplifyPolyline([1, 2, 3], 3, 1)]).toEqual([0]);
    expect([...simplifyPolyline([1, 2, 1, 2], 2, 0)]).toEqual([0, 1]);
    expect([...simplifyPolyline([1, 2, 1, 2, 1, 2, 1, 2], 2, 0)]).toEqual([0, 3]);
  });

  it('refuses a tolerance that is not one', () => {
    for (const tolerance of [-1, -1e-9, NaN]) {
      expect(() => simplifyPolyline([0, 0, 1, 1, 2, 0], 2, tolerance)).toThrow(RangeError);
    }
    expect([...simplifyPolyline([0, 0, 1, 1, 2, 0], 2, Infinity)]).toEqual([0, 2]);
  });

  it('simplifies a long line that splits at its end each time', () => {
    // each split takes one point off the end, so the spans left to split nest as deep as the line is long
    const n = 3000;
    const line = Array.from({ length: n }, (_, i) => [i, i % 2 === 0 ? 0 : n - i]).flat();
    expect(simplifyPolyline(line, 2, 0.5).length).toBeGreaterThan(n / 2);
  });
});

describe('resamplePolyline', () => {
  /** The point at an arc length, from the cumulative lengths */
  function pointAt(points: number[][], s: number) {
    let left = s;
    for (let i = 1; i < points.length; ++i) {
      const d = distance(points[i - 1], points[i]);
      if (left <= d && d > 0) return points[i - 1].map((v, c) => v + (left / d) * (points[i][c] - v));
      left -= d;
    }
    return points[points.length - 1];
  }

  for (const dimension of Dimensions) {
    it(`spaces points equally by arc length and keeps the ends, in ${dimension}D`, () => {
      for (let seed = 1; seed <= 8; ++seed) {
        const line = walk(60, dimension, seed);
        const points = split(line, dimension);
        const total = points.reduce((s, p, i) => (i > 0 ? s + distance(points[i - 1], p) : 0), 0);
        expect(polylineLength(line, dimension)).toBeCloseTo(total, 10);
        for (const n of [2, 3, 17, 60, 500]) {
          const out = new Float64Array(n * dimension);
          expect(resamplePolyline(out, line, dimension)).toBe(out);
          const resampled = split(out, dimension);
          expect(resampled[0]).toEqual(points[0]);
          expect(resampled[n - 1]).toEqual(points[points.length - 1]);
          resampled.forEach((p, i) => {
            expect(distance(p, pointAt(points, (i / (n - 1)) * total))).toBeLessThan(1e-9);
          });
        }
      }
    });
  }

  it('turns a corner by the length along it', () => {
    expect(resamplePolyline(new Array(10).fill(0), [0, 0, 3, 0, 3, 1], 2)).toEqual([0, 0, 1, 0, 2, 0, 3, 0, 3, 1]);
  });

  it('takes no points, one point, repeated points and one to fill', () => {
    const fill = (n: number, line: number[]) => [...resamplePolyline(new Float32Array(n).fill(-1), line, 2)];
    expect(fill(4, [])).toEqual([-1, -1, -1, -1]);
    expect(fill(0, [1, 2, 3, 4])).toEqual([]);
    expect(fill(6, [1, 2])).toEqual([1, 2, 1, 2, 1, 2]);
    expect(fill(6, [1, 2, 1, 2, 1, 2])).toEqual([1, 2, 1, 2, 1, 2]);
    expect(fill(6, [0, 0, 0, 0, 4, 0, 4, 0])).toEqual([0, 0, 2, 0, 4, 0]);
    expect(fill(2, [1, 2, 3, 4])).toEqual([1, 2]);
    expect(polylineLength([], 2)).toBe(0);
    expect(polylineLength([1, 2], 2)).toBe(0);
  });
});

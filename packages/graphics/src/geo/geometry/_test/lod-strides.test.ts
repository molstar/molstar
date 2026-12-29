/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author Alexander Rose <alexander.rose@weirdbyte.de>
 */

import { describe, expect, it } from 'vitest';
import {
  clampDimension,
  getDimensionScale,
  getDimensionStrides,
  getLodLevelsValue,
  getLodPixelLevels,
  getLodBallsLevelsValue,
  type LodBare,
  getLodPixelLevelsValue,
  LodBallsGrowth,
  LodBallsUntil,
  LodNominalRadius,
} from '../lod-levels.js';

/** the design's table: strides by 10, the chain's own scale biases (overcover 1: past the volume at the coarser levels) */
const Own = { strideStep: 10, overcover: 1 } as const;
const chain = getLodPixelLevels(3, Own);
const Count = 1_000_000;

/** strides and scales of levels 1 to 3 by dimension `d` at size factor 1 */
function levelsBy(d: number) {
  const value = getLodPixelLevelsValue(Count, 3, 1, LodNominalRadius, 1, d, Own);
  return { strides: value.slice(1).map((l) => l[4]), scales: value.slice(1).map((l) => l[3]) };
}

describe('levels of a ball & stick', () => {
  const get = (count: number, bare: LodBare = false, base = 1, growth: number = LodBallsGrowth, until = 1.15) =>
    getLodBallsLevelsValue(count, 3, 0.15, 1.7, growth, until, bare, base, 3);
  const spacefill = (count: number, base = 1) => getLodPixelLevelsValue(count, 3, 1, 1.7, base, 3);
  const ranges = (v: ReturnType<typeof get>) => v.map((l) => l.slice(0, 2));

  it("has every ball about as far as spacefill's every sphere, then spacefill's levels", () => {
    const levels = get(Count);
    const of = spacefill(Count);
    expect(levels[0][3]).toBe(1);
    expect(ranges(levels).slice(2)).toEqual(ranges(of).slice(2));
    expect(levels.slice(0, 2).map((l) => l[1])).toEqual([1.15, of[1][1]]);
    expect(levels[1][0]).toBe(1.15);
    expect(levels.map((l) => [l[2], l[4]])).toEqual(of.map((l) => [l[2], l[4]]));
    for (let i = 1; i < levels.length; ++i) expect(levels[i][3] * 0.15).toBeCloseTo(of[i][3], 6);
  });

  it('ends its balls by default within the finest level of spacefill', () => {
    expect(LodBallsUntil).toBeLessThan(spacefill(Count)[0][1]);
  });

  it("has spacefill's size at its finest level where it has no sticks at all", () => {
    const levels = get(Count, 'whole');
    expect(levels[0][3] * 0.15).toBeCloseTo(spacefill(Count)[0][3], 6);
    expect(ranges(levels)).toEqual(ranges(get(Count)));
    expect(levels.bare).toBe('whole');
  });

  it('has every sphere solid after balls that end early, up to the third of spacefill', () => {
    const levels = get(Count, false, 1, LodBallsGrowth, 0.5);
    const of = spacefill(Count);
    expect(ranges(levels)).toEqual([[0, 0.5], [0.5, of[1][1]], ...ranges(of).slice(2)]);
    expect([levels[1][2], levels[1][4]]).toEqual([Count * 6, 1]);
    expect(levels[1][3] * 0.15).toBeCloseTo(of[0][3], 6);
    expect(levels.slice(2).map((l) => [l[2], l[4]])).toEqual(of.slice(2).map((l) => [l[2], l[4]]));
  });

  it('leaves out the levels that balls drawn far reach past, its ranges in order', () => {
    const levels = get(Count, false, 1, LodBallsGrowth, 3);
    const of = spacefill(Count);
    expect(ranges(levels)).toEqual([[0, 3], [3, 3], [3, of[2][1]], ranges(of)[3]]);
  });

  it('grows the finest without its sticks alone, the ranges the same', () => {
    expect(get(Count, true)[0][3]).toBe(LodBallsGrowth);
    expect(get(Count, true).slice(1)).toEqual(get(Count).slice(1));
    expect(ranges(get(Count, true, 1, 1))).toEqual(ranges(get(Count)));
  });

  it("is spacefill's at every level of a coarse read", () => {
    const coarse = get(Count / 10, false, 10);
    const of = spacefill(Count / 10, 10);
    coarse.forEach((l, i) => expect(l[3] * 0.15).toBeCloseTo(of[i][3], 6));
    expect(ranges(coarse)).toEqual(ranges(get(Count)));
  });

  it('is the chain of a value asked for it alone', () => {
    const value = getLodPixelLevelsValue(Count, 3, 0.15, LodNominalRadius, 1, 3, { balls: 1.5, bare: true });
    expect([value.balls, value.bare, value.sizeFactor]).toEqual([1.5, true, 0.15]);
    expect(getLodPixelLevelsValue(Count, 0, 0.15, LodNominalRadius, 1, 3, { balls: 1.5 }).length).toBe(0);
    expect(getLodPixelLevelsValue(Count, 3, 0.15).balls).toBeUndefined();
  });
});

describe('sphere strides by a layout dimension', () => {
  it('compact (d 3) at size factor 1: the chain of strides as without a dimension, its scales', () => {
    for (const base of [1, 10, 100]) {
      const count = Count / base;
      const chainValue = getLodLevelsValue(chain, 1, count, 3, LodNominalRadius, base);
      const compact = getLodPixelLevelsValue(count, 3, 1, LodNominalRadius, base, 3, Own);
      expect(compact.map((l) => [l[0], l[1], l[2], l[4]])).toEqual(chainValue.map((l) => [l[0], l[1], l[2], l[4]]));
      for (let j = 0; j < 4; ++j) expect(compact[j][3]).toBeCloseTo(chainValue[j][3], 10);
    }
    expect(getDimensionStrides(chain, 1, 3)).toEqual([1, 10, 100, 1000]);
    // the default dimension is compact
    expect(getLodPixelLevelsValue(Count, 3, 1).dimension).toBe(3);
  });

  it('the design table for d 2.5, 2 and 1: strides, scales and densities', () => {
    const table: [d: number, strides: number[], scales: number[], density: number[]][] = [
      [2.5, [7, 49, 294], [2.18, 5.63, 19.6], [1.0, 1.53, 5.8]],
      [2, [5, 20, 100], [2.24, 5.3, 20.2], [1.0, 1.41, 4.1]],
      [1, [2, 6, 12], [2.0, 7.11, 24.2], [1.0, 1.19, 2.0]],
    ];
    for (const [d, strides, scales, density] of table) {
      const by = levelsBy(d);
      expect(by.strides).toEqual(strides);
      for (let j = 0; j < 3; ++j) {
        expect(Math.abs(by.scales[j] - scales[j]) / scales[j]).toBeLessThan(0.005);
        expect(Math.abs(by.scales[j] ** d / by.strides[j] - density[j])).toBeLessThan(0.05);
      }
    }
  });

  it('the density s^d / k is the overcover o^d: the formula alone', () => {
    for (const level of chain) {
      const o = Math.pow(level.stride, 1 / level.scaleBias - 1 / 3);
      for (const d of [1, 1.3, 2, 2.5, 2.9, 3]) {
        for (const k of [1, 2, 7, 49, 1000, 123_457]) {
          const s = getDimensionScale(level, k, d);
          expect(s ** d / k).toBeCloseTo(o ** d, 9);
        }
      }
    }
    // the chain's overcovers: 1, 1, 1.19, 2.02
    expect(chain.map((l) => getDimensionScale(l, 1, 3))).toEqual([
      1,
      1,
      expect.closeTo(1.186, 3),
      expect.closeTo(2.015, 3),
    ]);
  });

  it("a coarse read: a level's scale for the items it draws one of (its stride of the base), its overcover by them", () => {
    const o = chain.map((l) => Math.pow(l.stride, 1 / l.scaleBias - 1 / 3));
    // d 1, base 10: strides 1, 2, 6, 12 of the whole; level 3 (12) every coarse site, one sphere for 10, not 12
    const fiber = getLodPixelLevelsValue(1000, 3, 1, LodNominalRadius, 10, 1, Own);
    expect(fiber.map((l) => l[4])).toEqual([1, 1, 1, 1]);
    const t = Math.log(10 / 6) / Math.log(12 / 6);
    const o10 = Math.pow(o[2], 1 - t) * Math.pow(o[3], t);
    for (let j = 0; j < 4; ++j) expect(fiber[j][3]).toBeCloseTo(o10 * 10, 9);
    // d 2, base 3: level 1 (5) every 2nd coarse site, every 6th: scaled for 6, its overcover between 5's and 20's
    const sheet = getLodPixelLevelsValue(1000, 3, 1, LodNominalRadius, 3, 2, Own);
    expect(sheet[1][4]).toBe(2);
    const o6 = Math.pow(o[1], 1 - Math.log(6 / 5) / Math.log(4)) * Math.pow(o[2], Math.log(6 / 5) / Math.log(4));
    expect(sheet[1][3]).toBeCloseTo(o6 * Math.sqrt(6), 9);
    expect(sheet[1][3]).toBeGreaterThan(Math.sqrt(6));
  });

  it('a non-integer dimension: nested strides between its neighbours, the ranges by its own errors', () => {
    const d = 1.7;
    const strides = getDimensionStrides(chain, 1, d);
    for (let j = 1; j < 4; ++j) expect(strides[j] % strides[j - 1]).toBe(0);
    const at = (x: number) => getDimensionStrides(chain, 1, x);
    for (let j = 1; j < 4; ++j) {
      expect(strides[j]).toBeGreaterThanOrEqual(at(1)[j]);
      expect(strides[j]).toBeLessThanOrEqual(at(2)[j]);
    }
    // the ranges by its own errors: each level from where the finer level's spheres are the pixel size across
    const value = getLodPixelLevelsValue(Count, 3, 1, LodNominalRadius, 1, d, Own);
    for (let j = 1; j < 4; ++j) expect(value[j][0]).toBeCloseTo((2 * LodNominalRadius * value[j - 1][3]) / 3, 9);
    expect(value.dimension).toBe(d);
  });

  it('a dimension clamped to [1, 3], compact where not a number', () => {
    expect(clampDimension(0.4)).toBe(1);
    expect(clampDimension(3.6)).toBe(3);
    expect(clampDimension(Number.NaN)).toBe(3);
    expect(clampDimension(2.2)).toBe(2.2);
    // no levels: the dimension kept for levels on again
    expect(getLodPixelLevelsValue(10, 0, 1, LodNominalRadius, 1, 2).dimension).toBe(2);
    expect(getLodPixelLevelsValue(10, 0, 1)).toEqual([]);
  });

  it('a size factor: the spacing on screen kept, (sigma / sizeFactor)^d', () => {
    // at 2 a compact stride 100 is 13 (100 / 8, rounded), a sheet's 20 is 5
    expect(getDimensionStrides(chain, 2, 3)).toEqual([1, 1, 13, 130]);
    expect(getDimensionStrides(chain, 2, 2)).toEqual([1, 1, 5, 25]);
  });

  it('level 0 every item (stride 1, scale 1) at any size factor and dimension', () => {
    for (const sizeFactor of [0.5, 2]) {
      for (const d of [1, 2, 3]) {
        expect(getDimensionStrides(chain, sizeFactor, d)[0]).toBe(1);
        const [level0] = getLodPixelLevelsValue(Count, 3, sizeFactor, LodNominalRadius, 1, d);
        expect(level0[4]).toBe(1);
        expect(level0[3]).toBe(1);
        expect(level0[2]).toBe(Count * 6);
      }
    }
  });
});

describe('the chain of strides by size on screen', () => {
  const scales = (levels: ReturnType<typeof getLodPixelLevels>) =>
    levels.map((l) => Math.pow(l.stride, 1 / l.scaleBias));

  it('strides by 7 keeping the volume by default, the same value with the defaults given', () => {
    expect(getLodPixelLevels(3, { strideStep: 7, overcover: 0 })).toEqual(getLodPixelLevels(3));
    expect(getLodPixelLevels(3).map((l) => l.stride)).toEqual([1, 7, 49, 343]);
    for (const [i, s] of scales(getLodPixelLevels(3)).entries()) expect(s).toBeCloseTo(Math.cbrt(7 ** i), 6);
    const value = getLodPixelLevelsValue(Count, 3, 1, LodNominalRadius, 1, 3, { strideStep: 7, overcover: 0 });
    expect(value).toEqual(getLodPixelLevelsValue(Count, 3, 1));
    expect(value.strideStep).toBeUndefined();
  });

  it('grows its strides by the step, the scales past the volume by the overcover', () => {
    const step4 = getLodPixelLevels(3, { strideStep: 4 });
    expect(step4.map((l) => l.stride)).toEqual([1, 4, 16, 64]);
    // the volume kept at 0: the cube root of the stride
    for (const [i, s] of scales(getLodPixelLevels(3, { strideStep: 4, overcover: 0 })).entries()) {
      expect(s).toBeCloseTo(Math.cbrt(step4[i].stride), 6);
    }
    // the coarser levels' spheres smaller at 0 (the default) than at 1 (the chain's own)
    const own = scales(getLodPixelLevels(3, Own));
    const kept = scales(getLodPixelLevels(3, { strideStep: 10 }));
    expect(kept[3]).toBeCloseTo(10, 6);
    expect(own[3]).toBeGreaterThan(19);
    // the value keeps the chain: an update compares it
    const value = getLodPixelLevelsValue(Count, 3, 1, LodNominalRadius, 1, 3, { strideStep: 4, overcover: 0.5 });
    expect([value.strideStep, value.overcover]).toEqual([4, 0.5]);
    expect(value.map((l) => l[4])).toEqual([1, 4, 16, 64]);
  });
});

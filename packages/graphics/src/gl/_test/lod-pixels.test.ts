/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author Alexander Rose <alexander.rose@weirdbyte.de>
 */

import { describe, expect, it } from 'vitest';
import { ValueCell } from '@molstar/core/util/value-cell';
import { getLodPixelLevelsValue, LodNominalRadius } from '../../geo/geometry/lod-levels.js';
import { getLodBase, getLodLevelsBase, getSpacingHalvings, LodPixelPresets } from '../lod-pixels.js';
import { LodView } from '../renderable.js';
import { getMergeLodKey } from '../renderable/merge-lod-key.js';

describe("a copy's coarse level by halvings of its spacing", () => {
  it("is an atom the pixel size across where a copy stops being whole: 2 r₀ / D, the default the quality mode's", () => {
    expect(getLodBase(1)).toBeCloseTo(3.4, 6);
    expect(getLodLevelsBase(undefined)).toBe(getLodBase(LodPixelPresets.quality));
    expect(getLodLevelsBase({ pixelSize: 6 })).toBe(getLodBase(6));
  });

  it('starts level l where its spacing times 2^l is the tolerance in pixels, none under the base', () => {
    const y0 = getLodBase(3);
    // a spacing of 1 at 4 px: level l from y = 2^l / 4, not before y0 (1.13: the levels whose start is under it, 1
    // and 2, start there together)
    expect(getSpacingHalvings(1, y0 * 0.999, 4, y0, 8)).toBe(0);
    expect(getSpacingHalvings(1, y0, 4, y0, 8)).toBe(2);
    for (let l = 3; l <= 8; ++l) {
      const y = 2 ** l / 4;
      expect(getSpacingHalvings(1, y, 4, y0, 8)).toBe(l);
      expect(getSpacingHalvings(1, y * 0.999, 4, y0, 8)).toBe(l - 1);
    }
    expect(getSpacingHalvings(1, 1e6, 4, y0, 8)).toBe(8);
  });
});

describe('sphere levels at their own distance', () => {
  it("start each stride where the finer level's spheres are the pixel size across, never before a finer level", () => {
    for (const pixelSize of [1.5, 3, 6]) {
      for (const d of [1, 2, 2.5, 3]) {
        for (const sizeFactor of [1, 2]) {
          const value = getLodPixelLevelsValue(100_000, pixelSize, sizeFactor, LodNominalRadius, 1, d);
          for (let i = 1; i < value.length; ++i) {
            const start = value[i][0];
            // its error: the finer level's spheres (its scale, the size factor) the pixel size across
            const error = 2 * LodNominalRadius * sizeFactor * value[i - 1][3];
            expect(start).toBeGreaterThanOrEqual(value[i - 1][0]);
            if (start > value[i - 1][0]) expect(start).toBeCloseTo(error / pixelSize, 9);
            expect(value[i - 1][1]).toBe(start);
          }
          expect(value[0][0]).toBe(0);
          expect(value[value.length - 1][1]).toBe(Infinity);
        }
      }
    }
  });

  it('never draw a level past where its spheres are the pixel size across, for any stride step', () => {
    // a level's spheres at `y` (Å a pixel covers) are `2 r scale / y` pixels across: at least the pixel size up to the
    // next level's start (a boundary's start would keep a finer level on, its spheres down to 1.3 px for step 15)
    for (const strideStep of [3, 4, 10, 15, 20]) {
      const value = getLodPixelLevelsValue(100_000, 3, 1, LodNominalRadius, 1, 3, { strideStep });
      for (let y = 0.5; y < 40; y *= 1.05) {
        const j = value.findIndex(([min, max]) => min <= y && y < max);
        if (j === value.length - 1) continue;
        expect((2 * LodNominalRadius * value[j][3]) / y, `step ${strideStep}, y ${y}`).toBeGreaterThanOrEqual(3 - 1e-9);
      }
    }
  });

  it('start later for larger spheres, by their size', () => {
    const starts = (radius: number) => getLodPixelLevelsValue(100_000, 3, 1, radius, 1, 3).map((l) => l[0]);
    const nominal = starts(LodNominalRadius);
    for (const radius of [1, 2.5, 3]) {
      for (const [i, start] of starts(radius).entries())
        expect(start).toBeCloseTo((nominal[i] * radius) / LodNominalRadius, 9);
    }
  });
});

describe('sphere levels off the store at their own distance', () => {
  const view = { depthScale: 0.01, pixelSize: 0, version: 1, still: false, spread: false };

  it('give each level its range by the view (Å of view depth), the last open', () => {
    const value = getLodPixelLevelsValue(100_000, 3, 1, LodNominalRadius, 1, 3);
    const range: number[] = [];
    for (let j = 0; j < value.length; ++j) {
      LodView.getRange(value, j, view, range);
      expect(range[0]).toBeCloseTo(value[j][0] / view.depthScale, 6);
      if (j < value.length - 1) expect(range[1]).toBeCloseTo(value[j][1] / view.depthScale, 6);
    }
    expect(range[1]).toBe(1e9);
    expect(value.length).toBeLessThanOrEqual(4);
  });

  it("merge members of any ranges at one pixel size: each member's ranges its own (the segment data)", () => {
    const key = (d: number, sizeFactor = 1, count = 100_000, base = 1, pixelSize = 3) =>
      getMergeLodKey(ValueCell.create(getLodPixelLevelsValue(count, pixelSize, sizeFactor, LodNominalRadius, base, d)));
    for (const k of [key(2), key(1), key(3, 2), key(3, 1, 500), key(3, 1, 10_000, 10)]) expect(k).toBe(key(3));
    // another pixel size: another object
    expect(key(3, 1, 100_000, 1, 2)).not.toBe(key(3));
  });
});

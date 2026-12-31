/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author Alexander Rose <alexander.rose@weirdbyte.de>
 */

import { describe, expect, it } from 'vitest';
import {
  createQuadIndices,
  getItemListLevels,
  getItemListPattern,
  getMaxQuadItemCount,
  getTubeItems,
  getTubePatterns,
  TubeLevelSegments,
  TubeLevels,
  TubeLinear,
  TubeFarItems,
  TubeGridIds,
  TubeItemIds,
  TubeRadial,
  TubeRing,
  TubeSideEnds,
  getTubeListLevels,
  getTubeWidthScale,
} from '../quad-indices.js';

describe('tube items', () => {
  it('draws a level by the vertex ids of the finest grid, its segments dividing the grid', () => {
    const patterns = getTubePatterns();
    // the grids, and the far level's strip
    expect(patterns.length).toBe(TubeLevels + 1);
    // a ring either side of the span's are the caps'
    const vertices = (TubeLinear + 3) * TubeRing;
    for (let level = 0; level < TubeLevels; ++level) {
      const { pattern, verticesPerItem } = patterns[level];
      const [linear, radial] = TubeLevelSegments[level];
      expect(verticesPerItem).toBe(TubeItemIds);
      expect(pattern.length).toBe(linear * radial * 6 + 2 * radial * 3);
      const step = TubeLinear / linear;
      const around = TubeRadial / radial;
      const rings = new Set<number>();
      for (const id of pattern) {
        expect(id).toBeGreaterThanOrEqual(0);
        expect(id).toBeLessThan(vertices);
        // a vertex of the finest grid, every `step`-th along and around (four around: the corners' ids, after them)
        const ring = Math.floor(id / TubeRing);
        if (ring > 0 && ring < TubeLinear + 2) expect((ring - 1) % step).toBe(0);
        if (radial === 4) expect(id % TubeRing).toBeGreaterThanOrEqual(TubeRadial);
        else if (id % TubeRing < TubeRadial) expect((id % TubeRing) % around).toBe(0);
        // a rectangle's side ended by its own vertex at a grid without the corner twice
        else {
          expect([16, 8]).toContain(radial);
          expect(id % TubeRing).toBeGreaterThanOrEqual(TubeSideEnds);
        }
        rings.add(Math.floor(id / TubeRing));
      }
      // from the span's first ring to its last: the rings two spans share, at every level
      expect(rings.has(1)).toBe(true);
      expect(rings.has(TubeLinear + 1)).toBe(true);
      expect(rings.size).toBe(linear + 3);
    }
  });

  it("draws the far level by vertex ids after the grid's: a strip a point, and of more levels than the culls' four the two finest, the coarsest and one between", () => {
    const far = getTubePatterns()[TubeLevels];
    expect(far).toBe(TubeFarItems);
    expect(far.verticesPerItem).toBe(TubeItemIds);
    expect(far.pattern.length).toBe(6);
    expect(new Set(far.pattern)).toEqual(new Set([0, 1, 2, 3].map((i) => TubeGridIds + i)));
    expect(getTubeListLevels(0)).toEqual([0, 1, 3, 5]);
    expect(getTubeListLevels(1)).toEqual([1, 2, 3, 5]);
    expect(getTubeListLevels(2)).toEqual([2, 3, 4, 5]);
    expect(getTubeListLevels(4)).toEqual([4, 5]);
    expect(getTubeListLevels(5)).toEqual([5]);
  });

  it("scales a coarser grid's round profile to the finest's mean width, corners and strips as they are", () => {
    // a regular polygon of n around, its vertices on a circle: mean width its perimeter over π
    const mean = (n: number) => (n * Math.sin(Math.PI / n)) / Math.PI;
    expect(getTubeWidthScale(0, 0)).toBe(1);
    expect(getTubeWidthScale(1, 0)).toBeCloseTo(mean(32) / mean(16), 12);
    expect(getTubeWidthScale(2, 1)).toBeCloseTo(mean(16) / mean(8), 12);
    expect(getTubeWidthScale(2, 1)).toBeGreaterThan(1.019);
    // four around (the corners' rectangle), two (a strip across) and the far level's strips: none
    for (const p of [3, 4, TubeLevels]) expect(getTubeWidthScale(p, 0)).toBe(1);
  });

  it('is one pattern a grid and level, and refuses a grid a level does not divide', () => {
    expect(getTubeItems(8, 16, 4, 8)).toBe(getTubeItems(8, 16, 4, 8));
    expect(() => getTubeItems(8, 16, 3, 8)).toThrow();
  });

  it("draws a list by its level's pattern, by a coarser one where no buffer holds the largest member's indices", () => {
    const patterns = getTubePatterns();
    const quads = (bytes: number) => getMaxQuadItemCount(bytes);
    const limits = (bytes: number) => ({
      maxQuadItemCount: quads(bytes),
      maxLineItemCount: quads(bytes),
    });
    const large = limits(2 ** 31);
    // without levels by the distance: the finest drawn; with: a list's own, from the finest on
    expect(getItemListPattern(large, patterns, 1, false, 3, 0)).toBe(1);
    const lists = getItemListLevels(patterns.length, 1);
    for (let j = 0; j < lists.length; ++j) expect(getItemListPattern(large, patterns, 1, true, j, 0)).toBe(lists[j]);
    expect(getItemListPattern(large, patterns, 1, true, 9, 0)).toBe(lists[lists.length - 1]);
    // a member of 21,000 points: the finest grid's indices 13 KB a point, 274 MB; a buffer of 256 MB does not hold
    // them, the next grid's (a quarter) it does
    const bytes = (level: number, points: number) => patterns[level].pattern.length * 4 * points;
    expect(bytes(0, 21_000)).toBeGreaterThan(2 ** 28);
    expect(getItemListPattern(limits(2 ** 28), patterns, 0, false, 0, 21_000)).toBe(1);
    expect(getItemListPattern(limits(2 ** 28), patterns, 0, true, 0, 21_000)).toBe(1);
    expect(getItemListPattern(limits(2 ** 28), patterns, 0, true, 1, 21_000)).toBe(1);
    expect(getItemListPattern(limits(2 ** 28), patterns, 0, false, 0, 20_000)).toBe(0);
    // a pattern's shared indices: of the items asked for, up to a multiple of 256 (nothing made ahead by doubling)
    const made: number[] = [];
    const indices = createQuadIndices(
      (a) => (made.push(a.length), a),
      () => {},
      2 ** 28,
      patterns[2],
    );
    const per = patterns[2].pattern.length;
    expect(indices.get(10)!.itemCount).toBe(256);
    expect(indices.get(200)!.itemCount).toBe(256);
    expect(indices.get(2348)!.itemCount).toBe(2560);
    expect(made).toEqual([256 * per, 2560 * per]);
    expect(indices.get(2 ** 28 / (per * 4) + 1)).toBeUndefined();
  });
});

/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author Alexander Rose <alexander.rose@weirdbyte.de>
 */

import { describe, expect, it } from 'vitest';
import { createRangeAllocator } from '../range-allocator.js';

describe('range allocator', () => {
  it('tells whether a range fits: one free range of the size, or the last one grown by a larger capacity', () => {
    const ranges = createRangeAllocator(100, 1);
    const bases = Array.from({ length: 10 }, () => ranges.allocate(10));
    // free: [0, 10), [20, 30) and [90, 100), 30 units in all
    for (const i of [0, 2, 9]) ranges.free(bases[i], 10);
    expect(ranges.fits(10)).toBe(true);
    expect(ranges.fits(11)).toBe(false);
    // the last free range ends at the capacity: grown into
    expect(ranges.fits(25, 115)).toBe(true);
    expect(ranges.fits(26, 115)).toBe(false);
    // the units past the capacity alone where nothing free ends there
    expect(ranges.allocate(10)).toBe(0);
    expect(ranges.allocate(10)).toBe(20);
    expect(ranges.allocate(10)).toBe(90);
    expect(ranges.fits(1)).toBe(false);
    expect(ranges.fits(15, 115)).toBe(true);
    expect(ranges.fits(16, 115)).toBe(false);
    // as `allocate` aligns
    const aligned = createRangeAllocator(16, 8);
    aligned.allocate(8);
    expect(aligned.fits(5)).toBe(true);
    expect(aligned.fits(9)).toBe(false);
  });

  it('merges what is freed with the free ranges beside it, in any order', () => {
    const size = 997;
    const ranges = createRangeAllocator(size, 1);
    // the units in use, by their range's number
    const units = new Int32Array(size).fill(-1);
    const held = new Map<number, [offset: number, count: number]>();
    let state = 5;
    const random = (n: number) => {
      state = (Math.imul(state, 1664525) + 1013904223) >>> 0;
      return Math.floor((state / 2 ** 32) * n);
    };
    for (let step = 0; step < 4000; ++step) {
      const keys = [...held.keys()];
      // fuller and emptier in turns
      if (random(10) < (step % 1000 < 500 ? 7 : 3)) {
        const count = 1 + random(12);
        const offset = ranges.allocate(count);
        const run = `0`.repeat(count);
        const at = Array.from(units, (u) => (u < 0 ? '0' : '1'))
          .join('')
          .indexOf(run);
        // the first run of free units it fits in
        expect(offset).toBe(at);
        if (offset < 0) continue;
        units.fill(step, offset, offset + count);
        held.set(step, [offset, count]);
      } else if (keys.length > 0) {
        const key = keys[random(keys.length)];
        const [offset, count] = held.get(key)!;
        held.delete(key);
        units.fill(-1, offset, offset + count);
        ranges.free(offset, count);
      }
      expect(ranges.used).toBe(units.reduce((n, u) => n + (u < 0 ? 0 : 1), 0));
    }
    for (const [offset, count] of held.values()) ranges.free(offset, count);
    expect([ranges.used, ranges.end, ranges.allocate(size)]).toEqual([0, 0, 0]);
  });

  it('shrinks to where its last range in use ends, not under it', () => {
    const ranges = createRangeAllocator(100, 1);
    const bases = Array.from({ length: 10 }, () => ranges.allocate(10));
    expect(ranges.end).toBe(100);
    // nothing free at the end: as it is
    ranges.free(bases[3], 10);
    ranges.shrink(50);
    expect(ranges.capacity).toBe(100);
    for (const i of [6, 7, 8, 9]) ranges.free(bases[i], 10);
    expect(ranges.end).toBe(60);
    // part of the free end kept
    ranges.shrink(80);
    expect(ranges.capacity).toBe(80);
    expect(ranges.end).toBe(60);
    expect(ranges.fits(20)).toBe(true);
    expect(ranges.fits(21)).toBe(false);
    // not under the end; none larger
    ranges.shrink(10);
    expect(ranges.capacity).toBe(60);
    expect(ranges.end).toBe(60);
    ranges.shrink(90);
    expect(ranges.capacity).toBe(60);
    expect(ranges.used).toBe(50);
    // the range freed before it still free, the capacity grown again
    expect(ranges.allocate(10)).toBe(30);
    expect(ranges.allocate(1)).toBe(-1);
    ranges.grow(70);
    expect(ranges.allocate(10)).toBe(60);
  });
});

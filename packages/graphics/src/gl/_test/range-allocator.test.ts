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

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
});

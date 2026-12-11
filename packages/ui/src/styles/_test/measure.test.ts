/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

import { describe, expect, it } from 'vitest';
import { MeasureCacheMax, measuredCount, measureText } from '../measure.js';

// Text measured without a layout (styles §10, A middle cut): headless here (no canvas), a per-size average advance.

describe('measureText', () => {
  it('headless: its characters times the size’s average advance, a wide one two', () => {
    expect(measureText('abcd', 'sm')).toBeCloseTo(4 * 12 * 0.55);
    expect(measureText('abcd', 'md')).toBeCloseTo(4 * 14 * 0.55);
    expect(measureText('表示', 'sm')).toBeCloseTo(4 * 12 * 0.55);
    expect(measureText('', 'sm')).toBe(0);
  });

  it('keeps at most 2,000 widths, the oldest dropped first; a kept one is read again', () => {
    for (let i = 0; i < MeasureCacheMax + 500; i++) measureText(`item ${i}`, 'xs');
    expect(MeasureCacheMax).toBe(2000);
    expect(measuredCount()).toBe(MeasureCacheMax);
    expect(measureText(`item ${MeasureCacheMax + 499}`, 'xs')).toBeCloseTo(
      `item ${MeasureCacheMax + 499}`.length * 11 * 0.55,
    );
    expect(measuredCount()).toBe(MeasureCacheMax);
  });
});

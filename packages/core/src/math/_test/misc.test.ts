/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

import { describe, expect, it } from 'vitest';
import { niceValue } from '../misc.js';

describe('niceValue', () => {
  it('the largest of 1, 2, 5 × 10ⁿ that fits', () => {
    const cases = [
      [1, 1],
      [1.99, 1],
      [2, 2],
      [4.99, 2],
      [5, 5],
      [9.99, 5],
      [10, 10],
      [73, 50],
      [240, 200],
      [0.3, 0.2],
    ];
    for (const [max, value] of cases) expect(niceValue(max), `${max}`).toBeCloseTo(value, 12);
  });

  it('a power of ten is itself, small and large', () => {
    for (let n = -9; n <= 12; n++) expect(niceValue(10 ** n) / 10 ** n).toBeCloseTo(1, 12);
  });
});

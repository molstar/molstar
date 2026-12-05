/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

import { describe, expect, it } from 'vitest';
import { swatchColumns } from '../swatches.js';

// Selection's Color: eight colors and Custom, tiles 24 to 32 wide, 8 apart (styles §6, picked tiles)
describe('swatchColumns: one line while the tiles fit, else even lines', () => {
  it('one line at their least width: nine in 280 px', () => {
    expect(swatchColumns(9, 280, 24, 8)).toBe(9);
  });

  it('past it, even lines on one set of columns: nine at seven a line are five and four, never seven and two', () => {
    expect(swatchColumns(9, 220, 24, 8)).toBe(5);
    // three a line: three lines of three
    expect(swatchColumns(9, 100, 24, 8)).toBe(3);
  });

  it('not laid out (no width): one line', () => {
    expect(swatchColumns(9, 0, 24, 8)).toBe(9);
    expect(swatchColumns(0, 0, 24, 8)).toBe(1);
  });
});

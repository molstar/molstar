/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author Alexander Rose <alexander.rose@weirdbyte.de>
 * @author Mikhail Nezhinsky <103121580+Nezhinskiy@users.noreply.github.com>
 */

import { describe, expect, it } from 'vitest';
import type { ElementSymbol } from '../../../../types.js';
import { AtomicNumbers, AtomNumber, DefaultVdwRadius, VdwRadius, VdwRadiusOfNumber } from '../measures.js';

describe('VdwRadiusOfNumber', () => {
  it('is VdwRadius of the symbol for every element and for unknown ones', () => {
    const symbols = [...Object.keys(AtomicNumbers), 'X', '', 'Q', 'UNK'] as ElementSymbol[];
    for (const s of symbols) {
      expect(VdwRadiusOfNumber(AtomNumber(s))).toBe(VdwRadius(s));
    }
    expect(VdwRadiusOfNumber(0)).toBe(DefaultVdwRadius);
  });

  it('gives elements without a radius (110 to 118) the default one', () => {
    expect(VdwRadius('OG' as ElementSymbol)).toBe(DefaultVdwRadius);
    expect(VdwRadiusOfNumber(118)).toBe(DefaultVdwRadius);
  });
});

describe('ElementVdwRadii', () => {
  it('has the published radii of period 5 from indium to xenon', () => {
    // Mantina et al. 2009, table 12, https://doi.org/10.1021/jp8111556
    const published = { IN: 1.93, SN: 2.17, SB: 2.06, TE: 2.06, I: 1.98, XE: 2.16 };
    for (const [symbol, radius] of Object.entries(published)) {
      expect(VdwRadius(symbol as ElementSymbol), symbol).toBe(radius);
    }
  });
});

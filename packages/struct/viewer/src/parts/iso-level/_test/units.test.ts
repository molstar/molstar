/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

import { describe, expect, it } from 'vitest';
import { fromSigma, levelText, LevelUnits, SigmaUnit, sigmaOf } from '../units.js';

const stats = { min: -2, max: 8, mean: 1, sigma: 2 };

describe('a level in a unit', () => {
  it('writes σ from the mean (two decimals) and absolute values (three digits), with a typographic minus', () => {
    expect(sigmaOf(4, stats)).toBe(1.5);
    expect(fromSigma(1.5, stats)).toBe(4);
    expect(levelText('sigma', 4, stats)).toBe('1.50 σ');
    expect(levelText('sigma', -2, stats)).toBe('−1.50 σ');
    expect(levelText('absolute', 4, stats)).toBe('4');
    expect(SigmaUnit.number(-2, stats)).toBe(-1.5);
    expect(LevelUnits.map((u) => u.id)).toEqual(['sigma', 'absolute']);
  });
});

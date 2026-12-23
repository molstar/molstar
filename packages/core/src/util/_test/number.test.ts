/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

import { describe, expect, it } from 'vitest';
import { round as barrelRound } from '../index.js';
import { formatGenomic } from '../genomic.js';
import { float32Text, formatCount, round } from '../number.js';
import { digits, patterns, powers, shortest } from './float-oracle.js';
import { formatValue } from '../string-format.js';

it('round: to a number of decimals, one function by either path', () => {
  expect(round(1.2345, 2)).toBe(1.23);
  expect(round(1250, -2)).toBe(1300);
  expect(barrelRound).toBe(round);
});

describe('formatGenomic', () => {
  it('bases below a step of 1,000, grouped by thousands', () => {
    expect(formatGenomic(7_668_402, 1)).toBe('7,668,402');
    expect(formatGenomic(7_668_500, 500)).toBe('7,668,500');
    expect(formatGenomic(400, 100)).toBe('400');
    expect(formatGenomic(0, 10)).toBe('0');
  });

  it('kilobases below a step of 10,000', () => {
    expect(formatGenomic(7_668_000, 1000)).toBe('7,668 kb');
    expect(formatGenomic(5000, 5000)).toBe('5 kb');
  });

  it('megabases from a step of 10,000, with the decimals the step needs', () => {
    expect(formatGenomic(7_670_000, 10_000)).toBe('7.67 Mb');
    expect(formatGenomic(7_700_000, 20_000)).toBe('7.70 Mb');
    expect(formatGenomic(7_600_000, 100_000)).toBe('7.6 Mb');
    expect(formatGenomic(7_500_000, 500_000)).toBe('7.5 Mb');
    expect(formatGenomic(8_000_000, 1_000_000)).toBe('8 Mb');
    expect(formatGenomic(80_000_000, 10_000_000)).toBe('80 Mb');
    expect(formatGenomic(2_000_000_000, 1_000_000_000)).toBe('2,000 Mb');
  });

  it('a negative number keeps its sign', () => {
    expect(formatGenomic(-1500, 1)).toBe('-1,500');
    expect(formatGenomic(-2_000_000, 1_000_000)).toBe('-2 Mb');
    // a value that rounds to zero is unsigned
    expect(formatGenomic(-0.3, 1)).toBe('0');
    expect(formatGenomic(-400, 1000)).toBe('0 kb');
    expect(formatGenomic(-1000, 10_000)).toBe('0.00 Mb');
  });
});

describe('formatGenomic output is byte-equal', () => {
  const group = (s: string) => s.replace(/^(-?)(\d+)/, (_, sign, d) => sign + d.replace(/\B(?=(\d{3})+(?!\d))/g, ','));

  it('formatValue `,.Nf` (N 0 to 6) is byte-equal to toFixed and grouping, for random numbers', () => {
    let seed = 12345;
    const rnd = () => (seed = (seed * 1664525 + 1013904223) % 4294967296) / 4294967296;
    for (let i = 0; i < 3000; i++) {
      const v = (rnd() - 0.4) * 10 ** Math.floor(rnd() * 12);
      for (let d = 0; d <= 6; d++) {
        expect(formatValue(String(v), `,.${d}f`)).toBe(group(v.toFixed(d)));
      }
    }
  });

  it('formatGenomic equals the unit and decimals it documents, for random numbers and steps', () => {
    let seed = 777;
    const rnd = () => (seed = (seed * 1664525 + 1013904223) % 4294967296) / 4294967296;
    for (let i = 0; i < 3000; i++) {
      const n = Math.round((rnd() - 0.3) * 10 ** Math.floor(rnd() * 11));
      const step = 10 ** Math.floor(rnd() * 10) * [1, 2, 5][Math.floor(rnd() * 3)];
      const unit = step < 1e3 ? 1 : step < 1e4 ? 1e3 : 1e6;
      const decimals = unit === 1e6 ? Math.max(0, 6 - Math.floor(Math.log10(step) + 1e-9)) : 0;
      const v = n / unit;
      const shown = Number(v.toFixed(decimals)) === 0 ? 0 : v;
      const expected = group(shown.toFixed(decimals)) + (unit === 1 ? '' : unit === 1e3 ? ' kb' : ' Mb');
      expect(formatGenomic(n, step)).toBe(expected);
    }
  });
});

describe('float32Text', () => {
  /** Each finite float32 reads back to its bits and is as short as the oracle's exact arithmetic allows. */
  const check = (values: Float32Array) => {
    for (const v of values) {
      if (!Number.isFinite(v) || v === 0) continue;
      const text = float32Text(v);
      expect(Math.fround(Number(text)), `${text} for ${v}`).toBe(v);
      expect(digits(text), `${text} for ${v}`).toBe(shortest(v, 'float32'));
    }
  };

  it('the shortest text that reads back: a seeded sweep and every power of two', () => {
    check(new Float32Array(patterns(23, 4096, 1).buffer));
    check(powers('float32'));
  });

  it('at a power of two, the neighbour above the nearest decimal when only it reads back', () => {
    expect(float32Text(2 ** -96)).toBe('1.2621775e-29');
    expect(float32Text(2 ** 87)).toBe('1.5474251e+26');
    expect(float32Text(2 ** 90)).toBe('1.2379401e+27');
  });

  it('a float32 widened to a float64 prints as the float32 was written; integers to 2^24 as themselves', () => {
    expect(float32Text(Math.fround(0.6))).toBe('0.6');
    expect(float32Text(Math.fround(-3.14159))).toBe('-3.14159');
    expect(float32Text(16_777_216)).toBe('16777216');
    expect(float32Text(-42)).toBe('-42');
  });

  it('NaN, the infinities and the zeros', () => {
    expect(float32Text(Number.NaN)).toBe('NaN');
    expect(float32Text(Number.POSITIVE_INFINITY)).toBe('Infinity');
    expect(float32Text(Number.NEGATIVE_INFINITY)).toBe('-Infinity');
    expect(float32Text(0)).toBe('0');
    expect(float32Text(-0)).toBe('-0');
  });
});

describe('formatCount', () => {
  it('exact with the locale separators, en-US by default', () => {
    expect(formatCount(24512)).toBe('24,512');
    expect(formatCount(24512, { locale: 'en-US' })).toBe('24,512');
    expect(formatCount(0)).toBe('0');
    expect(formatCount(999)).toBe('999');
    expect(formatCount(24512, { style: 'exact', locale: 'de-DE' })).toBe('24.512');
    expect(formatCount(24512, { locale: 'cs-CZ' })).toBe('24 512');
  });

  it('short by compact notation', () => {
    expect(formatCount(24512, { style: 'short' })).toBe('24.5K');
    expect(formatCount(1000, { style: 'short' })).toBe('1K');
    expect(formatCount(12, { style: 'short' })).toBe('12');
    expect(formatCount(3_400_000, { style: 'short' })).toBe('3.4M');
    expect(formatCount(24512, { style: 'short', locale: 'cs-CZ' })).toBe('24,5 tis.');
    expect(formatCount(24512, { style: 'short', locale: 'de-DE' })).toBe('24.512');
  });

  it('of: both parts in the style and the locale', () => {
    expect(formatCount(1000, { of: 24512 })).toBe('1,000 of 24,512');
    expect(formatCount(1000, { of: 24512, style: 'short' })).toBe('1K of 24.5K');
    expect(formatCount(1000, { of: 24512, locale: 'de-DE' })).toBe('1.000 of 24.512');
  });

  it('estimate prefixes ≈', () => {
    expect(formatCount(24512, { estimate: true })).toBe('≈24,512');
    expect(formatCount(1000, { of: 24512, estimate: true, style: 'short' })).toBe('≈1K of 24.5K');
  });

  it('negative and non-finite counts as Intl writes them', () => {
    expect(formatCount(-1234)).toBe('-1,234');
    expect(formatCount(Number.NaN)).toBe('NaN');
    expect(formatCount(Number.POSITIVE_INFINITY)).toBe('∞');
    expect(formatCount(Number.NEGATIVE_INFINITY, { style: 'short' })).toBe('-∞');
  });

  it('formats alike on repeated calls (cached formatters)', () => {
    const a = formatCount(5000, { locale: 'de-DE', style: 'short' });
    expect(formatCount(5000, { locale: 'de-DE', style: 'short' })).toBe(a);
  });
});

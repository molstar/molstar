/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

// Floats in the stored S-expression (_spec/README.md "Codecs"): each float32 and float64 of a column printed by the
// shortest text that reads back to the same bits; NaN canonical, as `nan`. The people's printing keeps a float32's
// float64 text.

import { describe, expect, it } from 'vitest';
import { PCG } from '../../../../data/util/hash-functions.js';
import type { Node } from '../../../tree/index.js';
import { SexprCodec, sexprCodec } from '../index.js';

const stored = sexprCodec({ stored: true });

/** Seeded bit patterns and the edges: ±0, the smallest and largest subnormals and normals, ±inf, NaN payloads. */
function patterns(seed: number, n: number, words: 1 | 2): Uint32Array {
  const rng = new PCG(seed);
  const edges =
    words === 1
      ? [
          0, 0x80000000, 1, 0x807fffff, 0x007fffff, 0x00800000, 0x7f7fffff, 0x7f800000, 0xff800000, 0x7fc00001,
          0xffc00000,
        ]
      : [
          [0, 0],
          [0, 0x80000000],
          [1, 0],
          [0xffffffff, 0x000fffff],
          [0, 0x00100000],
          [0xffffffff, 0x7fefffff],
          [0, 0x7ff00000],
          [0, 0xfff00000],
          [1, 0x7ff80000],
          [0, 0xfff80000],
        ].flat();
  const out = new Uint32Array(edges.length + n * words);
  out.set(edges);
  for (let i = edges.length; i < out.length; i++) out[i] = rng.int() >>> 0;
  return out;
}

/** The values a column holds, printed in the stored text: the words of its `:values` list. */
function printed(column: Float32Array | Float64Array): string[] {
  const node: Node = { kind: 'x', params: { c: column } };
  const text = stored.encode(node);
  return text.slice(text.indexOf('[') + 1, text.lastIndexOf(']')).split(/\s+/);
}

/** The significant digits of a decimal word: `0.00120` → 2, `1.5e-45` → 2. */
function digits(word: string): number {
  const m = word.replace(/^-/, '').split('e')[0].replace('.', '').replace(/^0+/, '').replace(/0+$/, '');
  return Math.max(1, m.length);
}

type Format = 'float32' | 'float64';

/** A positive finite float's bits, its neighbours' and its value exactly: `m * 2^e`, scaled by `2^scale` to an integer. */
function exact(v: number, format: Format) {
  const f32 = format === 'float32';
  const scale = f32 ? 150n : 1075n;
  const bits = f32
    ? BigInt(new Uint32Array(Float32Array.of(Math.abs(v)).buffer)[0])
    : new BigUint64Array(Float64Array.of(Math.abs(v)).buffer)[0];
  const mantissa = f32 ? 23n : 52n;
  const bias = f32 ? 150n : 1075n;
  const scaled = (b: bigint) => {
    const field = b >> mantissa;
    const frac = b & ((1n << mantissa) - 1n);
    const [m, e] = field === 0n ? [frac, 1n - bias] : [frac | (1n << mantissa), field - bias];
    return [m, m << (e + scale)] as const;
  };
  const [m, at] = scaled(bits);
  const below = bits === 0n ? 0n : scaled(bits - 1n)[1];
  const above = scaled(bits + 1n)[1];
  // the interval that reads back to `v`: to its neighbours' midpoints, those included when `m` is even (ties to even)
  return { lo: (below + at) / 2n, hi: (at + above) / 2n, closed: m % 2n === 0n, den: 1n << scale };
}

const ceilDiv = (a: bigint, b: bigint) => (a + b - 1n) / b;

/**
 * The oracle: the fewest significant digits of a decimal that reads back to `v`, by exact rational arithmetic over its
 * rounding interval (no float formatting): some `M * 10^k` with `M < 10^q` inside it.
 */
function shortest(v: number, format: Format): number {
  const { lo, hi, closed, den } = exact(v, format);
  for (let q = 1; q <= 17; q++) {
    const top = Math.floor(Math.log10(Math.abs(v))) - q + 1;
    for (let k = top - 1; k <= top + 1; k++) {
      const [l, h, d] =
        k >= 0 ? [lo, hi, den * 10n ** BigInt(k)] : [lo * 10n ** BigInt(-k), hi * 10n ** BigInt(-k), den];
      const first = closed ? ceilDiv(l, d) : l / d + 1n;
      const last = closed ? h / d : ceilDiv(h, d) - 1n;
      const end = last < 10n ** BigInt(q) - 1n ? last : 10n ** BigInt(q) - 1n;
      if (first >= 1n && first <= end) return q;
    }
  }
  throw new Error(`no decimal reads back to ${v}`);
}

function roundTrip(column: Float32Array | Float64Array, format: Format) {
  const words = printed(column);
  expect(words.length).toBe(column.length);
  const back = stored.decode(stored.encode({ kind: 'x', params: { c: column } })).node!.params!.c as typeof column;
  expect(back.constructor).toBe(column.constructor);
  for (let i = 0; i < column.length; i++) {
    const v = column[i];
    const word = words[i];
    if (Number.isNaN(v)) {
      expect(word, `${i}`).toBe('nan');
      expect(Number.isNaN(back[i])).toBe(true);
      continue;
    }
    // the same bits, -0 included
    expect(Object.is(back[i], v), `${word} for ${v}`).toBe(true);
    if (!Number.isFinite(v) || v === 0) continue;
    // the shortest, by the oracle
    expect(digits(word), `${word} for ${v}`).toBe(shortest(v, format));
  }
}

/** Every power of two of a format, or every `step`th: where the rounding interval is twice as wide above as below. */
const powers = (format: Format, step = 1) =>
  format === 'float32'
    ? Float32Array.from({ length: Math.ceil(277 / step) }, (_, i) => 2 ** (i * step - 149))
    : Float64Array.from({ length: Math.ceil(2098 / step) }, (_, i) => 2 ** (i * step - 1074));

describe('repr/codecs/sexpr: floats', () => {
  it('a float32 prints by its shortest text, read back to the same bits (a seeded sweep)', () => {
    roundTrip(new Float32Array(patterns(7, 2048, 1).buffer), 'float32');
    roundTrip(powers('float32'), 'float32');
    expect(printed(Float32Array.of(2 ** -96, 2 ** 87, 2 ** 90))).toEqual([
      '1.2621775e-29',
      '1.5474251e+26',
      '1.2379401e+27',
    ]);
    expect(SexprCodec.encode({ kind: 'x', params: { c: new Float32Array([0.1]) } })).toBe(
      '(x :c (:$column float32 :values [0.10000000149011612]))',
    );
    expect(printed(new Float32Array([0.1, 1 / 3, 16777216, -1.5e-30]))).toEqual([
      '0.1',
      '0.33333334',
      '16777216',
      '-1.5e-30',
    ]);
  });

  it('a float64 prints by its shortest text, read back to the same bits (a seeded sweep)', () => {
    roundTrip(new Float64Array(patterns(11, 512, 2).buffer), 'float64');
    roundTrip(powers('float64', 16), 'float64');
    expect(printed(new Float64Array([0.1, 5e-324, -0, Number.NaN]))).toEqual(['0.1', '5e-324', '-0', 'nan']);
  });

  it('the sweeps whole: more bit patterns, every float64 power of two', { tags: ['medium'] }, () => {
    roundTrip(new Float32Array(patterns(13, 32768, 1).buffer), 'float32');
    roundTrip(new Float64Array(patterns(17, 8192, 2).buffer), 'float64');
    roundTrip(powers('float64'), 'float64');
  });
});

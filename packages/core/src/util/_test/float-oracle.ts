/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

// The floats' oracle the tests share: seeded bit patterns, the powers of two, and the fewest significant digits that
// read back, by exact arithmetic (no float formatting).

import { PCG } from '../../data/util/hash-functions.js';

/** Seeded bit patterns and the edges: ±0, the smallest and largest subnormals and normals, ±inf, NaN payloads. */
export function patterns(seed: number, n: number, words: 1 | 2): Uint32Array {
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

/** The significant digits of a decimal word: `0.00120` → 2, `1.5e-45` → 2. */
export function digits(word: string): number {
  const m = word.replace(/^-/, '').split('e')[0].replace('.', '').replace(/^0+/, '').replace(/0+$/, '');
  return Math.max(1, m.length);
}

export type Format = 'float32' | 'float64';

/** A positive finite float's rounding interval, exactly: its value `m * 2^e` scaled by `2^scale` to an integer. */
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
export function shortest(v: number, format: Format): number {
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

/** Every power of two of a format, or every `step`th: where the rounding interval is twice as wide above as below. */
export const powers = (format: Format, step = 1) =>
  format === 'float32'
    ? Float32Array.from({ length: Math.ceil(277 / step) }, (_, i) => 2 ** (i * step - 149))
    : Float64Array.from({ length: Math.ceil(2098 / step) }, (_, i) => 2 ** (i * step - 1074));

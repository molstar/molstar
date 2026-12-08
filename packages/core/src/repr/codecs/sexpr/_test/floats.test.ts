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

function roundTrip(column: Float32Array | Float64Array, fround: (x: number) => number) {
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
    // the shortest: one digit fewer reads back to another float
    const d = digits(word);
    if (d > 1) expect(fround(Number(v.toPrecision(d - 1))), `${word} is not the shortest`).not.toBe(v);
  }
}

describe('repr/codecs/sexpr: floats', () => {
  it('a float32 prints by its shortest text, read back to the same bits (a seeded sweep)', () => {
    const column = new Float32Array(patterns(7, 4096, 1).buffer);
    roundTrip(column, Math.fround);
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
    const column = new Float64Array(patterns(11, 4096, 2).buffer);
    roundTrip(column, (x) => x);
    expect(printed(new Float64Array([0.1, 5e-324, -0, Number.NaN]))).toEqual(['0.1', '5e-324', '-0', 'nan']);
  });
});

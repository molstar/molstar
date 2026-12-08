/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

// Floats in the S-expression (_spec/README.md "Codecs"): each float32 and float64 of a column printed by the
// shortest text that reads back to the same bits; NaN canonical, as `nan`. The people's printing prints them alike.

import { describe, expect, it } from 'vitest';
import type { Node } from '../../../tree/index.js';
import { digits, type Format, patterns, powers, shortest } from '../../../../util/_test/float-oracle.js';
import { SexprCodec, sexprCodec } from '../index.js';

const stored = sexprCodec({ stored: true });

/** The values a column holds, printed in the stored text: the words of its `:values` list. */
function printed(column: Float32Array | Float64Array): string[] {
  const node: Node = { kind: 'x', params: { c: column } };
  const text = stored.encode(node);
  return text.slice(text.indexOf('[') + 1, text.lastIndexOf(']')).split(/\s+/);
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
      '(x :c (:$column float32 :values [0.1]))',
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

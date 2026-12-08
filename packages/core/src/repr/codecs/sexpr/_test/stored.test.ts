/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

// The stored S-expression (_spec/README.md "Codecs"): every column whole, read back as it was printed.

import { describe, expect, it } from 'vitest';
import { ConformanceLanguage, checkCodec } from '../../../codec/index.js';
import { normalize } from '../../../schema/index.js';
import { type AtomsDialect, categoryColumn, hashNode, type Node } from '../../../tree/index.js';
import { parseSexpr, SexprCodec, sexprCodec } from '../index.js';

/** A tree whose columns are far past the people's head, declared and not. */
function long(): Node {
  const n = 1000;
  const f32 = new Float32Array(n);
  const f64 = new Float64Array(n);
  const i32 = new Int32Array(n);
  for (let i = 0; i < n; i++) {
    f32[i] = Math.fround(Math.sin(i) * 1e3);
    f64[i] = Math.cos(i) / 7;
    i32[i] = (i * 7919) | 0;
  }
  return {
    kind: 'doc',
    children: [
      {
        kind: 'item',
        id: 'long',
        params: { f32, f64, cat: categoryColumn(Array.from({ length: n }, (_, i) => (i % 5 ? `c${i % 3}` : null))) },
        custom: { i32 },
      },
    ],
  };
}

describe('repr/codecs/sexpr: the stored printing', () => {
  it('elides nothing: the conformance suite whole, in both dialects and with a language', () => {
    for (const atoms of ['strings', 'typed'] as AtomsDialect[]) {
      const stored = sexprCodec({ stored: true, atoms });
      expect(stored.elides).toBe(false);
      expect(checkCodec(stored, { remarks: false })).toEqual([]);
      expect(
        checkCodec(sexprCodec({ stored: true, atoms, language: ConformanceLanguage }), { remarks: false }),
      ).toEqual([]);
    }
  });

  it('prints every column whole, past any head, and reads it back', () => {
    const node = normalize(ConformanceLanguage, long());
    for (const options of [{}, { language: ConformanceLanguage }, { head: 2 }]) {
      const stored = sexprCodec({ ...options, stored: true });
      const text = stored.encode(node);
      expect(text).not.toContain('{');
      const back = stored.decode(text);
      expect(back.issues).toEqual([]);
      // a declared column prints as a plain list, typed by normalization
      expect(hashNode(normalize(ConformanceLanguage, back.node!))).toBe(hashNode(node));
    }
  });

  it("leaves the people's printing as it was", () => {
    expect(SexprCodec.elides).toBe(true);
    const text = SexprCodec.encode(long());
    expect(text).toContain('{float32 × 1,000:');
    expect(parseSexpr(text).issues.map((i) => i.code)).toEqual(['repr.codec.sexpr.elided']);
  });
});

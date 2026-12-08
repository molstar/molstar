/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

// The stored S-expression (_spec/README.md "Codecs"): every column whole and every remark, read back as printed.

import { describe, expect, it } from 'vitest';
import { ConformanceLanguage, checkCodec } from '../../../codec/index.js';
import { normalize } from '../../../schema/index.js';
import { type AtomsDialect, categoryColumn, hashNode, type Node, revisionOf } from '../../../tree/index.js';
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

describe('repr/codecs/sexpr: the stored printing reads remarks', () => {
  const dataForms = new Set(['expr']);

  it('gives the conformance trees back by both hashes, in both dialects and with a language', () => {
    for (const atoms of ['strings', 'typed'] as AtomsDialect[]) {
      expect(checkCodec(sexprCodec({ stored: true, atoms }))).toEqual([]);
      expect(checkCodec(sexprCodec({ stored: true, atoms, language: ConformanceLanguage }))).toEqual([]);
      // every remark prints, whatever `remarks` says
      expect(checkCodec(sexprCodec({ stored: true, atoms, remarks: false }))).toEqual([]);
    }
  });

  it('reads comments at every anchor, two at one anchor and a comment with data, and prints them back', () => {
    const text = [
      '; the root',
      ';',
      '; two lines',
      '(@comment "a second at the head")',
      '(doc',
      '  ; on any',
      '  :any 1',
      '  (@comment "with data" :k 1 :$at (:key "any"))',
      '  :slot',
      '    ; the slot',
      '    (expr',
      '      ; first arg',
      '      /data/p53',
      '      ; the slot tail',
      '    )',
      '  :$custom (',
      '    ; on c',
      '    :c 1)',
      '  ; a child',
      '  (item a :any x',
      '    ; the child tail',
      '  )',
      '  (@ext:tool "with data" :fold true :n [1 2])',
      '  ; the end',
      ')',
    ].join('\n');
    const stored = sexprCodec({ stored: true });
    const read = stored.decode(text, { dataForms });
    expect(read.issues).toEqual([]);
    const node = read.node!;
    const by = (n: Node) => (n.remarks ?? []).map((r) => [r.type, r.text, r.at, r.data]);
    expect(by(node)).toEqual([
      ['comment', 'the root\n\ntwo lines', 'head', undefined],
      ['comment', 'a second at the head', 'head', undefined],
      ['comment', 'on any', { key: 'any' }, undefined],
      ['comment', 'with data', { key: 'any' }, { k: 1 }],
      ['comment', 'on c', { key: 'c', where: 'custom' }, undefined],
      ['ext:tool', 'with data', 'tail', { fold: true, n: [1, 2] }],
      ['comment', 'the end', 'tail', undefined],
    ]);
    expect(by(node.params!.slot as Node)).toEqual([
      ['comment', 'the slot', 'head', undefined],
      ['comment', 'first arg', { arg: 0 }, undefined],
      ['comment', 'the slot tail', 'tail', undefined],
    ]);
    expect(by(node.children![0])).toEqual([
      ['comment', 'a child', 'head', undefined],
      ['comment', 'the child tail', 'tail', undefined],
    ]);
    // printed and read again: the same tree by both hashes, and the same text
    const printed = stored.encode(node);
    const back = stored.decode(printed, { dataForms }).node!;
    expect(hashNode(back)).toBe(hashNode(node));
    expect(revisionOf(back)).toBe(revisionOf(node));
    expect(stored.encode(back)).toBe(printed);
    // the people's reader skips them: the meaning, no remarks
    const people = SexprCodec.decode(text, { dataForms }).node!;
    expect(hashNode(people)).toBe(hashNode(node));
    expect(revisionOf(people)).toBe(hashNode(node));
  });
});

describe("repr/codecs/sexpr: the stored reader takes comments wherever the people's skips them", () => {
  it("in tagged forms, an anchor and a remark's data: hoisted to the key, arg or remark holding them", () => {
    const text = [
      '(doc',
      '  :any',
      '    (:a (:$column int32 ; in a column',
      '          :values [1 ; in its values',
      '                   2])',
      '     :b (:$q 1 ; in a quantity',
      '         uM))',
      '  :slot (expr (:$sym ; in an arg',
      '                 x))',
      '  (@ext:tool ; before its text',
      '    "text"',
      '    :k [1 ; in its data',
      '        2]',
      '    :$at ; before its anchor',
      '      (:key ; in its anchor',
      '        "any")))',
    ].join('\n');
    const dataForms = new Set(['expr']);
    const stored = sexprCodec({ stored: true });
    const people = SexprCodec.decode(text, { dataForms });
    expect(people.issues).toEqual([]);
    const read = stored.decode(text, { dataForms });
    expect(read.issues).toEqual([]);
    const node = read.node!;
    expect(hashNode(node)).toBe(hashNode(people.node!));
    const by = (n: Node) => (n.remarks ?? []).map((r) => [r.type, r.text, r.at]);
    const any = { key: 'any' };
    expect(by(node)).toEqual([
      ['comment', 'in a column', any],
      ['comment', 'in its values', any],
      ['comment', 'in a quantity', any],
      ['ext:tool', 'text', any],
      ['comment', 'before its text', any],
      ['comment', 'before its anchor', any],
      ['comment', 'in its anchor', any],
      ['comment', 'in its data', any],
    ]);
    expect(by(node.params!.slot as Node)).toEqual([['comment', 'in an arg', { arg: 0 }]]);
    // printed and read again: the same tree by both hashes
    const back = stored.decode(stored.encode(node), { dataForms }).node!;
    expect(hashNode(back)).toBe(hashNode(node));
    expect(revisionOf(back)).toBe(revisionOf(node));
  });

  it('refuses a remark form that says its anchor twice', () => {
    const { node, issues } = parseSexpr('(doc :a 1 (@x :$at "head" :$at "tail"))', { remarks: true });
    expect(node).toBeUndefined();
    expect(issues.map((i) => [i.code, i.offset])).toEqual([['repr.codec.sexpr.shape', 26]]);
  });
});

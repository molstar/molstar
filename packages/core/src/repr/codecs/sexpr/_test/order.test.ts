/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

// The canonical printing (_spec/codecs.md "Codecs", S-expressions: Canonical order): keys in their declared order, the rest
// sorted, so equal trees built in different key orders print alike.

import { describe, expect, it } from 'vitest';
import { ConformanceLanguage } from '../../../codec/index.js';
import { defineLanguage, normalize } from '../../../schema/index.js';
import { hashNode, type Node, type Remark, revisionOf } from '../../../tree/index.js';
import { parseSexpr, printSexpr, sexprCodec } from '../index.js';

const note = (text: string, at: Remark['at']): Remark => ({ type: 'comment', text, at });

/** One tree, its records built in the order `flip` picks. */
function tree(flip: boolean): Node {
  const o = <T extends Record<string, unknown>>(r: T): T =>
    (flip ? Object.fromEntries(Object.entries(r).reverse()) : r) as T;
  return {
    kind: 'doc',
    params: o({
      any: o({ z: 1, a: o({ y: [1], b: 2 }) }),
      slot: { kind: 'expr', args: [o({ q: 1, p: 2 })], params: o({ any: 1, 'ext:x': 2 }) },
      list: [{ kind: 'item', params: o({ any: 1, u8: new Uint8Array([1]) }) }],
    }),
    custom: o({ zeta: 1, alpha: 2 }),
    remarks: [{ type: 'ext:tool', data: o({ w: 1, v: 2 }), at: 'tail' }, note('on any', { key: 'any' })],
    children: [
      {
        kind: 'item',
        id: 'a',
        params: o({
          f32: new Float32Array([0.5]),
          'ext:mine': true,
          any: 'x',
          i8: new Int8Array([1]),
          rows: o({ label: ['l'], extra: [1], start: new Int32Array([0]), score: [0.5] }),
        }),
      },
      { kind: 'ext:thing', params: o({ b: 1, a: o({ d: 1, c: 2 }) }) },
    ],
  };
}

describe('repr/codecs/sexpr: the canonical order', () => {
  const options = { language: ConformanceLanguage, order: 'declared' } as const;
  const a = normalize(ConformanceLanguage, tree(false));
  const b = normalize(ConformanceLanguage, tree(true));

  it('two equal trees built in different key orders print alike', () => {
    expect(revisionOf(a)).toBe(revisionOf(b));
    expect(printSexpr(a, { language: ConformanceLanguage })).not.toBe(printSexpr(b, { language: ConformanceLanguage }));
    expect(printSexpr(a, options)).toBe(printSexpr(b, options));
    const stored = sexprCodec({ ...options, stored: true });
    expect(stored.encode(a)).toBe(stored.encode(b));
    // without a language every key is sorted: still alike
    expect(printSexpr(a, { order: 'declared' })).toBe(printSexpr(b, { order: 'declared' }));
  });

  it('orders params by their declaration, then the undeclared sorted; nothing else changes', () => {
    const text = printSexpr(b, options);
    // the root declares any, slot, list; `item` any, i8, …, f32, …, rows; a table its columns start, score,
    // label; then
    // the undeclared sorted: an extension's key, custom data, an `any`'s records, a remark's data, an extension kind
    expect(text).toBe(
      [
        '(doc',
        '  ; on any',
        '  :any (:a (:b 2 :y [1]) :z 1)',
        '  :slot (expr (:p 2 :q 1) :any 1 :"ext:x" 2)',
        '  :list [(item :any 1 :u8 [1])]',
        '  :$custom (:alpha 2 :zeta 1)',
        '  (item a',
        '    :any x',
        '    :i8 [1]',
        '    :f32 [0.5]',
        '    :rows (:start [0] :score [0.5] :label [l] :extra [1])',
        '    :"ext:mine" true)',
        '  (ext:thing :a (:c 2 :d 1) :b 1)',
        '  (@ext:tool :v 2 :w 1))',
      ].join('\n'),
    );
    const back = parseSexpr(text, { dataForms: new Set(['expr']), remarks: true });
    expect(back.issues).toEqual([]);
    const read = normalize(ConformanceLanguage, back.node!);
    expect(hashNode(read)).toBe(hashNode(a));
    expect(revisionOf(read)).toBe(revisionOf(a));
  });

  it('orders by the place, not the object: a record shared by a declared and an untyped place prints as copies', () => {
    const Shared = defineLanguage({
      id: 'shared',
      version: '1.0.0',
      root: 'doc',
      doc: 'A record param beside an `any`.',
      kinds: {
        doc: {
          doc: 'The root.',
          parents: [],
          params: {
            rec: {
              type: 'record',
              fields: { z: { type: 'integer', doc: 'Z.' }, a: { type: 'integer', doc: 'A.' } },
              doc: 'A record.',
            },
            any: { type: 'any', doc: 'Anything.' },
          },
        },
      },
    });
    const record = { a: 1, z: 2 };
    const shared: Node = { kind: 'doc', params: { rec: record, any: record } };
    const copies: Node = { kind: 'doc', params: { rec: { a: 1, z: 2 }, any: { a: 1, z: 2 } } };
    const options = { language: Shared, order: 'declared' } as const;
    expect(printSexpr(shared, options)).toBe('(doc :rec (:z 2 :a 1) :any (:a 1 :z 2))');
    expect(printSexpr(copies, options)).toBe(printSexpr(shared, options));
    // `held`, the default, as each record holds its keys
    expect(printSexpr(shared, { language: Shared, order: 'held' })).toBe('(doc :rec (:a 1 :z 2) :any (:a 1 :z 2))');
  });
});

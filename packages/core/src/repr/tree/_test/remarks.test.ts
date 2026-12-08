/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

// Remarks on the tree (_spec/README.md "The tree", "Identity"): the shape and its checks. Misuse is a type error
// (`@ts-expect-error`, checked when the tests are type-checked).

import { describe, expect, it } from 'vitest';
import { address, assertPrintable, type Node, type Remark, type RemarkAnchor, remarkMisfit } from '../index.js';

describe('repr/tree: remarks, the shape', () => {
  it('takes a remark at every anchor, on any node', () => {
    const anchors: RemarkAnchor[] = ['head', 'tail', { key: 'a' }, { key: 'c', where: 'custom' }, { arg: 0 }];
    const remarks: Remark[] = anchors.map((at) => ({ type: 'comment', text: 'note', at }));
    remarks.push({ type: 'ext:layout', data: { fold: true, ref: address('/a') }, at: 'head' });
    const form: Node = { kind: 'q', args: [1], remarks };
    const node: Node = { kind: 'spec', params: { a: 1, slot: form }, custom: { c: 2 }, remarks };
    expect(() => assertPrintable(node)).not.toThrow();
    expect(() => assertPrintable(form)).not.toThrow();
    for (const r of remarks) expect(remarkMisfit(r)).toBeUndefined();
  });

  it('refuses a malformed remark when printing, and says why', () => {
    const bad: unknown[] = [
      { text: 'no type', at: 'head' },
      { type: 'Not a word', at: 'head' },
      { type: 'comment', text: 1, at: 'head' },
      { type: 'comment', data: [1], at: 'head' },
      { type: 'comment', data: { $x: 1 }, at: 'head' },
      { type: 'comment', at: 'middle' },
      { type: 'comment', at: { key: 'a', where: 'args' } },
      { type: 'comment', at: { arg: -1 } },
      { type: 'comment', at: { arg: 0, key: 'a' } },
      { type: 'comment', at: 'head', kind: 'x' },
      { type: 'comment', at: 'head', extra: 1 },
    ];
    for (const r of bad) {
      expect(remarkMisfit(r)).toBeTypeOf('string');
      expect(() => assertPrintable({ kind: 'a', remarks: [r as Remark] })).toThrow(/remark/);
    }
    expect(() => assertPrintable({ kind: 'a', remarks: {} as never })).toThrow(/remarks are a list/);
  });

  it('types a remark: `type`, not `kind`; an anchor of four shapes', () => {
    // @ts-expect-error: a remark has a type, not a kind
    const a: Remark = { kind: 'comment', at: 'head' };
    // @ts-expect-error: an anchor is one of four shapes
    const b: Remark = { type: 'comment', at: 'middle' };
    // @ts-expect-error: a key's anchor is in params or custom
    const c: RemarkAnchor = { key: 'a', where: 'args' };
    // @ts-expect-error: a remark's data is a record
    const d: Remark = { type: 'editor', data: [1], at: 'tail' };
    expect([a, b, c, d]).toHaveLength(4);
  });
});

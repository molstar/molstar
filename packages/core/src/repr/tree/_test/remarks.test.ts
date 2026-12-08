/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

// Remarks on the tree (_spec/README.md "The tree", "Identity"): the shape and its checks. Misuse is a type error
// (`@ts-expect-error`, checked when the tests are type-checked).

import { describe, expect, it } from 'vitest';
import {
  address,
  assertPrintable,
  hashNode,
  hashRemarks,
  type Node,
  nodesEqual,
  type Remark,
  type RemarkAnchor,
  remarkMisfit,
  revisionOf,
  sameRevision,
  valuesEqual,
} from '../index.js';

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

const note = (text: string, at: RemarkAnchor = 'head'): Remark => ({ type: 'comment', text, at });

/** A tree with a place for remarks at every depth: the root, a child, a slot's node, a data form in args and in a list. */
function tree(r: { root?: Remark[]; child?: Remark[]; slot?: Remark[]; arg?: Remark[]; listed?: Remark[] } = {}): Node {
  const withR = (n: Node, rs: Remark[] | undefined): Node => (rs ? { ...n, remarks: rs } : n);
  const inner = withR({ kind: 'q', args: [1, 'x'] }, r.arg);
  const form = { kind: 'and', args: [inner, 2] };
  return withR(
    {
      kind: 'spec',
      params: {
        title: 't',
        slot: withR({ kind: 'track', params: { n: 1 } }, r.slot),
        list: [withR({ kind: 'q', args: [3] }, r.listed)],
      },
      children: [withR({ kind: 'item', id: 'a', params: { select: form } }, r.child), { kind: 'item', id: 'b' }],
    },
    r.root,
  );
}

describe('repr/tree: the remark hash and revisions', () => {
  it('leaves the meaning hash alone: the pinned hash with remarks, a tree equal with and without them', () => {
    const pinned: Node = { kind: 'population', id: 'p1', params: { name: 'ä', count: 3 }, remarks: [note('x')] };
    expect(hashNode(pinned)).toBe('066e920268ab0cde469132d9e0a89ea2');
    const all = [note('r')];
    const plain = tree();
    const remarked = tree({ root: all, child: all, slot: all, arg: all, listed: all });
    expect(hashNode(remarked)).toBe(hashNode(plain));
    expect(nodesEqual(remarked, plain)).toBe(true);
    expect(valuesEqual({ s: remarked }, { s: plain })).toBe(true);
  });

  it('is empty for a tree with none, and a remark-free revision is its meaning hash', () => {
    const plain = tree();
    expect(hashRemarks(plain)).toBe('');
    expect(revisionOf(plain)).toBe(hashNode(plain));
    expect(hashRemarks({ kind: 'a', remarks: [] })).toBe('');
    expect(revisionOf({ kind: 'a', remarks: [] })).toBe(hashNode({ kind: 'a' }));
  });

  it('tells a remark apart at every place: the root, a child, a slot, a data form in args and in a list', () => {
    const one = [note('r')];
    const places = ['root', 'child', 'slot', 'arg', 'listed'] as const;
    const revisions = new Set<string>([revisionOf(tree())]);
    for (const p of places) {
      const t = tree({ [p]: one });
      expect(hashRemarks(t)).toMatch(/^[0-9a-f]{32}$/);
      expect(revisionOf(t)).toBe(`${hashNode(t)}+${hashRemarks(t)}`);
      expect(sameRevision(t, tree())).toBe(false);
      expect(sameRevision(t, tree({ [p]: one }))).toBe(true);
      revisions.add(revisionOf(t));
    }
    expect(revisions.size).toBe(places.length + 1);
  });

  it('covers each remark field and anchor, and their order', () => {
    const lists: Remark[][] = [
      [note('a')],
      [note('b')],
      [{ type: 'comment', at: 'head' }],
      [{ type: 'editor', text: 'a', at: 'head' }],
      [{ type: 'comment', text: 'a', data: { fold: true }, at: 'head' }],
      [{ type: 'comment', text: 'a', data: { fold: false }, at: 'head' }],
      [{ type: 'comment', text: 'a', data: { ref: address('/a') }, at: 'head' }],
      [note('a', 'tail')],
      [note('a', { key: 'k' })],
      [note('a', { key: 'k', where: 'custom' })],
      [note('a', { key: 'l' })],
      [note('a', { arg: 0 })],
      [note('a', { arg: 1 })],
      [note('a'), note('b')],
      [note('b'), note('a')],
    ];
    const hashes = new Set(lists.map((remarks) => hashRemarks({ kind: 'a', remarks })));
    expect(hashes.size).toBe(lists.length);
    // the order across anchors is not data: a text spelling prints them by anchor
    expect(hashRemarks({ kind: 'a', remarks: [note('a', 'tail'), note('b')] })).toBe(
      hashRemarks({ kind: 'a', remarks: [note('b'), note('a', 'tail')] }),
    );
    // where: params is the default
    expect(hashRemarks({ kind: 'a', remarks: [note('a', { key: 'k', where: 'params' })] })).toBe(
      hashRemarks({ kind: 'a', remarks: [note('a', { key: 'k' })] }),
    );
  });

  it('places a sub-node remark: the same remark on another child is another revision', () => {
    const x: Node = {
      kind: 'p',
      children: [
        { kind: 'c', id: 'a', remarks: [note('r')] },
        { kind: 'c', id: 'b' },
      ],
    };
    const y: Node = {
      kind: 'p',
      children: [
        { kind: 'c', id: 'a' },
        { kind: 'c', id: 'b', remarks: [note('r')] },
      ],
    };
    expect(hashNode(x)).toBe(hashNode(y));
    expect(revisionOf(x)).not.toBe(revisionOf(y));
  });

  it('compares values by revision: a slot or a list holding a remarked node', () => {
    const a = tree({ slot: [note('r')] }).params!;
    const b = tree().params!;
    expect(valuesEqual(a, b)).toBe(true);
    expect(sameRevision(a, b)).toBe(false);
    expect(sameRevision(a, tree({ slot: [note('r')] }).params!)).toBe(true);
    expect(sameRevision([1, 'x'], [1, 'x'])).toBe(true);
    expect(sameRevision(1, 2)).toBe(false);
    expect(sameRevision(0, -0)).toBe(false);
    expect(sameRevision(Number.NaN, Number.NaN)).toBe(true);
    expect(sameRevision(undefined, undefined)).toBe(true);
  });
});

describe('repr/tree: remark data walked apart', () => {
  /** A seeded generator (mulberry32). */
  function rng(seed: number) {
    let s = seed >>> 0;
    return () => {
      s = (s + 0x6d2b79f5) >>> 0;
      let t = s;
      t = Math.imul(t ^ (t >>> 15), t | 1);
      t ^= t + Math.imul(t ^ (t >>> 7), t | 61);
      return ((t ^ (t >>> 14)) >>> 0) / 4294967296;
    };
  }
  /** A tree whose remarks' data hold nodes with remarks (and data of their own), at every depth. */
  function shaped(r: () => number, depth: number, inData = 0): Node {
    const remarks: Remark[] = [];
    if (r() < 0.6) remarks.push(note(`t${Math.floor(r() * 3)}`));
    if (inData < 2 && r() < 0.6)
      remarks.push({
        type: 'editor',
        data: { n: shaped(r, 1, inData + 1), k: [shaped(r, 0, inData + 1)] },
        at: 'tail',
      });
    const children = depth > 0 ? Array.from({ length: Math.floor(r() * 3) }, () => shaped(r, depth - 1, inData)) : [];
    return {
      kind: 'n',
      ...(r() < 0.3 ? { params: { s: shaped(r, 0, inData + 1) } } : {}),
      ...(children.length ? { children } : {}),
      ...(remarks.length ? { remarks } : {}),
    };
  }
  /** Every node object of a tree, remarks' data and values included. */
  function nodesOf(n: Node, out: Node[] = []): Node[] {
    out.push(n);
    const values = (v: unknown) => {
      if (typeof v !== 'object' || v === null) return;
      if (Array.isArray(v)) v.forEach(values);
      else if ('kind' in v) nodesOf(v as Node, out);
      else Object.values(v).forEach(values);
    };
    values(n.params);
    for (const c of n.children ?? []) nodesOf(c, out);
    for (const r of n.remarks ?? []) values(r.data);
    return out;
  }

  it('gives equal trees one revision, whatever was hashed before (seeded)', () => {
    const r = rng(31);
    for (let i = 0; i < 200; i++) {
      const t = shaped(r, 3);
      const fresh = structuredClone(t);
      // hash a seeded subset of the inner nodes first, in a seeded order
      const inner = nodesOf(t).slice(1);
      for (const n of inner) if (r() < 0.5) hashNode(n);
      for (const n of inner.reverse()) if (r() < 0.3) hashNode(n);
      expect(revisionOf(t), `case ${i}`).toBe(revisionOf(fresh));
      expect(hashNode(t)).toBe(hashNode(fresh));
    }
  });

  it('counts a node in a remark’s data by both its hashes', () => {
    const inData = (text: string): Node => ({
      kind: 'a',
      remarks: [{ type: 'editor', data: { n: { kind: 'q', remarks: [note(text)] } }, at: 'head' }],
    });
    expect(hashNode(inData('i'))).toBe(hashNode(inData('j')));
    expect(revisionOf(inData('i'))).not.toBe(revisionOf(inData('j')));
    expect(sameRevision(inData('i'), inData('j'))).toBe(false);
  });
});

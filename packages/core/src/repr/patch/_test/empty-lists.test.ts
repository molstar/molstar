/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

// A patch leaves no empty list behind (_spec/patches.md "Patches", No empty list): a parent whose last child an op
// takes has no `children`, a node whose remark list a `remark` op empties no `remarks`, so a round trip gives a tree
// equal to the original by structure, not by hash alone (the hashes read an empty list as none).

import { describe, expect, it } from 'vitest';
import { applyPatch, type Patch } from '../../patch.js';
import type { Node, Remark } from '../../tree/index.js';

const note: Remark = { type: 'comment', text: 'n', at: 'head' };
const leaf = (id: string): Node => ({ kind: 'leaf', id });

function applied(root: Node, patch: Patch): Node {
  const r = applyPatch(root, patch);
  if (!r.ok) throw new Error(r.issues.map((i) => i.code).join());
  return r.root;
}

describe('repr/patch: no empty list left behind', () => {
  const tree = (...kids: Node[]): Node => ({
    kind: 'doc',
    children: [
      { kind: 'box', id: 'a', ...(kids.length ? { children: kids } : {}) },
      { kind: 'box', id: 'b' },
    ],
  });

  it('a remove of the last child, by address or by index, drops the list', () => {
    expect(applied(tree(leaf('x')), { ops: [{ op: 'remove', at: ['a', 'x'] }] })).toEqual(tree());
    expect(applied(tree(leaf('x')), { ops: [{ op: 'remove', at: ['a'], child: 0 }] })).toEqual(tree());
  });

  it('a move of the last child to another parent drops the list', () => {
    const r = applied(tree(leaf('x')), { ops: [{ op: 'move', at: ['a', 'x'], parent: ['b'], place: { last: true } }] });
    expect(r).toEqual({
      kind: 'doc',
      children: [
        { kind: 'box', id: 'a' },
        { kind: 'box', id: 'b', children: [leaf('x')] },
      ],
    });
  });

  it('a remark op emptying a list leaves no remarks', () => {
    const root = tree({ ...leaf('x'), remarks: [note] });
    expect(applied(root, { ops: [{ op: 'remark', at: ['a', 'x'], remarks: [] }] })).toEqual(tree(leaf('x')));
  });

  it('remove, insert and remove again give the original by structure', () => {
    const root = tree(leaf('x'));
    const removed = applied(root, { ops: [{ op: 'remove', at: ['a', 'x'] }] });
    expect(removed).toEqual(tree());
    const back = applied(removed, { ops: [{ op: 'insert', parent: ['a'], place: { last: true }, node: leaf('x') }] });
    expect(back).toEqual(root);
    expect(applied(back, { ops: [{ op: 'remove', at: ['a'], child: 0 }] })).toEqual(tree());
    // a tree written with no children: an insert and its inverse give it back as written
    const r = applyPatch(tree(), { ops: [{ op: 'insert', parent: ['a'], place: { index: 0 }, node: leaf('y') }] });
    expect(r.ok && applied(r.root, r.inverse!)).toEqual(tree());
  });
});

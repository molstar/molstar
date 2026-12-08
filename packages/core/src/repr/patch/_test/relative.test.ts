/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

// Relative refs in patches (_spec/README.md "Patches", Refs follow a move or a rename): a relative ref is never read
// from the root. Expectations name the target by hand, from the tree as written.

import { describe, expect, it } from 'vitest';
import { applyPatch, merge3, patchFromNode } from '../../patch.js';
import { address, type Node, type Value } from '../../tree/index.js';

const leaf = (id: string, params?: Node['params']): Node => ({ kind: 'leaf', id, ...(params ? { params } : {}) });
const box = (id: string, params: Node['params'] | undefined, ...children: Node[]): Node => ({
  kind: 'box',
  id,
  ...(params ? { params } : {}),
  ...(children.length ? { children } : {}),
});
const doc = (...children: Node[]): Node => ({ kind: 'doc', children });

describe('a relative ref is never read from the root', () => {
  it('removing /a leaves ./a in /r alone: it names /r/a, which stays', () => {
    const root = doc(box('a', undefined), box('r', { link: address('./a') as Value }, leaf('a')));
    const r = applyPatch(root, { ops: [{ op: 'remove', at: ['a'] }] });
    expect(r.issues).toEqual([]);
    expect(r.ok).toBe(true);
  });

  it('a rename of /a does not rewrite ./a in /r', () => {
    const root = doc(box('a', undefined), box('r', { link: address('./a') as Value }, leaf('a')));
    const r = applyPatch(root, {
      ops: [{ op: 'move', at: ['a'], parent: [], place: { last: true }, rename: 'b' }],
    });
    const link = r.ok ? r.root.children!.find((c) => c.id === 'r')!.params!.link : undefined;
    expect(String(link)).toBe('./a');
  });
});

describe('merge3 reads a relative ref from its holder', () => {
  it('leaves out a relative ref theirs wrote to what only theirs inserted, when ours inserted another there', () => {
    const b = doc(box('a', undefined), box('c', undefined));
    const withN = (label: string) => doc(box('a', undefined), box('c', undefined, leaf('n', { label })));
    const x = withN('ours');
    const y0 = withN('theirs');
    // ../c/n from /a names /c/n: the set depends on theirs' insert
    const y = { ...y0, children: [{ ...y0.children![0], custom: { see: address('../c/n') } }, y0.children![1]] };
    const r = merge3(b, x, y);
    expect(r.ok).toBe(false);
    if (r.ok) return;
    expect(r.conflicts.map((c) => [c.kind, c.at, c.theirs.map((o) => o.op)])).toEqual([
      ['insert', ['c', 'n'], ['set', 'insert']],
    ]);
  });
});

describe("a stored patch's at and parent are from the root", () => {
  it('a relative one is repr.patch.op, with the reason', () => {
    const node: Node = {
      kind: 'patch',
      children: [
        { kind: 'set', params: { at: './a', key: 'k', value: 1 } },
        { kind: 'move', params: { at: '/a', parent: '..', last: true } },
        { kind: 'insert', params: { parent: '../b', last: true, node: { kind: 'x', id: 'n' } } },
      ],
    };
    const { patch, issues } = patchFromNode(node);
    expect(patch).toBeUndefined();
    expect(issues.map((i) => [i.code, i.path, !!i.hint])).toEqual([
      ['repr.patch.op', ['children', 0, 'params', 'at'], true],
      ['repr.patch.op', ['children', 1, 'params', 'parent'], true],
      ['repr.patch.op', ['children', 2, 'params', 'parent'], true],
    ]);
  });
});

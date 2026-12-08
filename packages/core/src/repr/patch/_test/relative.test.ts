/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

// Relative refs in patches (_spec/README.md "Patches", Refs follow a move or a rename): a relative ref is never read
// from the root. Expectations name the target by hand, from the tree as written.

import { describe, expect, it } from 'vitest';
import { applyPatch } from '../../patch.js';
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

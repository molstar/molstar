/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

// Definitions under patches (_spec/patches.md "Patches", Link integrity), beyond the conformance cases: a use's `set` is
// one key to `diff` and `merge3` (written whole, two different edits a conflict: no mechanism of its own); the uses an
// edit of a def reaches are re-validated with what the edit made wrong only, and the rest of the tree is never read.

import { describe, expect, it } from 'vitest';
import { applyPatch, diff, merge3 } from '../../patch.js';
import { normalize } from '../../schema/index.js';
import { address, hashNode, type Node, revisionOf, type Value } from '../../tree/index.js';
import { PatchDefsLanguage as L } from '../conformance-defs.js';
import { refIndexOf } from '../ref-index.js';

type P = Record<string, Value>;
const nd = (kind: string, id?: string, params?: P, ...children: Node[]): Node => ({
  kind,
  ...(id !== undefined ? { id } : {}),
  ...(params ? { params } : {}),
  ...(children.length ? { children } : {}),
});
const op = (kind: string, params: P) => nd(kind, undefined, params);
const set = (...ops: Node[]): Node => ({ kind: 'patch', children: ops });
const use = (id: string, def: string, extra: P = {}) => nd('use', id, { def: address(def), ...extra });
const d = () => nd('def', 'd', undefined, nd('group', 'r', undefined, nd('leaf', 'a'), nd('leaf', 'b')));
const tree = (uSet?: Node, ...more: Node[]) =>
  normalize(
    L,
    nd(
      'doc',
      undefined,
      undefined,
      nd('defs', 'defs', undefined, d()),
      nd('group', 'h', undefined, use('u', '/defs/d', uSet ? { set: uSet } : {})),
      ...more,
    ),
  );
const label = (at: string, value: string) => op('set', { at, key: 'label', value });

describe('repr/patch: a use’s set is one key to diff and merge', () => {
  it('diff writes it whole', () => {
    const a = tree(set(label('./a', 'x'), label('./b', 'y')));
    const b = tree(set(label('./a', 'x'), label('./b', 'z')));
    const p = diff(a, b);
    expect(p.ops).toEqual([{ op: 'set', at: ['h', 'u'], key: 'set', value: b.children![1].children![0].params!.set }]);
    const r = applyPatch(a, p, { language: L });
    expect(r.ok && revisionOf(r.root)).toBe(revisionOf(b));
  });

  it('two different edits of it conflict, one edit merges', () => {
    const base = tree(set(label('./a', 'x')));
    const ours = tree(set(label('./a', 'x'), label('./b', 'y')));
    const theirs = tree(set(label('./a', 'w')));
    const m = merge3(base, ours, theirs, { language: L });
    expect(m.ok).toBe(false);
    if (!m.ok) expect(m.conflicts.map((c) => [c.kind, c.at])).toEqual([['set', ['h', 'u']]]);
    const one = merge3(base, ours, base, { language: L });
    expect(one.ok && revisionOf(one.root)).toBe(revisionOf(ours));
    // the same edit on both sides is no conflict
    expect(merge3(base, ours, ours, { language: L }).ok).toBe(true);
  });
});

describe('repr/patch: the uses an edit of a def reaches are re-validated', () => {
  it('says what the edit made wrong, never an issue the use had before', () => {
    // u lacks a required argument already; the edit makes b's set off nothing new
    const withParams = (params: P) =>
      normalize(
        L,
        nd(
          'doc',
          undefined,
          undefined,
          nd('defs', 'defs', undefined, nd('def', 'd', { params }, nd('group', 'r', undefined, nd('leaf', 'a')))),
          nd('group', 'h', undefined, use('u', '/defs/d')),
        ),
      );
    const root = withParams({ p: { type: 'string', required: true } });
    const edit = {
      op: 'set',
      at: ['defs', 'd'],
      key: 'params',
      value: { p: { type: 'string', required: true }, q: { type: 'number' } },
    } as const;
    const r = applyPatch(root, { ops: [edit] }, { language: L });
    expect(r.ok).toBe(true);
    const worse = { ...edit, value: { p: { type: 'string', required: true }, q: { type: 'number', required: true } } };
    const no = applyPatch(root, { ops: [worse] }, { language: L });
    expect(no.ok).toBe(false);
    expect(no.issues.map((i) => [i.code, (i.path ?? []).slice(-1)[0]])).toEqual([['repr.schema.def.arg_missing', 'q']]);
  });

  it('reads the uses and the defs they reach, never the rest of the tree', () => {
    // a node read is any of its own keys read: the leaves of a group no edit reaches
    let reads = 0;
    const counted = (n: Node): Node =>
      new Proxy(n, {
        get(target, key, receiver) {
          reads++;
          return Reflect.get(target, key, receiver);
        },
      });
    const big = nd('group', 'big', undefined, ...Array.from({ length: 2000 }, (_, i) => counted(nd('leaf', `l${i}`))));
    const root = tree(set(label('./a', 'x')), big);
    hashNode(root);
    refIndexOf(root, L); // an editing session: the revision's index exists
    reads = 0;
    const ops = [
      { op: 'set', at: ['defs', 'd'], key: 'params', value: { p: { type: 'string' } } },
      { op: 'set', at: ['defs', 'd', 'r', 'a'], key: 'label', value: 'z' },
    ] as const;
    const r = applyPatch(root, { ops: [...ops] }, { language: L });
    expect(r.ok).toBe(true);
    expect(reads).toBe(0);
  });
});

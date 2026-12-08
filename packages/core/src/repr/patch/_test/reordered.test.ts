/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

// What the draft records for change classes (_spec/patches.md "Patches", `Changes`): `reordered`, the parents whose
// kept children's relative order changed, and `ParamChange.rewritten`, the keys only a ref rewrite changed, per op
// sequence.

import { describe, expect, it } from 'vitest';
import { type ApplyOptions, applyPatch, type Patch, patchLanguage } from '../../patch.js';
import { normalize } from '../../schema/index.js';
import { address, type Node } from '../../tree/index.js';
import { PatchConformanceLanguage as PC } from '../conformance.js';

const leaf = (id: string, params?: Node['params']): Node => ({ kind: 'leaf', id, ...(params ? { params } : {}) });
const box = (id: string, params: Node['params'] | undefined, ...children: Node[]): Node => ({
  kind: 'box',
  id,
  ...(params ? { params } : {}),
  ...(children.length ? { children } : {}),
});
const doc = (...children: Node[]): Node => ({ kind: 'doc', children });
const languages = (id: string) => (id === 'pc.patch' ? patchLanguage(PC) : undefined);
const lang: ApplyOptions = { language: PC, validate: { languages } };
const norm = (n: Node): Node => normalize(PC, n, { languages });

function applied(root: Node, patch: Patch, options?: ApplyOptions) {
  const r = applyPatch(root, patch, options);
  if (!r.ok) throw new Error(r.issues.map((i) => i.code).join());
  return r;
}

describe('repr/patch: Changes.reordered', () => {
  const root = doc(box('a', undefined, leaf('x'), leaf('y'), leaf('z')), box('b', undefined, leaf('w')));

  it('a reorder within a parent: the parent, with its kind', () => {
    const r = applied(root, { ops: [{ op: 'move', at: ['a', 'z'], parent: ['a'], place: { after: null } }] });
    expect(r.changes.reordered).toEqual([{ at: ['a'], kind: 'box' }]);
    expect(r.changes.children).toEqual([['a']]);
    expect(r.changes.moved).toEqual([]);
  });

  it('a move out and back to its place: nothing; back to another place: a reorder, never a move', () => {
    const out = { op: 'move', at: ['a', 'x'], parent: ['b'], place: { last: true } } as const;
    const same = applied(root, { ops: [out, { op: 'move', at: ['b', 'x'], parent: ['a'], place: { after: null } }] });
    expect(same.changed).toBe(false);
    expect(same.changes.reordered).toBeUndefined();
    const other = applied(root, { ops: [out, { op: 'move', at: ['b', 'x'], parent: ['a'], place: { last: true } }] });
    expect(other.changes).toEqual({
      made: [],
      params: [],
      children: [['a']],
      removed: [],
      moved: [],
      reordered: [{ at: ['a'], kind: 'box' }],
    });
  });

  it('a rename in place is a move and no reorder; a rename that moves the node reorders its kept siblings', () => {
    const rename = (place: { after: string | null } | { last: true }) =>
      applied(root, { ops: [{ op: 'move', at: ['a', 'x'], parent: ['a'], place, rename: 'v' }] }).changes;
    expect(rename({ after: null }).reordered).toBeUndefined();
    expect(rename({ after: null }).moved).toEqual([{ from: ['a', 'x'], to: ['a', 'v'] }]);
    expect(rename({ last: true }).reordered).toEqual([{ at: ['a'], kind: 'box' }]);
  });

  it('membership alone is no reorder: an insert, a remove, a node moved in or out', () => {
    const r = applied(root, {
      ops: [
        { op: 'insert', parent: ['a'], place: { after: null }, node: leaf('n') },
        { op: 'remove', at: ['a', 'y'] },
        { op: 'move', at: ['b', 'w'], parent: ['a'], place: { after: 'n' } },
      ],
    });
    expect(r.changes.children).toEqual([['a'], ['b']]);
    expect(r.changes.reordered).toBeUndefined();
  });

  it('a reorder then a remove of the node moved: no reorder left', () => {
    const r = applied(root, {
      ops: [
        { op: 'move', at: ['a', 'z'], parent: ['a'], place: { after: null } },
        { op: 'remove', at: ['a', 'z'] },
      ],
    });
    expect(r.changes.reordered).toBeUndefined();
    expect(r.changes.removed).toEqual([['a', 'z']]);
  });

  it('a replaced child keeps its place in the order (lineage); a moved parent is reordered at its new address', () => {
    const r = applied(root, {
      ops: [
        { op: 'replace', at: ['a', 'x'], node: leaf('x', { label: 'X' }) },
        { op: 'move', at: ['a', 'x'], parent: ['a'], place: { last: true } },
        { op: 'move', at: ['a'], parent: ['b'], place: { last: true } },
      ],
    });
    expect(r.changes.reordered).toEqual([{ at: ['b', 'a'], kind: 'box' }]);
  });
});

describe('repr/patch: Changes.moved is net', () => {
  it('a node moved out and back under its parent renamed is no move: only the parent moved', () => {
    const root = doc(box('c', undefined, leaf('c')));
    const r = applied(root, {
      ops: [
        { op: 'move', at: ['c'], parent: [], place: { last: true }, rename: 'e' },
        { op: 'move', at: ['e', 'c'], parent: [], place: { last: true }, rename: 'c' },
        { op: 'move', at: ['c'], parent: ['e'], place: { last: true } },
      ],
    });
    expect(r.changes.moved).toEqual([{ from: ['c'], to: ['e'] }]);
    expect(r.changes.reordered).toBeUndefined();
  });
});

describe('repr/patch: ParamChange.rewritten', () => {
  const root = () => norm(doc(box('a', undefined, leaf('x')), box('r', { link: '/a/x', label: 'R' })));

  it('a rename then the rewrite of a ref to it: rewritten', () => {
    const r = applied(
      root(),
      { ops: [{ op: 'move', at: ['a', 'x'], parent: ['a'], place: { last: true }, rename: 'y' }] },
      lang,
    );
    expect(r.changes.params).toEqual([{ at: ['r'], keys: ['link'], where: 'params', rewritten: ['link'] }]);
  });

  it('a key an op set, before or after its rewrite, is no rewrite; another key of the node set stays apart', () => {
    const move = { op: 'move', at: ['a'], parent: [], place: { last: true }, rename: 'c' } as const;
    const label = { op: 'set', at: ['r'], key: 'label', value: 'S' } as const;
    const before = applied(root(), { ops: [{ op: 'set', at: ['r'], key: 'link', value: '/a' }, move] }, lang);
    expect(before.changes.params).toEqual([{ at: ['r'], keys: ['link'], where: 'params' }]);
    const after = applied(root(), { ops: [move, { op: 'set', at: ['r'], key: 'link', value: '/c' }] }, lang);
    expect(after.changes.params).toEqual([{ at: ['r'], keys: ['link'], where: 'params' }]);
    const both = applied(root(), { ops: [label, move] }, lang);
    expect(both.changes.params).toEqual([{ at: ['r'], keys: ['label', 'link'], where: 'params', rewritten: ['link'] }]);
  });

  it('a ref rewritten to a node then removed is no rewrite: it names nothing now', () => {
    const tree = doc(box('a', undefined, leaf('x')), box('q', undefined), box('b', { link: address('/a/x') }));
    const ops = [
      { op: 'move', at: ['a', 'x'], parent: ['q'], place: { last: true } },
      { op: 'remove', at: ['q', 'x'] },
    ] as const;
    const r = applied(tree, { ops: [...ops] }, { allowDangling: true });
    expect(r.changes.params).toEqual([{ at: ['b'], keys: ['link'], where: 'params' }]);
    // with a language too
    const typed = applied(norm(tree), { ops: [...ops] }, { ...lang, allowDangling: true });
    expect(typed.changes.params).toEqual([{ at: ['b'], keys: ['link'], where: 'params' }]);
  });

  it('a move out and back rewrites a ref to what it was: no change at all', () => {
    const r = applied(
      root(),
      {
        ops: [
          { op: 'move', at: ['a', 'x'], parent: ['r'], place: { last: true } },
          { op: 'move', at: ['r', 'x'], parent: ['a'], place: { last: true } },
        ],
      },
      lang,
    );
    expect(r.changed).toBe(false);
    expect(r.changes.params).toEqual([]);
  });
});

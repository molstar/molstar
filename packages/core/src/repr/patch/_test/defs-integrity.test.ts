/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

// Definitions under patches (_spec/patches.md "Patches", Link integrity), beyond the conformance cases: a use's `set` is
// one key to `diff` and `merge3` (written whole, two different edits a conflict: no mechanism of its own); the uses an
// edit of a def reaches are re-validated with what the edit made wrong only, and the rest of the tree is never read.

import { itWithin, ratioWithin } from '@molstar/test-harness/timing';
import { describe, expect, it } from 'vitest';
import { applyPatch, diff, merge3 } from '../../patch.js';
import { normalize } from '../../schema/index.js';
import { address, hashNode, type Node, revisionOf, type Value } from '../../tree/index.js';
import { PatchConformanceLanguage as PC } from '../conformance.js';
import { PatchDefsLanguage as L } from '../conformance-defs.js';
import { PatchRecordsLanguage as LR } from '../conformance-records.js';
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

describe('repr/patch: merge reads a use’s arguments by its role, in both spellings', () => {
  // theirs writes a relative ref argument to a node it inserts, which conflicts with ours': the argument's change
  // depends on it and is left out with it, whether the use stays, is reordered in its parent or moves to another
  it('leaves the change out with the insert it depends on, the use staying, reordered or moved', () => {
    type Spell = (p: P) => Value;
    const conflicts = (R: Spell) => {
      const hole = (name: string): Node => ({ kind: 'arg', args: [name] });
      const D = nd('def', 'd', { params: R({ t: R({ type: 'ref' }) }) }, nd('group', 'r', { target: hole('t') }));
      const u = (t: string) => nd('use', 'u', { def: address('/defs/d'), with: R({ t: address(t) }) });
      const tree = (h: Node[], g: Node[], k: Node[]) =>
        normalize(
          LR,
          nd(
            'doc',
            undefined,
            undefined,
            nd('defs', 'defs', undefined, D),
            nd('group', 'h', undefined, ...h, nd('group', 'g', undefined, ...g)),
            nd('group', 'k', undefined, nd('group', 'p'), ...k),
          ),
        );
      const base = tree([u('../../k/p')], [], []);
      const ours = tree([u('../../k/p')], [], [nd('group', 'x', { label: 'o' })]);
      const x = [nd('group', 'x', { label: 't' })];
      return [
        tree([u('../../k/x')], [], x),
        tree([nd('group', 'v'), u('../../k/x')], [], x),
        tree([], [u('../../../k/x')], x),
      ].map((theirs) => {
        const m = merge3(base, ours, theirs, { language: LR });
        return m.ok
          ? []
          : m.conflicts.map((c) => [
              c.kind,
              c.at,
              c.theirs.map((o) => [o.op, o.op === 'insert' ? [...o.parent, o.node.id] : 'at' in o ? o.at : []]),
            ]);
      });
    };
    const record = conflicts((p) => p);
    expect(record).toEqual([
      [
        [
          'insert',
          ['k', 'x'],
          [
            ['set', ['h', 'u']],
            ['insert', ['k', 'x']],
          ],
        ],
      ],
      [
        [
          'insert',
          ['k', 'x'],
          [
            ['set', ['h', 'u']],
            ['insert', ['k', 'x']],
          ],
        ],
      ],
      [
        [
          'insert',
          ['k', 'x'],
          [
            ['insert', ['h', 'g', 'u']],
            ['insert', ['k', 'x']],
          ],
        ],
      ],
    ]);
    expect(conflicts((p) => ({ kind: 'rec', params: p }))).toEqual(record);
  });
});

describe('repr/patch: a ref through a use off its surface', () => {
  // d: r → a, g → k → q; a ref from h to /h/u/g/k is off the surface until r exposes ./g/k
  const d3 = (exposes?: P) =>
    nd(
      'def',
      'd',
      undefined,
      nd(
        'group',
        'r',
        exposes,
        nd('leaf', 'a'),
        nd('group', 'g', undefined, nd('group', 'k', undefined, nd('leaf', 'q'))),
      ),
    );
  const off = (exposes?: P) =>
    normalize(
      L,
      nd(
        'doc',
        undefined,
        undefined,
        nd('defs', 'defs', undefined, d3(exposes)),
        nd('group', 'h', { target: address('/h/u/g/k') }, use('u', '/defs/d')),
      ),
    );

  it('a new exposure puts on the surface names the same node: no rebind', () => {
    const r = applyPatch(
      off(),
      { ops: [{ op: 'set', at: ['defs', 'd', 'r'], key: 'exposes', value: { kk: address('./g/k') } }] },
      { language: L },
    );
    expect(r.ok && revisionOf(r.root)).toBe(revisionOf(off({ exposes: { kk: address('./g/k') } })));
    // its inverse takes it off the surface again: an error, as a ref written off it is
    if (r.ok)
      expect(applyPatch(r.root, r.inverse, { language: L }).issues.map((i) => i.code)).toEqual([
        'repr.schema.def.surface',
      ]);
  });

  it('whose node is removed dangles', () => {
    const r = applyPatch(off(), { ops: [{ op: 'remove', at: ['defs', 'd', 'r', 'g', 'k'] }] }, { language: L });
    expect(r.issues.map((i) => i.code)).toEqual(['repr.patch.dangling']);
  });
});

describe('repr/patch: a def resolver', () => {
  it('names nothing for a language without definitions', () => {
    const root: Node = { kind: 'doc', children: [{ kind: 'box', id: 'b' }] };
    const resolve = (a: readonly string[]) =>
      a.join('/') === 'lib/t' ? { def: nd('def', 't', undefined, nd('group', 'r')), hash: 'lib-t' } : undefined;
    const r = applyPatch(
      root,
      { ops: [{ op: 'set', at: ['b'], key: 'link', value: address('/lib/t') }] },
      { language: PC, validate: { resolve } },
    );
    expect(r.issues.map((i) => i.code)).toEqual(['repr.patch.dangling']);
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

  it('reads no relative ref of the rest of the tree: the refs under a use are found by their first id', () => {
    // the groups of a subtree no edit reaches, each with a relative ref to the next: a read is any of their keys read
    let reads = 0;
    const counted = (n: Node): Node =>
      new Proxy(n, {
        get(target, key, receiver) {
          reads++;
          return Reflect.get(target, key, receiver);
        },
      });
    const n = 2000;
    const big = nd(
      'group',
      'big',
      undefined,
      ...Array.from({ length: n }, (_, i) => counted(nd('group', `g${i}`, { target: address(`../g${(i + 1) % n}`) }))),
    );
    const root = tree(set(label('./a', 'x')), big);
    hashNode(root);
    refIndexOf(root, L);
    reads = 0;
    const r = applyPatch(
      root,
      { ops: [{ op: 'set', at: ['defs', 'd', 'r', 'a'], key: 'label', value: 'z' }] },
      { language: L },
    );
    expect(r.ok).toBe(true);
    expect(reads).toBe(0);
  });

  it("reads a def's body once a root, however many uses re-validation checks", () => {
    let reads = 0;
    const counted = (x: Node): Node =>
      new Proxy(x, {
        get(target, key, receiver) {
          reads++;
          return Reflect.get(target, key, receiver);
        },
      });
    const readsWith = (uses: number) => {
      const body = nd(
        'group',
        'r',
        undefined,
        nd('leaf', 'a'),
        ...Array.from({ length: 50 }, (_, i) => counted(nd('leaf', `l${i}`))),
      );
      const root = normalize(
        L,
        nd(
          'doc',
          undefined,
          undefined,
          nd('defs', 'defs', undefined, nd('def', 'd', undefined, body)),
          nd('group', 'h', undefined, ...Array.from({ length: uses }, (_, i) => use(`u${i}`, '/defs/d'))),
        ),
      );
      hashNode(root);
      refIndexOf(root, L);
      reads = 0;
      const r = applyPatch(
        root,
        { ops: [{ op: 'set', at: ['defs', 'd', 'r', 'a'], key: 'label', value: 'z' }] },
        { language: L },
      );
      expect(r.ok).toBe(true);
      return reads;
    };
    expect(readsWith(40)).toBe(readsWith(4));
  });
});

describe('repr/patch: an edit of a def costs its uses', () => {
  /** A def, `uses` uses of it in one wide parent, and `refs` groups elsewhere, each with a ref to the next. */
  const wide = (uses: number, refs: number, relative: boolean) => {
    const root = normalize(
      L,
      nd(
        'doc',
        undefined,
        undefined,
        nd('defs', 'defs', undefined, d()),
        nd('group', 'h', undefined, ...Array.from({ length: uses }, (_, i) => use(`u${i}`, '/defs/d'))),
        nd(
          'group',
          'f',
          undefined,
          ...Array.from({ length: refs }, (_, i) =>
            nd('group', `g${i}`, { target: address(relative ? `../g${(i + 1) % refs}` : `/f/g${(i + 1) % refs}`) }),
          ),
        ),
      ),
    );
    hashNode(root);
    refIndexOf(root, L);
    return root;
  };
  const edit = (root: Node) => () =>
    expect(
      applyPatch(root, { ops: [{ op: 'set', at: ['defs', 'd', 'r', 'a'], key: 'label', value: 'z' }] }, { language: L })
        .ok,
    ).toBe(true);

  // linear: 8x the uses about 8x the time (a quadratic one was 50x); the bound leaves room for a busy machine
  itWithin('linear in the uses, in one wide parent', (within) => {
    ratioWithin(within, 20, edit(wide(500, 10, false)), edit(wide(4000, 10, false)));
  });

  // the relative refs elsewhere are found by their first ids, as the absolute ones are (a walk of them all was 500x)
  itWithin('the same with relative refs elsewhere as with absolute ones', (within) => {
    ratioWithin(within, 4, edit(wide(100, 5000, false)), edit(wide(100, 5000, true)));
  });
});

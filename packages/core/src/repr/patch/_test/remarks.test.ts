/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

// Remarks through patches (_spec/patches.md "Patches", merge.md "Merge"): what decides "no change" compares revisions
// (both hashes), so a remark-only difference is a change at each place: `applyPatch`'s `changed` and its
// `base`/`result` checks, `set`'s and `replace`'s no-op tests, `diff`'s skips, `merge3`'s equal-change collapse.

import { describe, expect, it } from 'vitest';
import { JsonCodec } from '../../codecs/json/index.js';
import { applyPatch, diff, merge3, patchFromNode, patchLanguage, patchToNode } from '../../patch.js';
import { address, hashNode, hashRemarks, type Node, type Remark, revisionOf, sameRevision } from '../../tree/index.js';
import { PatchConformanceLanguage as PC } from '../conformance.js';
import { refIndexOf } from '../ref-index.js';

const pcLanguages = (id: string) => (id === 'pc.patch' ? patchLanguage(PC) : undefined);

const note = (text: string): Remark => ({ type: 'comment', text, at: 'head' });
const slot = (remarks?: Remark[]): Node => ({ kind: 'track', params: { n: 1 }, ...(remarks ? { remarks } : {}) });
const doc = (slotRemarks?: Remark[], child?: Node): Node => ({
  kind: 'doc',
  params: { title: 'T', slot: slot(slotRemarks) },
  children: [child ?? { kind: 'item', id: 'a', params: { v: 1 } }, { kind: 'item', id: 'b' }],
});

describe('repr/patch: no change is decided by revision', () => {
  it('applyPatch: a remark-only change is changed, named by its revision', () => {
    const root = doc();
    const r = applyPatch(root, { ops: [{ op: 'set', at: [], key: 'slot', value: slot([note('r')]) }] });
    expect(r.ok && r.changed).toBe(true);
    if (!r.ok) return;
    expect(hashNode(r.root)).toBe(hashNode(root));
    expect(r.revision).toBe(revisionOf(r.root));
    expect(r.revision).not.toBe(hashNode(root));
    expect(r.inverse).toEqual({
      ops: [{ op: 'set', at: [], key: 'slot', value: slot(), where: 'params' }],
      base: r.revision,
      result: hashNode(root),
    });
    const back = applyPatch(r.root, r.inverse!);
    expect(back.ok && sameRevision(back.root, root)).toBe(true);
  });

  it('applyPatch: a `result` of the meaning hash alone is not already applied to a tree with remarks', () => {
    const root = doc([note('r')]);
    const plain = doc();
    const p = { ops: [{ op: 'set' as const, at: [], key: 'slot', value: slot() }], result: revisionOf(plain) };
    const r = applyPatch(root, p);
    expect(r.ok && r.changed).toBe(true);
    // and a `base` of the meaning hash alone is stale there
    const stale = applyPatch(root, { ops: [], base: hashNode(root) });
    expect(stale.ok).toBe(false);
    expect(applyPatch(root, { ops: [], base: revisionOf(root) }).ok).toBe(true);
  });

  it('set: a value equal by meaning, other in remarks, is no no-op', () => {
    const root = doc([note('a')]);
    const r = applyPatch(root, { ops: [{ op: 'set', at: [], key: 'slot', value: slot([note('b')]) }] });
    expect(r.ok && r.changed).toBe(true);
    // the same remarks: a no-op keeping the node
    const same = applyPatch(root, { ops: [{ op: 'set', at: [], key: 'slot', value: slot([note('a')]) }] });
    expect(same.ok && !same.changed && same.root === root).toBe(true);
  });

  it('replace: a node equal by meaning, other in remarks, is no no-op', () => {
    const root = doc();
    const next: Node = { kind: 'item', id: 'a', params: { v: 1 }, remarks: [note('r')] };
    const r = applyPatch(root, { ops: [{ op: 'replace', at: ['a'], node: next }] });
    expect(r.ok && r.changed).toBe(true);
    if (r.ok) expect(revisionOf(r.root.children![0])).toBe(revisionOf(next));
    // the node stays itself: its remarks set, nothing made (Changes.remarks only)
    if (r.ok)
      expect(r.changes).toEqual({
        made: [],
        params: [],
        children: [],
        removed: [],
        moved: [],
        remarks: [{ at: ['a'] }],
      });
    // with remarks below it too: a slot's node and an anonymous child
    const deep: Node = { kind: 'item', id: 'a', params: { v: slot() }, children: [{ kind: 'x' }] };
    const deeper: Node = { ...deep, params: { v: slot([note('s')]) }, children: [{ kind: 'x', remarks: [note('c')] }] };
    const r2 = applyPatch({ kind: 'doc', children: [deep] }, { ops: [{ op: 'replace', at: ['a'], node: deeper }] });
    expect(r2.ok && r2.changes).toEqual({
      made: [],
      params: [],
      children: [],
      removed: [],
      moved: [],
      remarks: [
        { at: ['a'], path: ['params', 'v'] },
        { at: ['a'], path: ['children', 0] },
      ],
    });
    if (r2.ok) {
      expect(r2.revision).toBe(revisionOf({ kind: 'doc', children: [deeper] }));
      const back = applyPatch(r2.root, r2.inverse!);
      expect(back.ok && back.revision).toBe(revisionOf({ kind: 'doc', children: [deep] }));
    }
    const same = applyPatch(r.ok ? r.root : root, { ops: [{ op: 'replace', at: ['a'], node: { ...next } }] });
    expect(same.ok && !same.changed).toBe(true);
  });

  it('diff: a subtree or a value equal by meaning, other in remarks, is not skipped', () => {
    const a = doc();
    for (const b of [doc([note('r')]), doc(undefined, { kind: 'item', id: 'a', params: { v: slot([note('r')]) } })]) {
      const p = diff(a, b);
      expect(p.base).toBe(revisionOf(a));
      expect(p.result).toBe(revisionOf(b));
      expect(p.ops.length).toBeGreaterThan(0);
      const r = applyPatch(a, p, { maxOps: Number.POSITIVE_INFINITY });
      expect(r.ok && r.revision).toBe(revisionOf(b));
    }
    expect(diff(doc([note('r')]), doc([note('r')])).ops).toEqual([]);
  });

  it('merge3: equal changes collapse only when equal in remarks too', () => {
    const base = doc();
    const ours = doc([note('a')]);
    const same = merge3(base, ours, doc([note('a')]));
    expect(same.ok && sameRevision(same.root, ours)).toBe(true);
    const other = merge3(base, ours, doc([note('b')]));
    expect(other.ok).toBe(false);
    if (!other.ok) expect(other.conflicts.map((c) => c.kind)).toEqual(['remark']);
    // a replace both sides made, and an insert both made, other in remarks
    const withItem = (n: Node): Node => ({ ...base, children: [n, base.children![1]] });
    const item = (r?: Remark[]): Node => ({ kind: 'other', id: 'a', ...(r ? { remarks: r } : {}) });
    const replaced = merge3(base, withItem(item([note('a')])), withItem(item([note('b')])));
    expect(replaced.ok).toBe(false);
    if (!replaced.ok) expect(replaced.conflicts.map((c) => c.kind)).toEqual(['replace']);
    const added = (r?: Remark[]): Node => ({
      ...base,
      children: [...base.children!, { kind: 'item', id: 'c', ...(r ? { remarks: r } : {}) }],
    });
    const inserted = merge3(base, added([note('a')]), added([note('b')]));
    expect(inserted.ok).toBe(false);
    if (!inserted.ok) expect(inserted.conflicts.map((c) => c.kind)).toEqual(['insert']);
    const insertedAlike = merge3(base, added([note('a')]), added([note('a')]));
    expect(insertedAlike.ok).toBe(true);
  });
});

// the remark op: diff emits it, merge keys it, the patch tree carries it; the laws over trees with remarks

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

const Anchors: Remark['at'][] = ['head', 'tail', { key: 'label' }, { key: 'c', where: 'custom' }, { arg: 0 }];

function randomRemarks(r: () => number): Remark[] | undefined {
  if (r() < 0.5) return undefined;
  const pick = <T>(xs: readonly T[]) => xs[Math.floor(r() * xs.length)];
  return Array.from({ length: 1 + Math.floor(r() * 2) }, () =>
    r() < 0.7
      ? { type: 'comment', text: pick(['a', 'b', 'two\nlines']), at: pick(Anchors) }
      : { type: 'editor', data: { fold: r() < 0.5 }, at: pick(Anchors) },
  );
}

/** A random tree with remarks anywhere: on nodes, on a slot's node and on a data form in a param. */
function randomTree(r: () => number): Node {
  const rem = (n: Node): Node => {
    const remarks = randomRemarks(r);
    return remarks ? { ...n, remarks } : n;
  };
  const kids = (depth: number): Node[] =>
    ['a', 'b', 'c', 'd']
      .filter(() => r() < 0.5)
      .map((id) =>
        rem({
          kind: depth < 2 && r() < 0.5 ? 'box' : 'leaf',
          id,
          params: {
            label: r() < 0.5 ? 'x' : 'y',
            ...(r() < 0.4 ? { slot: rem({ kind: 'track', params: { n: 1 } }) } : {}),
            ...(r() < 0.4 ? { sel: { kind: 'and', args: [rem({ kind: 'q', args: [1] }), 2] } } : {}),
          },
          ...(depth < 2 && r() < 0.5 ? { children: kids(depth + 1) } : {}),
        }),
      );
  return rem({ kind: 'doc', children: kids(0) });
}

/** The same tree with some remark lists changed, and now and then a param. */
function mutate(r: () => number, n: Node, depth = 0): Node {
  const remarks = r() < 0.3 ? randomRemarks(r) : n.remarks;
  const { remarks: _, ...bare } = n;
  const params = bare.params && r() < 0.3 ? { ...bare.params, label: 'z' } : bare.params;
  const slot = params?.slot as Node | undefined;
  const p2 =
    params && slot && r() < 0.3
      ? { ...params, slot: { ...slot, remarks: randomRemarks(r) ?? [comment('s')] } }
      : params;
  const out: Node = {
    ...bare,
    ...(p2 ? { params: p2 } : {}),
    ...(bare.children ? { children: bare.children.map((c) => mutate(r, c, depth + 1)) } : {}),
  };
  return remarks ? { ...out, remarks } : out;
}
const comment = (text: string): Remark => ({ type: 'comment', text, at: 'head' });

describe('repr/patch: the remark op through diff and merge', () => {
  it('diff emits remark ops for a node, a slot and a data form in args; the patch tree carries them', () => {
    const a: Node = {
      kind: 'doc',
      params: { s: slot() },
      children: [{ kind: 'and', id: 'f', params: { q: { kind: 'q', args: [{ kind: 'r' }] } } }],
    };
    const b: Node = {
      kind: 'doc',
      params: { s: slot([comment('s')]) },
      remarks: [comment('root')],
      children: [
        { kind: 'and', id: 'f', params: { q: { kind: 'q', args: [{ kind: 'r', remarks: [comment('arg')] }] } } },
      ],
    };
    const p = diff(a, b);
    expect(p.ops).toEqual([
      { op: 'remark', at: [], remarks: [comment('root')] },
      { op: 'remark', at: [], path: ['params', 's'], remarks: [comment('s')] },
      { op: 'remark', at: ['f'], path: ['params', 'q', 'args', 0], remarks: [comment('arg')] },
    ]);
    const r = applyPatch(a, p);
    expect(r.ok && r.revision).toBe(revisionOf(b));
    if (r.ok)
      expect(r.changes.remarks).toEqual([
        { at: [] },
        { at: [], path: ['params', 's'] },
        { at: ['f'], path: ['params', 'q', 'args', 0] },
      ]);
    // through the patch tree and back
    const read = patchFromNode(patchToNode(p));
    expect(read.issues).toEqual([]);
    expect(read.patch).toEqual(p);
    const json = JsonCodec.decode(JsonCodec.encode(patchToNode(p)));
    expect(patchFromNode(json.node!).patch).toEqual(p);
    // a malformed one, refused at its path
    const bad = patchFromNode({
      kind: 'patch',
      children: [{ kind: 'remark', params: { at: '/a', remarks: [{ type: 1 }] } }],
    });
    expect(bad.issues.map((i) => [i.code, i.path])).toEqual([
      ['repr.patch.op', ['children', 0, 'params', 'remarks', 0]],
    ]);
  });

  it('merge3: a remark list is one key: equal lists once, two different ones conflict, both ways round', () => {
    const base: Node = { kind: 'doc', params: { s: slot() }, children: [{ kind: 'item', id: 'a' }] };
    const on = (r: Remark[], where: 'node' | 'slot'): Node =>
      where === 'node'
        ? { ...base, children: [{ kind: 'item', id: 'a', remarks: r }] }
        : { ...base, params: { s: slot(r) } };
    for (const where of ['node', 'slot'] as const) {
      const x = on([comment('x')], where);
      const y = on([comment('y')], where);
      for (const [o, t] of [
        [x, y],
        [y, x],
      ]) {
        const m = merge3(base, o, t);
        expect(m.ok).toBe(false);
        if (m.ok) continue;
        expect(m.conflicts.map((c) => [c.kind, c.at, c.ours.length, c.theirs.length])).toEqual([
          ['remark', where === 'node' ? ['a'] : [], 1, 1],
        ]);
        expect(sameRevision(m.partial, o)).toBe(true);
      }
      const same = merge3(base, x, on([comment('x')], where));
      expect(same.ok && sameRevision(same.root, x)).toBe(true);
    }
    // a remark inside a value and a set of that value: a remark conflict, both ways round
    const remarked = on([comment('x')], 'slot');
    const set: Node = { ...base, params: { s: { kind: 'track', params: { n: 2 } } } };
    for (const [o, t] of [
      [remarked, set],
      [set, remarked],
    ]) {
      const m = merge3(base, o, t);
      expect(m.ok ? [] : m.conflicts.map((c) => c.kind)).toEqual(['remark']);
    }
    // a remark on a node the other side removed: a remove conflict
    const removed: Node = { ...base, children: [] };
    const m = merge3(base, on([comment('x')], 'node'), removed);
    expect(m.ok ? [] : m.conflicts.map((c) => c.kind)).toEqual(['remove']);
    // remarks on different nodes both apply
    const both = merge3(base, on([comment('n')], 'node'), on([comment('s')], 'slot'));
    expect(both.ok && hashRemarks(both.root)).toBe(
      hashRemarks({
        ...base,
        params: { s: slot([comment('s')]) },
        children: [{ kind: 'item', id: 'a', remarks: [comment('n')] }],
      }),
    );
  });

  it('the laws of diff over trees with remarks (seeded)', () => {
    const r = rng(17);
    for (let i = 0; i < 150; i++) {
      const a = randomTree(r);
      const b = r() < 0.5 ? mutate(r, a) : randomTree(r);
      expect(diff(a, a).ops).toEqual([]);
      const p = diff(a, b);
      const res = applyPatch(a, p, { maxOps: Number.POSITIVE_INFINITY });
      expect(res.ok && res.revision, `case ${i}`).toBe(revisionOf(b));
      if (!res.ok || !res.inverse) continue;
      const back = applyPatch(res.root, res.inverse, { ...res.inverseNeeds, maxOps: Number.POSITIVE_INFINITY });
      expect(back.ok && back.revision, `case ${i}`).toBe(revisionOf(a));
    }
  });

  it('the laws of merge over trees with remarks (seeded): (b, x, b) and (b, x, x) are x, (b, b, y) is y', () => {
    const r = rng(23);
    let conflicts = 0;
    for (let i = 0; i < 150; i++) {
      const b = randomTree(r);
      const x = mutate(r, b);
      const y = mutate(r, b);
      for (const m of [merge3(b, x, b), merge3(b, x, x)])
        expect(m.ok && revisionOf(m.root), `case ${i}`).toBe(revisionOf(x));
      const m = merge3(b, b, y);
      expect(m.ok && revisionOf(m.root), `case ${i}`).toBe(revisionOf(y));
      // symmetry: conflicts both ways or neither, and the same root when clean
      const xy = merge3(b, x, y);
      const yx = merge3(b, y, x);
      expect(xy.ok, `case ${i}`).toBe(yx.ok);
      if (xy.ok && yx.ok) expect(revisionOf(xy.root), `case ${i}`).toBe(revisionOf(yx.root));
      else conflicts++;
    }
    expect(conflicts).toBeGreaterThan(0);
  });
});

describe('repr/patch: remarks inside a remark’s data', () => {
  it('a remark op changing them is a change, diff finds it, the inverse undoes it', () => {
    const withData = (text: string): Node => ({
      kind: 'doc',
      children: [
        {
          kind: 'item',
          id: 'b',
          remarks: [{ type: 'ed', at: 'head', data: { n: { kind: 'q', remarks: [comment(text)] } } }],
        },
      ],
    });
    const a = withData('i');
    const b = withData('j');
    const r = applyPatch(a, { ops: [{ op: 'remark', at: ['b'], remarks: b.children![0].remarks! }] });
    expect(r.ok && r.changed).toBe(true);
    if (!r.ok) return;
    expect(r.revision).toBe(revisionOf(b));
    expect(r.changes.remarks).toEqual([{ at: ['b'] }]);
    const back = applyPatch(r.root, r.inverse!);
    expect(back.ok && back.revision).toBe(revisionOf(a));
    expect(diff(a, b).ops).toEqual([{ op: 'remark', at: ['b'], remarks: b.children![0].remarks }]);
  });
});

describe('repr/patch: remarks on children without ids', () => {
  const anon = (x?: Remark[], y?: Remark[]): Node => ({
    kind: 'doc',
    children: [
      {
        kind: 'g',
        id: 'g',
        children: [
          { kind: 'x', ...(x ? { remarks: x } : {}) },
          { kind: 'y', ...(y ? { remarks: y } : {}) },
        ],
      },
    ],
  });

  it('diff emits a remark op at the parent with the child’s path, not a replace; apply and inverse', () => {
    const a = anon();
    const b = anon([comment('c')]);
    const p = diff(a, b);
    expect(p.ops).toEqual([{ op: 'remark', at: ['g'], path: ['children', 0], remarks: [comment('c')] }]);
    const r = applyPatch(a, p);
    expect(r.ok && r.revision).toBe(revisionOf(b));
    if (!r.ok) return;
    expect(r.changes).toEqual({
      made: [],
      params: [],
      children: [],
      removed: [],
      moved: [],
      remarks: [{ at: ['g'], path: ['children', 0] }],
    });
    const back = applyPatch(r.root, r.inverse!);
    expect(back.ok && back.revision).toBe(revisionOf(a));
    // a child with an id is reached by its address, never by a path
    const named: Node = { kind: 'doc', children: [{ kind: 'g', id: 'g', children: [{ kind: 'x', id: 'x' }] }] };
    const refused = applyPatch(named, {
      ops: [{ op: 'remark', at: ['g'], path: ['children', 0], remarks: [comment('c')] }],
    });
    expect(!refused.ok && refused.issues.map((i) => i.code)).toEqual(['repr.patch.op']);
  });

  it('merge3 of two comment edits on two such children: no conflict, both kept', () => {
    const base = anon();
    for (const [x, y] of [
      [anon([comment('x')]), anon(undefined, [comment('y')])],
      [anon(undefined, [comment('y')]), anon([comment('x')])],
    ]) {
      const m = merge3(base, x, y);
      expect(m.ok && revisionOf(m.root)).toBe(revisionOf(anon([comment('x')], [comment('y')])));
    }
  });
});

describe('repr/patch: Changes.remarks and a key set after', () => {
  it('a remark op into a key, then a set of that key: the key in params, no remark change', () => {
    const root = doc();
    const r = applyPatch(root, {
      ops: [
        { op: 'remark', at: [], path: ['params', 'slot'], remarks: [comment('s')] },
        { op: 'set', at: [], key: 'slot', value: { kind: 'track', params: { n: 2 }, remarks: [comment('s')] } },
      ],
    });
    expect(r.ok && r.changes).toEqual({
      made: [],
      params: [{ at: [], keys: ['slot'], where: 'params' }],
      children: [],
      removed: [],
      moved: [],
    });
  });
});

describe('repr/patch: remarks hold no refs', () => {
  const nowhere = address('/nowhere');
  const remarks: Remark[] = [{ type: 'ed', at: 'head', data: { x: nowhere } }];
  const stored = patchToNode({ ops: [{ op: 'remark', at: ['a'], remarks }] });

  it('neither a node’s remarks nor a stored remark op’s, in an untyped place, without a language', () => {
    const t: Node = {
      kind: 'doc',
      custom: { story: stored, n: { kind: 'q', remarks } },
      children: [{ kind: 'box', id: 'a', remarks }],
    };
    expect(refIndexOf(t, undefined).dangling()).toEqual([]);
    // a real ref beside them still is one
    const withRef: Node = { ...t, custom: { ...t.custom, see: nowhere } };
    expect(
      refIndexOf(withRef, undefined)
        .dangling()
        .map((s) => s.path),
    ).toEqual([['custom', 'see']]);
  });

  it('nor with a language: a stored remark op in an `any` param and in a stored-patch slot', () => {
    const t: Node = {
      kind: 'doc',
      children: [{ kind: 'box', id: 'a', params: { extra: { story: stored }, step: stored } }],
    };
    expect(refIndexOf(t, PC, { languages: pcLanguages }).dangling()).toEqual([]);
  });
});

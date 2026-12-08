/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

// Remarks through patches (_spec/README.md "Patches", "Merge"): what decides "no change" compares revisions (both
// hashes), so a remark-only difference is a change at each place: `applyPatch`'s `changed` and its `base`/`result`
// checks, `set`'s and `replace`'s no-op tests, `diff`'s skips, `merge3`'s equal-change collapse.

import { describe, expect, it } from 'vitest';
import { applyPatch, diff, merge3 } from '../../patch.js';
import { hashNode, type Node, type Remark, revisionOf, sameRevision } from '../../tree/index.js';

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
    if (r.ok) expect(r.root.children![0]).toBe(next);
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
    if (!other.ok) expect(other.conflicts.map((c) => c.kind)).toEqual(['set']);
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

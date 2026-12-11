/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

// SpecModel's revisions name both hashes (repr's `revisionOf`): a remark-only edit is a commit, through a whole root,
// a patch, and a stale patch rebased; a patch made before it is stale.

import { type Patch } from '@molstar/core/repr/patch';
import { hashNode, type Node, type Remark, revisionOf } from '@molstar/core/repr/tree';
import { describe, expect, it } from 'vitest';
import { viewerConfig } from '../config.js';
import { SpecModel } from '../models/spec.js';
import { proteinOnGene } from './fixture.js';

const note = (text: string): Remark => ({ type: 'comment', text, at: 'head' });
const remark = (text: string, base?: string): Patch => ({
  ...(base ? { base } : {}),
  ops: [{ op: 'remark', at: ['views'], remarks: [note(text)] }],
});
const withRemark = (root: Node, text: string): Node => ({ ...root, remarks: [note(text)] });

describe('SpecModel: a remark-only edit is a revision', () => {
  it('a whole root that differs in remarks alone is one commit, its revision both hashes', () => {
    const spec = new SpecModel(proteinOnGene());
    const before = spec.revision.value;
    const next = withRemark(spec.root.value, 'a note');
    expect(spec.apply(next)).toBe(true);
    expect(spec.revision.value).toBe(revisionOf(next));
    expect(spec.revision.value).not.toBe(before);
    expect(hashNode(spec.root.value)).toBe(before);
    expect(spec.head.value.parents).toEqual([before]);
    // the same again: no change
    expect(spec.apply(withRemark(spec.root.value, 'a note'))).toBe(false);
  });

  it('a remark patch commits; one made against the revision before it is stale', () => {
    const spec = new SpecModel(proteinOnGene());
    const r0 = spec.revision.value;
    const r = spec.applyPatch(remark('views', r0));
    expect(r.ok && r.changed).toBe(true);
    expect(spec.revision.value).toBe(revisionOf(spec.root.value));
    const stale = spec.applyPatch(remark('again', r0));
    expect(!stale.ok && stale.issues.map((i) => i.code)).toEqual(['repr.patch.stale']);
    expect(spec.applyPatch(remark('again', spec.revision.value)).ok).toBe(true);
  });

  it('a stale remark patch rebased onto an edit of another key is a change, not dropped', () => {
    const spec = new SpecModel(proteinOnGene(), {}, viewerConfig({ edit: { rebaseStale: true } }));
    const base = spec.revision.value;
    spec.applyPatch({ ops: [{ op: 'set', at: [], key: 'title', value: 'meanwhile' }] });
    const r = spec.applyPatch(remark('late', base));
    expect(r.ok && r.rebased && r.changed).toBe(true);
    expect(spec.root.value.children!.find((c) => c.id === 'views')!.remarks).toEqual([note('late')]);
  });
});

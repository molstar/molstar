/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

// Adding a ref to a spec whose revision has remarks (repr's `revisionOf`): the patch is made against the revision,
// both hashes, so it applies after a remark-only edit and is stale before it.

import { applyPatch } from '@molstar/core/repr/patch';
import { hashNode, revisionOf } from '@molstar/core/repr/tree';
import { describe, expect, it } from 'vitest';
import { createSeqSpec } from '../builder.js';
import { SeqLanguage } from '../language.js';
import { addRefPatch } from '../refs.js';

describe('adding a ref to a spec with remarks', () => {
  it('is made against the revision: it applies after a remark-only edit, and is stale before it', () => {
    const b = createSeqSpec();
    b.data.sequence('s', { alphabet: 'dna', letters: 'ACGTACGT' });
    const plain = b.build();
    const edited = applyPatch(plain, {
      ops: [{ op: 'remark', at: ['data'], remarks: [{ type: 'comment', text: 'the data', at: 'head' }] }],
    });
    expect(edited.ok && edited.changed).toBe(true);
    if (!edited.ok) return;
    const root = edited.root;
    expect(hashNode(root)).toBe(hashNode(plain));
    const patch = addRefPatch(root, { id: 'start', to: '/data/s/(range :from 1 :to 4)' });
    expect(patch.base).toBe(revisionOf(root));
    const r = applyPatch(root, patch, { language: SeqLanguage });
    expect(r.ok).toBe(true);
    // made before the remark edit: stale
    const before = applyPatch(root, addRefPatch(plain, { id: 'start', to: '/data/s/(range :from 1 :to 4)' }));
    expect(!before.ok && before.issues.map((i) => i.code)).toEqual(['repr.patch.stale']);
  });
});

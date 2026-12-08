/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

// @module-tag heavy

import { itWithin } from '@molstar/test-harness/timing';
import { describe, expect } from 'vitest';
import { revisionOf } from '../../tree/index.js';
import type { Node } from '../../tree/index.js';
import { diff } from '../diff.js';

// The remarks' cost to a diff of trees that hold none (_spec/README.md "Identity", "Patches"): `diff` of two 10^5-node
// revisions, every hash computed (fresh objects), a key set in one leaf of 97 and a tenth of the groups reversed.
// Measured at the remarks' introduction, the best of 15 runs, three times: 393-397 ms before, 399-410 ms after (within
// 5 %). The bound guards a regression with room for a slower machine.

const BoundMs = 1000;

/** A root, groups of 999 leaves, 10^5 nodes in all; `edit`: a key changed in a leaf of 97, a tenth of groups reversed. */
function tree(n: number, edit: boolean): Node {
  const groups: Node[] = [];
  let count = 1;
  for (let g = 0; count < n; g++) {
    const children: Node[] = [];
    count++;
    for (let i = 0; i < 999 && count < n; i++, count++)
      children.push({
        kind: 'item',
        id: `n${i}`,
        params: {
          name: `residue ${i}`,
          index: edit && i % 97 === 0 ? -i : i,
          score: i / 7,
          on: i % 2 === 0,
          list: [i, 'a', { x: i }],
        },
      });
    if (edit && g % 10 === 0) children.reverse();
    groups.push({ kind: 'group', id: `g${g}`, children });
  }
  return { kind: 'doc', children: groups };
}

describe('repr/patch: diff at scale', () => {
  itWithin('diffs two 10^5-node revisions with no remark', (within) => {
    const a = tree(100_000, false);
    const b = tree(100_000, true);
    const p = within(BoundMs, () => diff(a, b));
    expect(p.ops.length).toBe(11_080);
    expect(p.ops.some((op) => op.op === 'remark')).toBe(false);
    expect(p.result).toBe(revisionOf(b));
  });
});

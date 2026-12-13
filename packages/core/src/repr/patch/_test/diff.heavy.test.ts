/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

// @module-tag heavy

import { itWithin } from '@molstar/test-harness/timing';
import { describe, expect } from 'vitest';
import { hashNode, revisionOf } from '../../tree/index.js';
import type { Node } from '../../tree/index.js';
import { diff } from '../diff.js';

// The remarks' cost to a diff of trees that hold none (_spec/README.md "Identity", patches.md "Patches"): `diff` of two
// 10^5-node revisions, every hash computed (fresh objects), a key set in one leaf of 97 and a tenth of the groups
// reversed. Measured at the remarks' introduction, the best of 15 runs, three times: 393-397 ms before, 399-410 ms
// after (within 5 %); again after the review's fixes (see the report). The bound guards a regression with room for a
// slower machine; the run also reports the diff against hashing both trees and against a pair with a few remarks, not
// asserted.

const BoundMs = 1000;

/** A root, groups of 999 leaves, 10^5 nodes in all; `edit`: a key changed in a leaf of 97, a tenth of groups reversed. */
function tree(n: number, edit: boolean, remarks = false): Node {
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
        ...(remarks && i % 100 === 0 ? { remarks: [{ type: 'comment', text: `${i}`, at: 'head' as const }] } : {}),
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
    // in the same run, reported, not asserted: the same diff against its remark-free floor (hashing both trees, the
    // meaning hash alone in a walk without remarks costs the same) and against a pair with remarks on 1 % of leaves
    const time = (f: () => unknown) => {
      let best = Number.POSITIVE_INFINITY;
      for (let i = 0; i < 5; i++) {
        const t0 = performance.now();
        f();
        best = Math.min(best, performance.now() - t0);
      }
      return best;
    };
    const plain = time(() => diff(tree(100_000, false), tree(100_000, true)));
    const hashing = time(() => [hashNode(tree(100_000, false)), hashNode(tree(100_000, true))]);
    const remarked = time(() => diff(tree(100_000, false, true), tree(100_000, true, true)));
    console.info(
      `diff of 10^5-node revisions: ${plain.toFixed(0)} ms; hashing both ${hashing.toFixed(0)} ms ` +
        `(diff/hash ${(plain / hashing).toFixed(2)}); with remarks on 1 % of leaves ${remarked.toFixed(0)} ms ` +
        `(${((remarked / plain - 1) * 100).toFixed(1)} %)`,
    );
    expect(p.ops.some((op) => op.op === 'remark')).toBe(false);
    expect(p.result).toBe(revisionOf(b));
  });
});

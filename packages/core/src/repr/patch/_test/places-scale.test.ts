/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

// What index ops cost under a wide parent of children without ids (_spec/patches.md "Patches", `diff(a, b)`, All or
// nothing): a diff of a parent of 10^4 such children, one inserted, one removed and one changed, is four ops, linear;
// an insert by index into a parent of 10^4 children, applied and inverted, costs what an insert after a sibling does.
// Quick without the clock, heavy with it (itWithin). Measured alone, the best of 15: the diff 28 ms at 10^4 and 109 ms
// at 4·10^4 children (fresh objects: hashing them dominates); an apply and its inverse 6-7 ms, index or after alike.
// Each bound is about 5x that. A diff of 10^5 such children with 1000 inserted: about 330 ms, hashing them dominating
// (each op's index read in O(log n), against a scan of the list per op: 6 ms less here).

import { isBounded, itWithin } from '@molstar/test-harness/timing';
import { describe, expect } from 'vitest';
import { applyPatch, diff, type Patch } from '../../patch.js';
import type { Node } from '../../tree/index.js';

const item = (n: number, id?: string): Node => ({ kind: 'item', ...(id ? { id } : {}), params: { n, name: `r${n}` } });
const bag = (children: Node[]): Node => ({ kind: 'doc', children: [{ kind: 'bag', id: 'g', children }] });
const items = (count: number, ids = false) =>
  Array.from({ length: count }, (_, i) => item(i, ids ? `i${i}` : undefined));

describe('repr/patch: index ops at scale', () => {
  itWithin('a diff of a parent of 10^4 children without ids, one inserted, one removed, one changed', (within) => {
    const a = bag(items(10_000));
    const kids = items(10_000);
    kids.splice(7000, 0, item(-1)); // inserted
    kids.splice(3000, 1); // removed
    kids[5000] = item(-2); // changed: a remove and an insert
    const b = bag(kids);
    const p = within(150, () => diff(bag(items(10_000)), bag(kids.map((c) => ({ ...c })))));
    expect(p.ops.length).toBe(4);
    expect(diff(a, b).ops.map((o) => o.op)).toEqual(['remove', 'remove', 'insert', 'insert']);
  });

  itWithin(
    'an insert by index into a parent of 10^4 children, applied and inverted, as one after a sibling',
    (within) => {
      const root = bag(items(10_000, true));
      const at = (patch: Patch) => () => {
        const r = applyPatch(root, patch);
        if (!r.ok || !r.inverse) throw new Error('refused');
        const back = applyPatch(r.root, r.inverse);
        if (!back.ok) throw new Error('the inverse refused');
        return back.root;
      };
      const node = item(-1, 'n');
      const index = at({ ops: [{ op: 'insert', parent: ['g'], place: { index: 5000 }, node }] });
      const after = at({ ops: [{ op: 'insert', parent: ['g'], place: { after: 'i4999' }, node }] });
      after(); // warm
      within(40, after);
      const back = within(40, index);
      expect(back.children![0].children!.length).toBe(10_000);
    },
  );

  itWithin('a diff of a parent of 10^5 children without ids, 1000 inserted: O(log n) an op', (within) => {
    // quick: 10^4 children and 100 inserts, no clock; heavy: the full shape, bounded
    const n = isBounded(within) ? 100_000 : 10_000;
    const every = 100;
    const a = items(n);
    const kids: Node[] = [];
    a.forEach((c, i) => {
      if (i % every === 0) kids.push(item(-1 - i));
      kids.push(c);
    });
    const p = within(1500, () => diff(bag(items(n)), bag(kids.map((c) => ({ ...c })))));
    expect(p.ops.length).toBe(n / every);
    const r = applyPatch(bag(a), p, { maxOps: Number.POSITIVE_INFINITY });
    expect(r.ok && r.root.children![0].children!.length).toBe(kids.length);
  });
});

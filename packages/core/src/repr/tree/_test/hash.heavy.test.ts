/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

// @module-tag heavy

import { itWithin } from '@molstar/test-harness/timing';
import { describe, expect } from 'vitest';
import { hashNode, type Node } from '../index.js';

// The atom objects' cost to a tree that holds none (_spec/README.md "Identity"): `hashNode` of a 10^5-node tree of the
// atoms before them (strings, numbers, booleans, null, bigints, a list and a record a node). Measured at their
// introduction, the best of 15 runs: 169 ms before, 170 ms after (within 2 %). The bound guards a regression with room
// for a slower machine.

const BoundMs = 400;

/** A root, groups of 999 leaves, 10^5 nodes in all; fresh objects each call, so no hash is cached. */
function tree(n: number): Node {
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
          index: i,
          score: i / 7,
          on: i % 2 === 0,
          none: null,
          big: BigInt(i),
          list: [i, 'a', { x: i }],
        },
      });
    groups.push({ kind: 'group', id: `g${g}`, children });
  }
  return { kind: 'doc', children: groups };
}

describe('repr/tree: hashNode at scale', () => {
  itWithin('hashes a 10^5-node tree with none of the atom objects', (within) => {
    const node = tree(100_000);
    const hash = within(BoundMs, () => hashNode(node));
    expect(hash).toMatch(/^[0-9a-f]{32}$/);
    expect(hashNode(tree(100_000))).toBe(hash);
  });
});

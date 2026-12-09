/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

// @module-tag heavy

import { itWithin } from '@molstar/test-harness/timing';
import { describe, expect } from 'vitest';
import { JsonCodec } from '../../codecs/json/index.js';
import { SexprCodec } from '../../codecs/sexpr/index.js';
import { hashNode, type Node } from '../../tree/index.js';

// The text readers' cost on a 10^5-node tree of word kinds (_spec/codecs.md "Codecs"): what the kind pattern and the
// data-form predicate cost a tree with neither a dotted namespace nor an operator. Measured when operator kinds came
// in, the best of 20 runs alternating with the parent: the S-expression read 390 ms both, the JSON read 188 ms both
// (within 1 %). The bounds guard a regression with room for a slower machine.

const SexprBoundMs = 900;
const JsonBoundMs = 450;

/** A root, groups of 999 leaves, 10^5 nodes in all (the hash's scale tree). */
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

describe('repr/codec: the text readers at scale', () => {
  const node = tree(100_000);
  const hash = hashNode(node);

  itWithin('reads a 10^5-node tree from its S-expression', (within) => {
    const text = SexprCodec.encode(node);
    const decoded = within(SexprBoundMs, () => SexprCodec.decode(text));
    expect(hashNode(decoded.node!)).toBe(hash);
  });

  itWithin('reads a 10^5-node tree from its JSON', (within) => {
    const text = JsonCodec.encode(node);
    const decoded = within(JsonBoundMs, () => JsonCodec.decode(text));
    expect(hashNode(decoded.node!)).toBe(hash);
  });
});

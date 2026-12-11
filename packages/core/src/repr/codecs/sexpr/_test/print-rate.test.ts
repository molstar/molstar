/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

// The S-expression printer's rate (_spec/codecs.md "Codecs", the printer's cost linear in its output): a column of 10^6
// float32 triples and 10^5 small nodes of seven float32s each, printed whole. Measured on the reference machine (an
// Apple M4, Node 26): 0.74 s and 0.45 s (7.2 s and 2.3 s before the layout measured widths once and `float32Text` left
// its string search). The bounds are those with room for a slower machine; the quick lane prints a hundredth, unbounded.

import { isBounded, itWithin } from '@molstar/test-harness/timing';
import { describe, expect } from 'vitest';
import { PCG } from '../../../../data/util/hash-functions.js';
import type { Node } from '../../../tree/index.js';
import { printSexpr } from '../print.js';

const Whole = { head: Number.POSITIVE_INFINITY };

function floats(rng: PCG, n: number): Float32Array {
  const a = new Float32Array(n);
  for (let i = 0; i < n; i++) a[i] = (rng.float() - 0.5) * 2000;
  return a;
}

/** `n` nodes of a seven-float column each (a position and a rotation), a hundred a group. */
function copies(rng: PCG, n: number): Node {
  const groups: Node[] = [];
  for (let g = 0; g < n; g += 100) {
    const children: Node[] = [];
    for (let i = g; i < Math.min(n, g + 100); i++)
      children.push({ kind: 'copy', id: `c${i}`, params: { at: floats(rng, 7) } });
    groups.push({ kind: 'group', id: `g${g}`, children });
  }
  return { kind: 'cell', id: 'cell', children: groups };
}

describe('repr/codecs/sexpr: the printer at its rate', () => {
  itWithin('a column of float32 triples', (within) => {
    const n = isBounded(within) ? 3_000_000 : 30_000;
    const node: Node = { kind: 'x', params: { c: floats(new PCG(1), n) } };
    const text = within(3000, () => printSexpr(node, Whole));
    expect(text.split(' ').length).toBeGreaterThan(n);
  });

  itWithin('small nodes of float32 columns', (within) => {
    const n = isBounded(within) ? 100_000 : 1_000;
    const tree = copies(new PCG(2), n);
    const text = within(2500, () => printSexpr(tree, Whole));
    expect(text.split('(copy ').length - 1).toBe(n);
  });
});

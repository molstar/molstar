/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

// A seeded spec for the S-expression reader's rate (sexpr-read.heavy.test.ts, and a profile of the reader): a root,
// groups of 100 nodes, 10^5 nodes in all, three params a node: a symbol (one of 64 names), a quantity (a number of
// up to three decimals and one of 8 units) and a string (a label with a space, quoted). Printed in the `typed`
// dialect it is 6.84 MB; the `strings` dialect reads the same text, its words as strings.

import { PCG } from '../../../data/util/hash-functions.js';
import { printSexpr } from '../../codecs/sexpr/index.js';
import { type Node, quantity, sym } from '../../tree/index.js';

/** The spec's seed. */
export const SpecSeed = 0x7e57;

const Names = Array.from({ length: 64 }, (_, i) => `comp-${i.toString(36)}`);
const Units = ['uM', 'nM', 'mM', 'nm', 'um', 'A', 'kT', 'eV'];

/** The spec's tree: `n` nodes, from `seed`. */
export function specTree(n = 100_000, seed = SpecSeed): Node {
  const rng = new PCG(seed);
  const groups: Node[] = [];
  let count = 1;
  for (let g = 0; count < n; g++) {
    const children: Node[] = [];
    count++;
    for (let i = 0; i < 99 && count < n; i++, count++) {
      children.push({
        kind: 'item',
        id: `e${g}-${i}`,
        params: {
          at: sym(Names[rng.int() % Names.length]),
          amount: quantity((rng.int() % 100_000) / 1000, Units[rng.int() % Units.length]),
          label: `protein ${rng.int() % 10_000}`,
        },
      });
    }
    groups.push({ kind: 'group', id: `g${g}`, params: { at: sym(Names[g % Names.length]) }, children });
  }
  return { kind: 'spec', children: groups };
}

/** The spec's text: the tree printed in the `typed` dialect. */
export function specText(n = 100_000, seed = SpecSeed): string {
  return printSexpr(specTree(n, seed), { atoms: 'typed' });
}

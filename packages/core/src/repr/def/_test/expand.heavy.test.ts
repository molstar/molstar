/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

// @module-tag heavy

// Expansion at scale (_spec/definitions.md "Expansion"): 1,000 uses of 10 defs of 100 nodes each (a ceiling: realistic
// is tens of uses), linear in the distinct instances, never in the placed nodes; with a cache, an edit of an inner def
// of a chain rebuilds only the instances of the uses that reach it, and a one-key override edit rebuilds one instance,
// the written tree walked once. The quick representative is expand.test.ts's.

import { itWithin, ratioWithin } from '@molstar/test-harness/timing';
import { describe, expect } from 'vitest';
import { doc, hole, Lab, n, Pairs, pairs, set, use } from '../../schema/_test/defs-fixtures.js';
import { normalize } from '../../schema/index.js';
import { type Node, resolveAddress, type Value } from '../../tree/index.js';
import { expand, expandCache } from '../index.js';

const op = (kind: string, params: Record<string, Value>) => n(kind, undefined, params);

/** A def of 100 nodes: a root, 9 groups of 10 leaves, one with a hole (`s`); d1 a chain over d0. */
function def(i: number, color = 'red'): Node {
  if (i === 1)
    return n(
      'def',
      'd1',
      { params: { s: { type: 'number', min: 0, default: 1 } } },
      use('r', 'd0', { with: { s: hole('s') } }),
    );
  const groups: Node[] = [];
  for (let g = 0; g < 9; g++) {
    const leaves: Node[] = [];
    for (let l = 0; l < 10; l++) leaves.push(n('leaf', `l${l}`, { radius: g === 0 && l === 0 ? hole('s') : l }));
    groups.push(n('group', `g${g}`, undefined, ...leaves));
  }
  return n(
    'def',
    `d${i}`,
    { params: { s: { type: 'number', min: 0, default: 1 } } },
    n('group', 'r', { color }, ...groups),
  );
}

/** `uses` uses of 10 defs with `args` arguments: 10 × `args` distinct instances; one use (`u7`) with an override `v`. */
function tree(uses: number, args: number, d0 = def(0), v = 1): Node {
  const defs = [d0, def(1)];
  for (let i = 2; i < 10; i++) defs.push(def(i));
  const hosts: Node[] = [];
  for (let u = 0; u < uses; u++) {
    const s = Math.floor(u / 10) % args;
    hosts.push(
      use(`u${u}`, `d${u % 10}`, {
        with: { s },
        ...(u === 7 ? { set: set(op('set', { at: './g1', key: 'color', value: `c${v}` })) } : {}),
      }),
    );
  }
  return normalize(Lab, doc(defs, n('group', 'host', undefined, ...hosts)));
}

const at = (root: Node, u: number) => resolveAddress(root, ['host', `u${u}`])!;

/** `k` defs, each body two uses of the one before (2^k placed leaves, about 4k distinct nodes); the last used, or inserted. */
function doubling(k: number, inserted: boolean): Node {
  const defs = [n('def', 'd0', undefined, n('group', 'r', undefined, n('leaf', 'a', { radius: 1 })))];
  for (let i = 1; i < k; i++)
    defs.push(n('def', `d${i}`, undefined, n('group', 'r', undefined, use('p', `d${i - 1}`), use('q', `d${i - 1}`))));
  const last = use('w', `d${k - 1}`);
  const u = inserted ? use('u', 'd0', { set: set(op('insert', { parent: '.', last: true, node: last })) }) : last;
  return normalize(Lab, doc(defs, n('group', 'host', undefined, u)));
}

describe('repr/def: expand at scale', () => {
  // A walk of a shared instance at every place (its refs judged: 2.1 s; an inserted node's height measured by the patch
  // work: 0.32 s, at 2^24 placed nodes); by object, each once, under a millisecond.
  itWithin('costs the distinct nodes of a doubling of uses: 2^24 placed, used or inserted by an override', (within) => {
    for (const inserted of [false, true]) {
      const t = doubling(24, inserted);
      const e = within(30, () => expand(Lab, t, { maxNesting: 64, maxNodes: 2 ** 30 }));
      expect(e.issues).toEqual([]);
      expect(e.nodes).toBeGreaterThan(2 ** 24);
    }
  });

  /** `k` defs, each passing its argument doubled (`[x x]`) to the one before: a value of 2^k places, k + 1 objects. */
  function doubledArgs(k: number, x: Value): Node {
    const P = { x: { type: 'any' } };
    const defs: Node[] = [n('def', 'd0', { params: P }, n('group', 'r', { any: hole('x') }))];
    for (let i = 1; i <= k; i++)
      defs.push(
        n(
          'def',
          `d${i}`,
          { params: P },
          n('group', 'r', undefined, use('a', `d${i - 1}`, { with: { x: [hole('x'), hole('x')] } })),
        ),
      );
    return normalize(Lab, doc(defs, n('group', 'host', undefined, use('u', `d${k}`, { with: { x } }))));
  }

  // A doubled argument read at every place (its key hashed, its uses placed, its size counted by the skeleton, its refs
  // judged): k = 16, 20, 24 for a number 44, 474, 7,536 ms; for a node 92, 1,444 ms, then out of memory hashing the key.
  // Each read once an object: about a millisecond, and a node argument past the bound refused before its key is read.
  itWithin('costs the distinct objects of a doubled argument: 2^24 places of a number, of a node refused', (within) => {
    const [ones, groups] = [doubledArgs(24, 1), doubledArgs(24, n('group', 'g'))];
    const numbers = within(30, () => expand(Lab, ones, { maxNesting: 64, maxNodes: 2 ** 30 }));
    expect(numbers.issues).toEqual([]);
    const nodes = within(30, () => expand(Lab, groups, { maxNesting: 64 }));
    expect(nodes.issues.map((i) => i.code)).toEqual(['repr.def.nodes']);
  });

  // A doubled node argument normalized and sized in node slots at every place it lands (the filled body normalized; the
  // skeleton of the inner use's arguments): k = 20, 5.4 s for the skeleton alone, out of memory for normalization. Each
  // read once an object: a few milliseconds.
  itWithin('costs the distinct objects of a doubled node argument in node slots: 2^20 places', (within) => {
    const t = pairs(20);
    const e = within(50, () => expand(Pairs, t, { maxNesting: 64 }));
    expect(e.issues).toEqual([]);
  });

  // Measured (best of 15): 1,000 uses as 100 instances 4.1 ms, as 1,000 instances 27 ms (about 25 us an instance of 100
  // nodes, under 2 us a use); with a cache, an unchanged tree 1.6 ms. The bounds leave room for a slower machine.
  itWithin('expands 1,000 uses of 10 defs of 100 nodes, linear in the distinct instances', (within) => {
    const shared = tree(1000, 10);
    const distinct = tree(1000, 100);
    expect(within(60, () => expand(Lab, shared)).issues).toEqual([]);
    const e = within(150, () => expand(Lab, distinct));
    expect(e.issues).toEqual([]);
    expect(e.nodes).toBeGreaterThan(100_000);
    // twice the distinct instances: at most about twice the time (a use's own cost is constant)
    ratioWithin(
      within,
      2.5,
      () => expand(Lab, tree(1000, 20)),
      () => expand(Lab, tree(1000, 40)),
    );
    ratioWithin(
      within,
      2.5,
      () => expand(Lab, tree(1000, 40)),
      () => expand(Lab, tree(1000, 80)),
    );
  });

  itWithin('rebuilds only the instances of the uses an inner def of a chain reaches', (within) => {
    const cache = expandCache();
    const before = expand(Lab, tree(1000, 10), { cache }).root!;
    const edited = tree(1000, 10, def(0, 'blue'));
    const after = within(150, () => expand(Lab, edited, { cache })).root!;
    let rebuilt = 0;
    for (let u = 0; u < 1000; u++) {
      const reached = u % 10 === 0 || u % 10 === 1;
      expect(at(after, u).children === at(before, u).children, `u${u}`).toBe(!reached);
      if (at(after, u).children !== at(before, u).children) rebuilt++;
    }
    expect(rebuilt).toBe(200);
    expect(at(after, 1).params?.color).toBe('blue');
  });

  itWithin('rebuilds one instance on a one-key override edit, the written tree walked once', (within) => {
    const cache = expandCache();
    const before = expand(Lab, tree(1000, 10), { cache }).root!;
    const edited = tree(1000, 10, def(0), 2);
    const after = within(60, () => expand(Lab, edited, { cache })).root!;
    const changed = [];
    for (let u = 0; u < 1000; u++) if (at(after, u).children !== at(before, u).children) changed.push(u);
    expect(changed).toEqual([7]);
    // the cached call against a fresh one: what it spares is the build
    const fresh = tree(1000, 10, def(0), 3);
    ratioWithin(
      within,
      0.5,
      () => expand(Lab, fresh),
      () => expand(Lab, edited, { cache }),
    );
  });
});

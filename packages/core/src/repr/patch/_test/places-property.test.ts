/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

// Index ops under parents of children without ids (_spec/patches.md "Patches", The index place and `child`), a seeded
// property: random patches of inserts, removes, moves and remarks by index across two parents, against an oracle that
// edits the lists by hand (no code shared with the patch work). The result is the oracle's tree, its net
// `madeChildren` and `removedChildren` are the oracle's by lineage, and the inverse gives the root back (its own
// inverse the result again). A quick representative and a medium sweep of 100× its seeds.

import { describe, expect, it } from 'vitest';
import { applyPatch, type ChildPlace, type Op } from '../../patch.js';
import { type Node, type Remark, revisionOf } from '../../tree/index.js';

function random(seed: number) {
  return () => {
    seed = (seed + 0x6d2b79f5) | 0;
    let t = Math.imul(seed ^ (seed >>> 15), 1 | seed);
    t = (t + Math.imul(t ^ (t >>> 7), 61 | t)) ^ t;
    return ((t ^ (t >>> 14)) >>> 0) / 4294967296;
  };
}

/** A child as the oracle tracks it: its node now, and where it was in the old root (none when the patch made it). */
interface Kid {
  node: Node;
  was?: { bag: string; index: number };
}

const Bags = ['g', 'h'];

function run(seed: number) {
  const next = random(seed);
  const int = (n: number) => Math.floor(next() * n);
  let serial = 0;
  let ids = 0;
  const make = (): Node => {
    const n = { kind: 'item', custom: { n: serial++ } } as Node;
    // now and then an id, never one a sibling has (fresh)
    return next() < 0.2 ? { ...n, id: `i${ids++}` } : next() < 0.15 ? item(serial - 1) : n;
  };
  // equal siblings now and then: one meaning at two indices
  const item = (n: number): Node => ({ kind: 'item', custom: { n: n % 3 } });
  const lists: Record<string, Kid[]> = {};
  for (const b of Bags) {
    const count = int(5);
    lists[b] = [];
    for (let i = 0; i < count; i++) lists[b].push({ node: make(), was: { bag: b, index: i } });
  }
  const build = () => ({
    kind: 'doc',
    children: Bags.map((b) => ({
      kind: 'bag',
      id: b,
      ...(lists[b].length ? { children: lists[b].map((k) => k.node) } : {}),
    })),
  });
  const root = build();
  // the bags as the old root has them, for a parent emptied and filled again
  const ops: Op[] = [];
  const count = 1 + int(6);
  for (let n = 0; n < count; n++) {
    const b = Bags[int(2)];
    const list = lists[b];
    const r = next();
    if (r < 0.3 || !list.length) {
      const index = int(list.length + 1);
      const node = make();
      ops.push({ op: 'insert', parent: [b], place: { index }, node });
      list.splice(index, 0, { node });
    } else if (r < 0.55) {
      const child = int(list.length);
      ops.push({ op: 'remove', at: [b], child });
      list.splice(child, 1);
    } else if (r < 0.85) {
      const child = int(list.length);
      const to = Bags[int(2)];
      const [k] = list.splice(child, 1);
      const index = int(lists[to].length + 1);
      if (k.node.id !== undefined && lists[to].some((x) => x.node.id === k.node.id)) {
        list.splice(child, 0, k);
        continue;
      }
      ops.push({ op: 'move', at: [b], child, parent: [to], place: { index } });
      lists[to].splice(index, 0, k);
    } else {
      const child = int(list.length);
      const k = list[child];
      if (k.node.id !== undefined) continue;
      const remarks: Remark[] = next() < 0.3 ? [] : [{ type: 'comment', text: `r${n}`, at: 'head' }];
      ops.push({ op: 'remark', at: [b], path: ['children', child], remarks });
      const { remarks: _, ...bare } = k.node;
      k.node = remarks.length ? { ...bare, remarks } : bare;
    }
  }
  const expected = build();
  // net by lineage: a child of the old root not under its old parent now is removed there; one made by the patch or
  // moved in from another parent is made here (ids aside: those are `made` and `removed` by address)
  const made: ChildPlace[] = [];
  const kept = new Set<string>();
  for (const b of Bags)
    lists[b].forEach((k, index) => {
      if (k.was && k.was.bag === b) kept.add(`${b}/${k.was.index}`);
      if (k.node.id === undefined && (!k.was || k.was.bag !== b)) made.push({ at: [b], index });
    });
  const removed: ChildPlace[] = [];
  for (const b of Bags)
    (root.children.find((c) => c.id === b)!.children ?? []).forEach((c, index) => {
      if (c.id === undefined && !kept.has(`${b}/${index}`)) removed.push({ at: [b], index });
    });
  return { root, ops, expected, made, removed };
}

function check(seeds: number) {
  for (let seed = 1; seed <= seeds; seed++) {
    const { root, ops, expected, made, removed } = run(seed);
    const r = applyPatch(root, { ops });
    if (!r.ok) throw new Error(`seed ${seed}: refused ${r.issues.map((i) => i.code).join()}`);
    expect(revisionOf(r.root), `seed ${seed}: the oracle's tree`).toBe(revisionOf(expected));
    if (!r.changed) continue;
    expect(r.changes.madeChildren ?? [], `seed ${seed}: madeChildren`).toEqual(made);
    // removed children come by place in the old root: their parents' addresses, then the indices
    expect(r.changes.removedChildren ?? [], `seed ${seed}: removedChildren`).toEqual(removed);
    const back = applyPatch(r.root, r.inverse!, { maxOps: Number.POSITIVE_INFINITY });
    if (!back.ok) throw new Error(`seed ${seed}: the inverse refused ${back.issues.map((i) => i.code).join()}`);
    expect(revisionOf(back.root), `seed ${seed}: the inverse gives the root back`).toBe(revisionOf(root));
    const again = applyPatch(back.root, back.inverse!, { maxOps: Number.POSITIVE_INFINITY });
    expect(again.ok && revisionOf(again.root), `seed ${seed}: the inverse's inverse`).toBe(revisionOf(r.root));
  }
}

describe('repr/patch: index ops against an oracle', () => {
  it('gives the oracle tree, its net children by lineage, and an exact inverse (30 seeds)', () => check(30));
  it('holds over 3,000 seeds', { tags: ['medium'] }, () => check(3000));
});

/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

import { describe, expect, it } from 'vitest';
import { type FilteredNode, filterTree, flattenTree } from '../virtual-list.js';

// A tree filtered (list §1): a match kept with its ancestors (and, by an option, all under it); every kept node its
// kept and total counts.

interface N {
  readonly id: string;
  readonly kids?: readonly N[];
}

/** A seeded generator (mulberry32): the same trees each run. */
function random(seed: number) {
  let a = seed >>> 0;
  return () => {
    a = (a + 0x6d2b79f5) >>> 0;
    let t = a;
    t = Math.imul(t ^ (t >>> 15), t | 1);
    t ^= t + Math.imul(t ^ (t >>> 7), t | 61);
    return ((t ^ (t >>> 14)) >>> 0) / 4294967296;
  };
}

function tree(rnd: () => number, depth: number, prefix: string): N[] {
  const n = Math.floor(rnd() * (depth > 0 ? 5 : 1));
  return Array.from({ length: n }, (_, i) => {
    const id = `${prefix}${i}`;
    const kids = depth > 0 && rnd() < 0.6 ? tree(rnd, depth - 1, `${id}.`) : undefined;
    return kids ? { id, kids } : { id };
  });
}

const kidsOf = (n: N) => n.kids;

/** Every node with its ancestors (root first) and its descendants' count. */
function index(roots: readonly N[]) {
  const ancestors = new Map<string, string[]>();
  const size = new Map<string, number>();
  const walk = (ns: readonly N[], up: string[]): number => {
    let count = 0;
    for (const n of ns) {
      ancestors.set(n.id, up);
      const under = walk(n.kids ?? [], [...up, n.id]);
      size.set(n.id, under);
      count += 1 + under;
    }
    return count;
  };
  walk(roots, []);
  return { ancestors, size };
}

function keptIds(roots: readonly FilteredNode<N>[]): Map<string, FilteredNode<N>> {
  const out = new Map<string, FilteredNode<N>>();
  const walk = (fs: readonly FilteredNode<N>[]) => {
    for (const f of fs) {
      out.set(f.node.id, f);
      walk(f.kids);
    }
  };
  walk(roots);
  return out;
}

describe('filterTree', () => {
  const roots: N[] = [
    {
      id: 'shapes',
      kids: [
        { id: 'circles', kids: [{ id: 'small' }, { id: 'large' }] },
        { id: 'squares', kids: [{ id: 'tiny' }] },
      ],
    },
    { id: 'labels', kids: [{ id: 'titles' }, { id: 'notes' }] },
    { id: 'grid' },
  ];

  it('keeps a match with its ancestors, in place; each kept parent says “kept of total”', () => {
    const f = filterTree(roots, kidsOf, (n) => n.id === 'large' || n.id === 'notes');
    const flat = flattenTree(
      f,
      (x) => x.kids,
      () => true,
    ).map((x) => `${'  '.repeat(x.depth)}${x.node.node.id} ${x.node.kept}/${x.node.total}`);
    expect(flat).toEqual(['shapes 2/5', '  circles 1/2', '    large 0/0', 'labels 1/2', '  notes 0/0']);
  });

  it('by its option, a match keeps everything under it', () => {
    const f = filterTree(roots, kidsOf, (n) => n.id === 'shapes', { keepDescendants: true });
    const ids = [...keptIds(f).keys()];
    expect(ids).toEqual(['shapes', 'circles', 'small', 'large', 'squares', 'tiny']);
    expect(f[0].kept).toBe(5);
    expect(f[0].total).toBe(5);
    expect(filterTree(roots, kidsOf, (n) => n.id === 'shapes').map((x) => [x.node.id, x.kids.length])).toEqual([
      ['shapes', 0],
    ]);
  });

  it('nothing matches: nothing kept; a deep tree takes no stack', () => {
    expect(filterTree(roots, kidsOf, () => false)).toEqual([]);
    let deep: N = { id: 'leaf' };
    for (let i = 0; i < 20_000; i++) deep = { id: `d${i}`, kids: [deep] };
    const f = filterTree([deep], kidsOf, (n) => n.id === 'leaf');
    expect(f[0].kept).toBe(20_000);
    expect(f[0].total).toBe(20_000);
  });

  it('a property over random trees: every kept node’s ancestors kept; every match kept; the counts add up', () => {
    for (let seed = 1; seed <= 200; seed++) {
      const rnd = random(seed);
      const t = tree(rnd, 4, 'n');
      const hits = new Set<string>();
      const all = seed % 2 === 0;
      const f = filterTree(
        t,
        kidsOf,
        (n) => {
          const hit = n.id.length % 3 === 0 && rnd() < 0.5;
          if (hit) hits.add(n.id);
          return hit;
        },
        { keepDescendants: all },
      );
      const { ancestors, size } = index(t);
      const kept = keptIds(f);
      for (const id of hits) expect(kept.has(id)).toBe(true);
      for (const [id, node] of kept) {
        for (const a of ancestors.get(id)!) expect(kept.has(a)).toBe(true);
        // a node kept matches, holds a match, or (with the option) is under one
        const under = ancestors.get(id)!.some((a) => hits.has(a));
        expect(node.matched || node.kids.length > 0 || (all && under)).toBe(true);
        // the counts add up: kept is its kept descendants, total its descendants
        expect(node.kept).toBe(node.kids.reduce((s, k) => s + 1 + k.kept, 0));
        expect(node.total).toBe(size.get(id));
        if (all && node.matched) expect(node.kept).toBe(node.total);
      }
      // a node not kept has no match at or under it
      for (const [id] of ancestors) if (!kept.has(id)) expect(hits.has(id)).toBe(false);
    }
  });
});

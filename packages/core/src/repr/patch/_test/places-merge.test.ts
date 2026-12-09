/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

// `merge3` and child lists (_spec/merge.md "Merge", Child lists): a parent with a child without an id is one key for
// its child list. Seeded laws with such children in the generator (`merge3(b, b, y) = y`, `merge3(b, x, b) = x`,
// symmetry: every parent here holds such a child, so no sibling order is one side's alone), and the conflicts by
// rule: two unequal list changes, an id'd child both inserted, a remark against a list change, a set of a child the
// other side removed by index; equal changes once, one side's alone, changes inside children with ids by node. A quick
// representative and a medium sweep of 100× its seeds.

import { describe, expect, it } from 'vitest';
import { merge3 } from '../../patch.js';
import { type Node, type Remark, revisionOf } from '../../tree/index.js';

function random(seed: number) {
  return () => {
    seed = (seed + 0x6d2b79f5) | 0;
    let t = Math.imul(seed ^ (seed >>> 15), 1 | seed);
    t = (t + Math.imul(t ^ (t >>> 7), 61 | t)) ^ t;
    return ((t ^ (t >>> 14)) >>> 0) / 4294967296;
  };
}
type Rng = () => number;
const note = (text: string): Remark => ({ type: 'comment', text, at: 'head' });
const item = (n: number, id?: string, extra: Partial<Node> = {}): Node => ({
  kind: 'item',
  ...(id !== undefined ? { id } : {}),
  custom: { n },
  ...extra,
});
const doc = (...bags: Node[][]): Node => ({
  kind: 'doc',
  children: bags.map((c, b) => ({ kind: 'bag', id: `g${b}`, ...(c.length ? { children: c } : {}) })),
});

/** One side's edits of the bags, seeded: inserts, removes, moves, changes, remarks; a bag left alone now and then. */
function edit(next: Rng, bags: Node[][], side: string): Node[][] {
  let ids = 0;
  const fresh = (): Node =>
    next() < 0.3 ? item(Math.floor(next() * 3), `${side}${ids++}`) : item(Math.floor(next() * 3));
  return bags.map((list) => {
    if (next() < 0.4) return list;
    const out = [...list];
    const edits = 1 + Math.floor(next() * 3);
    for (let e = 0; e < edits; e++) {
      const r = next();
      const i = Math.floor(next() * out.length);
      if (r < 0.3 || !out.length) out.splice(Math.floor(next() * (out.length + 1)), 0, fresh());
      else if (r < 0.5) out.splice(i, 1);
      else if (r < 0.65) out.splice(Math.floor(next() * out.length), 0, ...out.splice(i, 1));
      else if (r < 0.85) out[i] = { ...out[i], custom: { n: 10 + Math.floor(next() * 3) } };
      else out[i] = { ...out[i], remarks: [note(`${side}${e}`)] };
    }
    return out;
  });
}

function trio(seed: number): [Node, Node, Node] {
  const next = random(seed);
  const bags: Node[][] = [];
  for (let b = 0; b < 3; b++) {
    // a child without an id in every bag of the base: every parent is a child list
    const list = [item(0)];
    for (let i = Math.floor(next() * 5); i > 0; i--) list.push(next() < 0.3 ? item(i, `k${b}${i}`) : item(i % 3));
    bags.push(list);
  }
  return [doc(...bags), doc(...edit(next, bags, 'x')), doc(...edit(next, bags, 'y'))];
}

function laws(seeds: number) {
  let merged = 0;
  for (let seed = 1; seed <= seeds; seed++) {
    const [b, x, y] = trio(seed);
    const left = merge3(b, b, y);
    expect(left.ok && revisionOf(left.root), `seed ${seed}: merge3(b, b, y) = y`).toBe(revisionOf(y));
    const right = merge3(b, x, b);
    expect(right.ok && revisionOf(right.root), `seed ${seed}: merge3(b, x, b) = x`).toBe(revisionOf(x));
    const xy = merge3(b, x, y);
    const yx = merge3(b, y, x);
    expect(xy.ok, `seed ${seed}: symmetric`).toBe(yx.ok);
    if (xy.ok && yx.ok) {
      merged++;
      expect(revisionOf(xy.root), `seed ${seed}: one root either way`).toBe(revisionOf(yx.root));
    } else if (!xy.ok && !yx.ok) {
      const where = (r: typeof xy) => (r.ok ? [] : r.conflicts.map((c) => `${c.kind} ${c.at.join('/')}`).sort());
      expect(where(xy), `seed ${seed}: the same conflicts either way`).toEqual(where(yx));
    }
  }
  return merged;
}

const bag = (...children: Node[]) => doc(children);

describe('repr/patch: merge3 of child lists', () => {
  it('holds its laws (30 seeds), merging some and conflicting on others', () => {
    const merged = laws(30);
    expect(merged).toBeGreaterThan(3);
    expect(merged).toBeLessThan(30);
  });
  it('holds its laws over 3,000 seeds', { tags: ['medium'] }, () => {
    laws(3000);
  });

  const base = bag(item(0), item(1), item(2, 'k'));

  it('one side alone changed the list: its ops; equal changes once', () => {
    const y = bag(item(9), item(0), item(1), item(2, 'k'));
    const m = merge3(base, base, y);
    expect(m.ok && revisionOf(m.root)).toBe(revisionOf(y));
    const both = merge3(base, y, y);
    expect(both.ok && both.root).toBe(y);
  });

  it('two unequal list changes: one order conflict at the parent, ours kept', () => {
    const x = bag(item(0), item(7), item(1), item(2, 'k'));
    const y = bag(item(0), item(1), item(8), item(2, 'k'));
    const m = merge3(base, x, y);
    expect(m.ok).toBe(false);
    if (m.ok) return;
    expect(m.conflicts.map((c) => [c.kind, c.at, c.ours.length, c.theirs.length])).toEqual([['order', ['g0'], 1, 1]]);
    expect(m.partial).toBe(x);
  });

  it('a child with an id both sides inserted in a list is in the order conflict, never an insert one', () => {
    const m = merge3(
      base,
      bag(item(5, 'n'), ...base.children![0].children!),
      bag(...base.children![0].children!, item(6, 'n')),
    );
    expect(!m.ok && m.conflicts.map((c) => c.kind)).toEqual(['order']);
  });

  it("a remark of a child without an id against the other side's list change: an order conflict", () => {
    const x = bag(item(0, undefined, { remarks: [note('r')] }), item(1), item(2, 'k'));
    const y = bag(item(0), item(2, 'k'));
    expect(merge3(base, x, y).ok).toBe(false);
    expect(merge3(base, y, x).ok).toBe(false);
    const z = merge3(base, x, y);
    expect(!z.ok && z.conflicts.map((c) => [c.kind, c.at])).toEqual([['order', ['g0']]]);
  });

  it('remarks of two children on two sides, no list changed: both kept', () => {
    const x = bag(item(0, undefined, { remarks: [note('x')] }), item(1), item(2, 'k'));
    const y = bag(item(0), item(1, undefined, { remarks: [note('y')] }), item(2, 'k'));
    const m = merge3(base, x, y);
    const both = bag(
      item(0, undefined, { remarks: [note('x')] }),
      item(1, undefined, { remarks: [note('y')] }),
      item(2, 'k'),
    );
    expect(m.ok && revisionOf(m.root)).toBe(revisionOf(both));
  });

  it('a child with an id one side removed by index and the other set: a remove conflict', () => {
    const x = bag(item(0), item(1));
    const y = bag(item(0), item(1), item(5, 'k'));
    const m = merge3(base, x, y);
    expect(!m.ok && m.conflicts.map((c) => [c.kind, c.at])).toEqual([['remove', ['g0', 'k']]]);
  });

  it('changes inside a child with an id merge by node with a list change of the other side', () => {
    const x = bag(item(0), item(1), item(5, 'k'));
    const y = bag(item(9), item(0), item(1), item(2, 'k'));
    const m = merge3(base, x, y);
    expect(m.ok && revisionOf(m.root)).toBe(revisionOf(bag(item(9), item(0), item(1), item(5, 'k'))));
  });
});

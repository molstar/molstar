/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

// `diff` under parents with children without ids (_spec/patches.md "Patches", `diff(a, b)`): the index form, by a
// longest common subsequence of keys. Seeded laws with such children in the generator (`apply(a, diff(a, b)) = b`, the
// inverse gives `a` back, the output deterministic); the fewest ops for one insert, one remove and one change; the
// bound's fallback to a replace; a diff of trees with children with ids only unchanged (its output pinned). A quick
// representative and a medium sweep of 100× its seeds.

import { describe, expect, it } from 'vitest';
import { applyPatch, diff, type Op } from '../../patch.js';
import { hashNode, type Node, type Remark, revisionOf } from '../../tree/index.js';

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

/** Items without ids (few values: equal siblings now and then), some with ids, one now and then holding children. */
function item(next: Rng, ids: { n: number }, anonymous = 0.75): Node {
  const n = Math.floor(next() * 4);
  const second = anonymous ? {} : { id: 'q' };
  const kids =
    next() < 0.15
      ? [
          { kind: 'part', id: 'p', custom: { n } },
          { kind: 'part', ...second, custom: { n: 1 } },
        ]
      : [];
  return {
    kind: 'item',
    ...(next() < anonymous ? {} : { id: `i${ids.n++}` }),
    custom: { n },
    ...(next() < 0.1 ? { remarks: [note(`${n}`)] } : {}),
    ...(kids.length ? { children: kids } : {}),
  };
}

function pair(seed: number, anonymous = 0.75): [Node, Node] {
  const next = random(seed);
  const ids = { n: 0 };
  const bags: Node[][] = [];
  for (let b = 0; b < 3; b++)
    bags.push(Array.from({ length: Math.floor(next() * 7) }, () => item(next, ids, anonymous)));
  const a: Node = {
    kind: 'doc',
    children: bags.map((c, b) => ({ kind: 'bag', id: `g${b}`, ...(c.length ? { children: c } : {}) })),
  };
  const edited = bags.map((list) => {
    const out = [...list];
    const edits = Math.floor(next() * 5);
    for (let e = 0; e < edits; e++) {
      const r = next();
      const i = Math.floor(next() * out.length);
      if (r < 0.25 || !out.length) out.splice(Math.floor(next() * (out.length + 1)), 0, item(next, ids, anonymous));
      else if (r < 0.45) out.splice(i, 1);
      else if (r < 0.65) out.splice(Math.floor(next() * out.length), 0, ...out.splice(i, 1));
      else if (r < 0.8) out[i] = { ...out[i], custom: { n: Math.floor(next() * 4) + 10 } };
      else if (r < 0.9) out[i] = { ...out[i], remarks: [note(`e${e}`)] };
      else if (out[i].children && r < 0.95) out[i] = { ...out[i], children: [...out[i].children!].reverse() };
      else if (out[i].children) {
        // a grandchild's remarks: with an id under a child without one, it has no address but its path
        const [first, ...others] = out[i].children!;
        out[i] = { ...out[i], children: [{ ...first, remarks: [note(`g${e}`)] }, ...others] };
      }
    }
    return out;
  });
  const b: Node = {
    kind: 'doc',
    children: edited.map((c, k) => ({ kind: 'bag', id: `g${k}`, ...(c.length ? { children: c } : {}) })),
  };
  return [a, b];
}

function laws(seeds: number) {
  for (let seed = 1; seed <= seeds; seed++) {
    const [a, b] = pair(seed);
    const p = diff(a, b);
    expect(diff(a, b), `seed ${seed}: deterministic`).toEqual(p);
    const r = applyPatch(a, p, { maxOps: Number.POSITIVE_INFINITY });
    if (!r.ok) throw new Error(`seed ${seed}: refused ${r.issues.map((i) => `${i.code} ${i.message}`).join()}`);
    expect(revisionOf(r.root), `seed ${seed}: apply(a, diff(a, b)) = b`).toBe(revisionOf(b));
    if (!r.inverse) continue;
    const back = applyPatch(r.root, r.inverse, { maxOps: Number.POSITIVE_INFINITY });
    expect(back.ok && revisionOf(back.root), `seed ${seed}: the inverse gives a back`).toBe(revisionOf(a));
  }
}

const bag = (children: Node[]): Node => ({ kind: 'doc', children: [{ kind: 'bag', id: 'g', children }] });
const items = (ns: readonly number[]) => ns.map((n): Node => ({ kind: 'item', custom: { n } }));

describe('repr/patch: diff with children without ids', () => {
  it('holds its laws (30 seeds)', () => laws(30));
  it('holds its laws over 3,000 seeds', { tags: ['medium'] }, () => laws(3000));

  it('writes one op an item: an insert, a remove, a change as a remove and an insert', () => {
    const a = bag(items([0, 1, 2, 3, 4]));
    const b = bag(items([0, 9, 1, 3, 7]));
    expect(diff(a, b).ops).toEqual([
      { op: 'remove', at: ['g'], child: 4 },
      { op: 'remove', at: ['g'], child: 2 },
      { op: 'insert', parent: ['g'], place: { index: 1 }, node: items([9])[0] },
      { op: 'insert', parent: ['g'], place: { index: 4 }, node: items([7])[0] },
    ]);
  });

  it('moves a child with an id, keeps the matched run, and writes remarks at b indices', () => {
    const k = (n: number): Node => ({ kind: 'item', id: 'k', custom: { n } });
    const a = bag([k(0), ...items([1, 2])]);
    const b = bag([...items([1]), { ...items([2])[0], remarks: [note('r')] }, k(5)]);
    expect(diff(a, b).ops).toEqual([
      { op: 'move', at: ['g'], child: 0, parent: ['g'], place: { index: 2 } },
      { op: 'set', at: ['g', 'k'], key: 'n', value: 5, where: 'custom' },
      { op: 'remark', at: ['g'], path: ['children', 1], remarks: [note('r')] },
    ]);
  });

  it('a remark on a child with an id under a child without one: reached by its path, applied', () => {
    const part = (remarks?: Remark[]): Node => ({ kind: 'part', id: 'p', ...(remarks ? { remarks } : {}) });
    const a = bag([{ kind: 'item', children: [part()] }]);
    const b = bag([{ kind: 'item', children: [part([note('g')])] }]);
    const p = diff(a, b);
    expect(p.ops).toEqual([{ op: 'remark', at: ['g'], path: ['children', 0, 'children', 0], remarks: [note('g')] }]);
    const r = applyPatch(a, p);
    expect(r.ok && revisionOf(r.root)).toBe(revisionOf(b));
    expect(r.ok && r.changes.remarks).toEqual([{ at: ['g'], path: ['children', 0, 'children', 0] }]);
  });

  it('replaces the parent past the bound of the walk', () => {
    const wide = (from: number) => bag(items(Array.from({ length: 3000 }, (_, i) => from + i)));
    expect(diff(wide(0), wide(5000)).ops).toEqual([{ op: 'replace', at: ['g'], node: wide(5000).children![0] }]);
    const near = wide(0).children![0].children!.slice();
    near.splice(1500, 1);
    expect(diff(wide(0), bag(near)).ops).toEqual([{ op: 'remove', at: ['g'], child: 1500 }]);
  });

  it('gives the output it gave before for trees of children with ids only', () => {
    // a digest of 200 seeded diffs, taken before the index form was built: those trees keep their forms
    const out: Op[][] = [];
    for (let seed = 1; seed <= 200; seed++) {
      const [a, b] = pair(seed, 0);
      out.push(diff(a, b).ops as Op[]);
    }
    expect(hashNode({ kind: 'ops', params: { all: JSON.parse(JSON.stringify(out)) } })).toBe(PinnedIdsOnly);
  });
});

const PinnedIdsOnly = '8597f2cde1ec87b95683377789830256';

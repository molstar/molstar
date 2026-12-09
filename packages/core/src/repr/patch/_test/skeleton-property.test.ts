/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

// The instance skeleton's id dry run against `applyPatch` (_spec/schema.md "Definitions", The instance skeleton), a
// seeded property: random trees (ids from a small pool, unique among siblings, a child with no id now and then) and random
// patches of the eight ops but `set-rows` (addresses mostly the tree's, some missing; places after a sibling, first,
// last, after none or at an index, in range or past it; a remove or a move by its parent and `child` now and then; ids
// taken, missing or malformed; moves under themselves; replaces keeping or changing the id).
// The oracle is `applyPatch`, which shares no code with the dry run: when it applies the patch, the dry run gives the
// same ids and kinds; when it refuses one, the dry run stops at the same op. A quick representative and a medium sweep
// of 100× its seeds.

import { describe, expect, it } from 'vitest';
import { applyPatch, type Op, type Place } from '../../patch.js';
import { dryRunIds, plainSkeleton, type SkeletonNode } from '../../schema/skeleton.js';
import type { Node } from '../../tree/index.js';

/** A small seeded generator (mulberry32). */
function random(seed: number) {
  return () => {
    seed = (seed + 0x6d2b79f5) | 0;
    let t = Math.imul(seed ^ (seed >>> 15), 1 | seed);
    t = (t + Math.imul(t ^ (t >>> 7), 61 | t)) ^ t;
    return ((t ^ (t >>> 14)) >>> 0) / 4294967296;
  };
}
type Rng = () => number;
const pick = <T>(next: Rng, xs: readonly T[]): T => xs[Math.floor(next() * xs.length)];
const Ids = ['a', 'b', 'c', 'd', 'e'];

function tree(next: Rng, depth: number, id?: string): Node {
  const children: Node[] = [];
  if (depth > 0) {
    const count = Math.floor(next() * 4);
    for (let i = 0; i < count; i++) {
      // ids unique among siblings, as validation holds them; now and then a child with none (its parent is
      // unaddressable)
      const free = Ids.filter((x) => !children.some((c) => c.id === x));
      if (next() < 0.15) children.push({ kind: 'x' });
      else children.push(tree(next, depth - 1, pick(next, free)));
    }
  }
  return {
    kind: pick(next, ['g', 'h']),
    ...(id !== undefined ? { id } : {}),
    ...(children.length ? { children } : {}),
  };
}

/** Every id path of a tree (the root's `[]` first). */
function addresses(root: Node): string[][] {
  const out: string[][] = [[]];
  const go = (n: Node, at: string[]) => {
    for (const c of n.children ?? []) {
      if (c.id === undefined) continue;
      const a = [...at, c.id];
      out.push(a);
      go(c, a);
    }
  };
  go(root, []);
  return out;
}

function op(next: Rng, root: Node): Op {
  const all = addresses(root);
  const addr = () => (next() < 0.06 ? [...pick(next, all), 'zz'] : pick(next, all));
  const id = () => {
    const r = next();
    return r < 0.02 ? '' : r < 0.04 ? undefined : pick(next, [...Ids, 'f', 'g', 'h']);
  };
  const place = (): Place => {
    const r = next();
    if (r < 0.2) return { index: Math.floor(next() * 5) };
    return r < 0.4 ? { last: true } : r < 0.55 ? { after: null } : { after: next() < 0.05 ? 'zz' : pick(next, Ids) };
  };
  /** A target by index now and then: `at` its parent, `child` an index, past the children sometimes. */
  const child = () => (next() < 0.3 ? { child: Math.floor(next() * 4) } : {});
  const node = (keep?: string): Node => {
    const t = tree(next, Math.floor(next() * 2), keep);
    if (keep !== undefined) return t;
    const i = id();
    const { id: _, ...rest } = t;
    return i === undefined ? rest : { ...rest, id: i };
  };
  switch (pick(next, ['set', 'unset', 'remark', 'insert', 'insert', 'remove', 'move', 'move', 'replace'] as const)) {
    case 'set':
      return { op: 'set', at: addr(), key: 'k', value: next() };
    case 'unset':
      return { op: 'unset', at: addr(), key: 'k' };
    case 'remark':
      return { op: 'remark', at: addr(), remarks: next() < 0.5 ? [] : [{ type: 'comment', text: 'x', at: 'head' }] };
    case 'insert':
      return { op: 'insert', parent: addr(), place: place(), node: node() };
    case 'remove':
      return { op: 'remove', at: addr(), ...child() };
    case 'move': {
      const r = id();
      return {
        op: 'move',
        at: addr(),
        ...child(),
        parent: addr(),
        place: place(),
        ...(next() < 0.4 && r !== undefined ? { rename: r } : {}),
      };
    }
    case 'replace': {
      const at = addr();
      const keep = next() < 0.85;
      return { op: 'replace', at, node: node(keep ? at[at.length - 1] : 'q') };
    }
  }
}

/** A tree's ids and kinds as text, children in order. */
const shape = (n: { id?: string; kind: string; children?: readonly unknown[] }): string =>
  `${n.kind}${n.id !== undefined ? `#${n.id}` : ''}(${(n.children ?? []).map((c) => shape(c as Node)).join(' ')})`;
const skeletonShape = (s: SkeletonNode): string =>
  `${s.kind}${s.id !== undefined ? `#${s.id}` : ''}(${s.children.map(skeletonShape).join(' ')})`;

function check(seed: number) {
  const next = random(seed);
  const root = tree(next, 3);
  const ops: Op[] = [];
  let state = root;
  const count = 1 + Math.floor(next() * 6);
  for (let i = 0; i < count; i++) {
    const o = op(next, state);
    ops.push(o);
    const r = applyPatch(state, { ops: [o] });
    if (r.ok) state = r.root;
  }
  const whole = applyPatch(root, { ops });
  const dry = dryRunIds(plainSkeleton(root), ops);
  if (whole.ok) {
    expect(typeof dry, `seed ${seed}: the dry run refused an op applyPatch applied`).toBe('object');
    expect(skeletonShape(dry as SkeletonNode), `seed ${seed}`).toBe(shape(whole.root));
  } else {
    const index = whole.issues.find((i) => i.severity === 'error')?.path?.[1];
    expect(dry, `seed ${seed}: ${whole.issues.map((i) => i.code).join()}`).toBe(index);
  }
  return whole.ok;
}

const QuickSeeds = 300;

describe('the instance skeleton: the id dry run against applyPatch, a seeded property', () => {
  it(`holds on ${QuickSeeds} seeds, both outcomes`, () => {
    let applied = 0;
    for (let seed = 1; seed <= QuickSeeds; seed++) if (check(seed)) applied++;
    // the generator reaches both: patches applied whole and patches refused at an op
    expect(applied).toBeGreaterThan(QuickSeeds / 8);
    expect(applied).toBeLessThan(QuickSeeds);
  });

  it(`holds on ${QuickSeeds * 100} seeds`, { tags: ['medium'] }, () => {
    for (let seed = 1; seed <= QuickSeeds * 100; seed++) check(seed);
  });
});

describe('the instance skeleton: an operator node inserted by index', () => {
  it('is a data form: one with an id or children refused as the patch work refuses it', () => {
    const root: Node = { kind: 'g', children: [{ kind: 'g', id: 'a', children: [{ kind: 'x' }] }] };
    const form = { kind: '+', args: [1, 2] } as Node;
    for (const [node, ok] of [
      [form, true],
      [{ ...form, id: 'q' }, false],
      [{ kind: '+', children: [{ kind: 'x' }] } as Node, false],
    ] as const) {
      const ops: Op[] = [{ op: 'insert', parent: ['a'], place: { index: 0 }, node }];
      const r = applyPatch(root, { ops });
      expect(r.ok ? [] : r.issues.map((i) => i.code)).toEqual(ok ? [] : ['repr.patch.op']);
      expect(typeof dryRunIds(plainSkeleton(root), ops)).toBe(ok ? 'object' : 'number');
    }
  });
});

describe('the instance skeleton: a child with no id moved to a parent of children with ids only', () => {
  it('takes an index place: after a sibling or last refused as the patch work refuses it', () => {
    const root: Node = {
      kind: 'g',
      children: [
        { kind: 'g', id: 'a', children: [{ kind: 'x', id: 'x' }] },
        { kind: 'g', id: 'b', children: [{ kind: 'x' }] },
      ],
    };
    for (const [place, ok] of [
      [{ index: 1 }, true],
      [{ after: 'x' }, false],
      [{ after: null }, false],
      [{ last: true }, false],
    ] as [Place, boolean][]) {
      const ops: Op[] = [{ op: 'move', at: ['b'], child: 0, parent: ['a'], place }];
      const r = applyPatch(root, { ops });
      expect(r.ok ? [] : r.issues.map((i) => i.code)).toEqual(ok ? [] : ['repr.patch.id']);
      expect(typeof dryRunIds(plainSkeleton(root), ops)).toBe(ok ? 'object' : 'number');
    }
  });
});

/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

// The patch between two revisions (_spec/patches.md "Patches", `diff(a, b)`). Merkle descent: equal hashes are skipped.
// Under a parent of children with ids only, children are matched by id; moves within a parent are the fewest that keep
// the longest run in order (a longest increasing subsequence). Emission, so every place is valid when applied in order:
// removes, then `b`'s children left to right, each not in the kept run placed after its predecessor in `b`, then the
// descents into the kept children. Under a parent with a child without an id (in `a` or `b`), the index form: the two
// child lists as sequences of keys (an id, or a child's meaning hash) matched by a longest common subsequence (lcs.ts);
// removes from the right, moves and inserts left to right, each after its predecessor in `b` as the earlier ops left
// the list, then the descents, then the remarks of the matched children without ids. Changes of parent and renames
// come out as a remove and an insert. Equal is equal by both hashes (`sameRevision`); where only the remarks differ (a
// node's own, or a node's inside a value) it emits `remark` ops.

import {
  type Address,
  hashNode,
  type Node,
  own,
  type Params,
  remarksEqual,
  revisionOf,
  sameRevision,
  valuesEqual,
} from '../tree/index.js';
import { commonRun } from './lcs.js';
import { nodeRemarkOps, valueRemarkOps } from './remark-ops.js';
import type { Op, Patch, Where } from './patch.js';

/** A patch taking `a` to `b`: `base` is `a`'s revision, `result` `b`'s. */
export function diff(a: Node, b: Node): Patch {
  const ops: Op[] = [];
  const base = revisionOf(a);
  const result = revisionOf(b);
  if (base !== result) {
    if (a.kind !== b.kind || a.id !== b.id || !argsEqual(a, b)) ops.push({ op: 'replace', at: [], node: b });
    else descend(a, b, [], ops);
  }
  return { ops, base, result };
}

const argsEqual = (a: Node, b: Node) => valuesEqual(a.args ?? [], b.args ?? []);

/**
 * The walk's bound under one parent (an internal bound, no option): past it the parent is replaced. A longest common
 * subsequence of duplicable keys has no O(n log n) form; the bound keeps `diff` near-linear in practice.
 */
const MatchSteps = 1_000_000;

/** Whether no two children share an id: each with one is reached by its address. */
function noTwins(children: readonly Node[] | undefined): boolean {
  const ids = (children ?? []).filter((c) => c.id !== undefined).map((c) => c.id);
  return new Set(ids).size === ids.length;
}

function childrenEqual(a: readonly Node[] | undefined, b: readonly Node[] | undefined): boolean {
  const x = a ?? [];
  const y = b ?? [];
  if (x.length !== y.length) return false;
  for (let i = 0; i < x.length; i++) if (!sameRevision(x[i], y[i])) return false;
  return true;
}

function keys(a: Params | undefined, b: Params | undefined, at: Address, where: Where, ops: Op[]) {
  const all = new Set([...Object.keys(a ?? {}), ...Object.keys(b ?? {})]);
  for (const key of [...all].sort()) {
    const va = a ? own(a, key) : undefined;
    const vb = b ? own(b, key) : undefined;
    if (vb === undefined) {
      if (va !== undefined) ops.push(where === 'params' ? { op: 'unset', at, key } : { op: 'unset', at, key, where });
    } else if (va !== undefined && valuesEqual(va, vb)) valueRemarkOps(va, vb, at, [where, key], ops);
    else if (!sameRevision(va, vb))
      ops.push(where === 'params' ? { op: 'set', at, key, value: vb } : { op: 'set', at, key, value: vb, where });
  }
}

function descend(a: Node, b: Node, at: Address, ops: Op[]) {
  const sameChildren = childrenEqual(a.children, b.children);
  // duplicate ids: no address names one of them, so the parent changes by `replace`
  if (!sameChildren && (!noTwins(a.children) || !noTwins(b.children))) {
    ops.push({ op: 'replace', at, node: b });
    return;
  }
  const byIndex = !sameChildren && (anonymous(a.children) || anonymous(b.children));
  const run = byIndex ? matched(a.children ?? [], b.children ?? []) : undefined;
  if (byIndex && !run) {
    // past the walk's bound: the parent replaced, as when no form named its children
    ops.push({ op: 'replace', at, node: b });
    return;
  }
  if (!remarksEqual(a.remarks, b.remarks)) ops.push({ op: 'remark', at, remarks: b.remarks ?? [] });
  // args equal by meaning (else a replace): their nodes' remarks
  if (a.args && b.args)
    for (let i = 0; i < a.args.length; i++) valueRemarkOps(a.args[i], b.args[i], at, ['args', i], ops);
  keys(a.params, b.params, at, 'params', ops);
  keys(a.custom, b.custom, at, 'custom', ops);
  if (sameChildren) return;
  if (run) return byIndexes(a.children ?? [], b.children ?? [], run, at, ops);
  const ac = a.children ?? [];
  const bc = b.children ?? [];
  const inA = new Map<string, number>();
  ac.forEach((c, i) => inA.set(c.id!, i));
  const inB = new Set(bc.map((c) => c.id!));
  for (const c of ac) if (!inB.has(c.id!)) ops.push({ op: 'remove', at: [...at, c.id!] });
  // the kept children in b's order, by their positions in a: the longest increasing run stays where it is
  const kept: number[] = [];
  for (let j = 0; j < bc.length; j++) if (inA.has(bc[j].id!)) kept.push(j);
  const stay = new Set(longestIncreasing(kept.map((j) => inA.get(bc[j].id!)!)).map((k) => kept[k]));
  for (let j = 0; j < bc.length; j++) {
    if (stay.has(j)) continue;
    const place = { after: j > 0 ? bc[j - 1].id! : null };
    if (inA.has(bc[j].id!)) ops.push({ op: 'move', at: [...at, bc[j].id!], parent: at, place });
    else ops.push({ op: 'insert', parent: at, place, node: bc[j] });
  }
  for (const j of kept) descendKept(ac[inA.get(bc[j].id!)!], bc[j], [...at, bc[j].id!], ops);
}

/** A kept child with an id: replaced when its kind or args changed, else descended into. */
function descendKept(x: Node, y: Node, there: Address, ops: Op[]) {
  if (sameRevision(x, y)) return;
  if (x.kind !== y.kind || !argsEqual(x, y)) ops.push({ op: 'replace', at: there, node: y });
  else descend(x, y, there, ops);
}

const anonymous = (children: readonly Node[] | undefined) => !!children?.some((c) => c.id === undefined);

/** A child's key in its list: its id, or its meaning hash when it has none (two equal children, one key). */
const keyOf = (c: Node) => (c.id !== undefined ? `#${c.id}` : `~${hashNode(c)}`);

/** The children matched in order (a longest common subsequence of keys), or undefined past the bound. */
function matched(ac: readonly Node[], bc: readonly Node[]) {
  return commonRun(ac.map(keyOf), bc.map(keyOf), MatchSteps);
}

/**
 * The index form under one parent: removes from the right by old index; then `b`'s children left to right, each not
 * in the common run moved (one with an id present on both sides) or inserted right after its predecessor in `b` (the
 * list the earlier ops left tracked, so every index is valid in order and the run keeps its relative order); then the
 * descents into the children with ids; then the remarks of the matched children without ids, at `b`'s indices.
 */
function byIndexes(
  ac: readonly Node[],
  bc: readonly Node[],
  run: { readonly a: readonly number[]; readonly b: readonly number[] },
  at: Address,
  ops: Op[],
) {
  const inRunA = new Uint8Array(ac.length);
  const pairOfB = new Int32Array(bc.length).fill(-1);
  run.a.forEach((i, k) => {
    inRunA[i] = 1;
    pairOfB[run.b[k]] = i;
  });
  // a child with an id on both sides out of the run is moved; every other child out of it is removed or inserted
  const idsA = new Map<string, number>();
  ac.forEach((c, i) => c.id !== undefined && !inRunA[i] && idsA.set(c.id, i));
  const movedFrom = new Int32Array(bc.length).fill(-1);
  const moving = new Uint8Array(ac.length);
  bc.forEach((c, j) => {
    const i = pairOfB[j] < 0 && c.id !== undefined ? idsA.get(c.id) : undefined;
    if (i !== undefined) (movedFrom[j] = i), (moving[i] = 1);
  });
  for (let i = ac.length - 1; i >= 0; i--) if (!inRunA[i] && !moving[i]) ops.push({ op: 'remove', at, child: i });
  // The list's order is known ahead: each child of a at its own slot, and after each child of the run (or before the
  // first) the chain of b's children placed right after it. A child's index is then the count of the slots filled
  // before its own, read in O(log n) (a Fenwick tree): no scan of the list per op.
  const chain = new Int32Array(ac.length + 1);
  const anchorOf = new Int32Array(bc.length);
  const step = new Int32Array(bc.length);
  for (let j = 0, anchor = -1, k = 0; j < bc.length; j++) {
    if (pairOfB[j] >= 0) {
      anchor = pairOfB[j];
      k = 0;
      continue;
    }
    anchorOf[j] = anchor;
    step[j] = ++k;
    chain[anchor + 1] = k;
  }
  const start = new Int32Array(ac.length + 1);
  let size = 0;
  for (let a = 0; a <= ac.length; a++) {
    start[a] = size;
    size += 1 + chain[a];
  }
  const filled = new Fenwick(size);
  for (let i = 0; i < ac.length; i++) if (inRunA[i] || moving[i]) filled.add(start[i + 1], 1);
  for (let j = 0; j < bc.length; j++) {
    if (pairOfB[j] >= 0) continue;
    const slot = start[anchorOf[j] + 1] + step[j];
    if (movedFrom[j] >= 0) {
      const old = start[movedFrom[j] + 1];
      const from = filled.before(old);
      filled.add(old, -1);
      // right after its predecessor in b, among the others (the node moved not counted)
      const to = filled.before(slot);
      filled.add(slot, 1);
      if (from !== to) ops.push({ op: 'move', at, child: from, parent: at, place: { index: to } });
    } else {
      const index = filled.before(slot);
      filled.add(slot, 1);
      ops.push({ op: 'insert', parent: at, place: { index }, node: bc[j] });
    }
  }
  for (let j = 0; j < bc.length; j++) {
    const i = pairOfB[j] >= 0 ? pairOfB[j] : movedFrom[j];
    if (i >= 0 && bc[j].id !== undefined) descendKept(ac[i], bc[j], [...at, bc[j].id!], ops);
  }
  // matched children without ids: equal by meaning, other in remarks perhaps
  for (let j = 0; j < bc.length; j++) {
    const i = pairOfB[j];
    if (i >= 0 && bc[j].id === undefined && !sameRevision(ac[i], bc[j]))
      nodeRemarkOps(ac[i], bc[j], at, ['children', j], ops);
  }
}

/** Counts over slots: a slot filled or not, and how many are filled before one, each in O(log n). */
class Fenwick {
  private readonly tree: Int32Array;
  constructor(size: number) {
    this.tree = new Int32Array(size + 1);
  }
  add(slot: number, delta: number) {
    for (let i = slot + 1; i < this.tree.length; i += i & -i) this.tree[i] += delta;
  }
  /** How many slots before `slot` are filled. */
  before(slot: number): number {
    let sum = 0;
    for (let i = slot; i > 0; i -= i & -i) sum += this.tree[i];
    return sum;
  }
}

/** The indices of a longest strictly increasing subsequence of `xs` (patience sorting, O(n log n)). */
export function longestIncreasing(xs: readonly number[]): number[] {
  const tails: number[] = []; // index into xs of the smallest tail of each length
  const prev = new Int32Array(xs.length).fill(-1);
  for (let i = 0; i < xs.length; i++) {
    let lo = 0;
    let hi = tails.length;
    while (lo < hi) {
      const mid = (lo + hi) >> 1;
      if (xs[tails[mid]] < xs[i]) lo = mid + 1;
      else hi = mid;
    }
    if (lo > 0) prev[i] = tails[lo - 1];
    tails[lo] = i;
  }
  const out: number[] = new Array(tails.length);
  for (let k = tails.length - 1, i = tails[tails.length - 1]; k >= 0; k--, i = prev[i]) out[k] = i;
  return out;
}

/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

// An id path read through uses, level by level, for link integrity (_spec/patches.md "Patches", Link integrity): the
// written tree to the first use the path passes, then one level an instance, each a run of ids in one instance. In a
// level, the deepest node built from a written node (a body's node, or a nested use) is its anchor, named by where that
// node is written (`Skeletons.originAddress`); the ids after it are an override's own (what it inserted). So a ref
// through a use is the same ref while each level's anchor is the same written node, and it follows a rename or a move
// inside a body as the anchor does: found again in the new instance by where it is written.

import { type Address, isNode, type Node, type TreePath, type Value } from '../tree/index.js';
import { childById } from '../tree/select.js';
import type { DefinitionsSpec } from './definitions.js';
import { chainOf, findPath, onSurface, type SkeletonNode, type Skeletons } from './skeleton.js';

/** One level of a traced id path: `ids[from, to)`, its anchor's index (-1: none) and where that node is written. */
export interface TraceLevel {
  readonly from: number;
  readonly to: number;
  readonly anchor: number;
  readonly key?: string;
}

/** What an id path names, read through uses, and its levels. */
export interface Traced {
  /** A written node; an instance's node on its surface; one off it; nothing. */
  readonly kind: 'written' | 'instance' | 'surface' | 'none';
  readonly levels: readonly TraceLevel[];
}

/** A use a node holds: itself, or one in a slot of its params (`rel` from the node to it). */
export interface HeldUse {
  readonly use: Node;
  readonly rel: TreePath;
}

/** The uses a node holds: itself when it is one, else the uses in its params' slots (a node, or one in a list). */
export function heldUses(d: DefinitionsSpec, n: Node | undefined): HeldUse[] {
  if (!n) return [];
  if (n.kind === d.use) return [{ use: n, rel: [] }];
  const out: HeldUse[] = [];
  if (n.params)
    for (const k of Object.keys(n.params)) {
      const v: Value = n.params[k];
      if (isNode(v) && v.kind === d.use) out.push({ use: v, rel: ['params', k] });
      else if (Array.isArray(v))
        v.forEach((x, i) => {
          if (isNode(x) && x.kind === d.use) out.push({ use: x, rel: ['params', k, i] });
        });
    }
  return out;
}

/** The index of the first use an id path passes (a use with ids after it), or -1. */
export function firstUse(d: DefinitionsSpec, root: Node, ids: Address): number {
  let n: Node | undefined = root;
  for (let i = 0; i < ids.length - 1; i++) {
    n = childById(n, ids[i]);
    if (!n) return -1;
    if (n.kind === d.use) return i;
  }
  return -1;
}

/** Whether a def's body holds the node at `address` (its def found nearest above, the body root above it too). */
export function inBody(d: DefinitionsSpec, root: Node, address: Address): boolean {
  let n: Node | undefined = root;
  for (let i = 0; i < address.length - 1 && n; i++) {
    n = childById(n, address[i]);
    if (n?.kind === d.def) return true;
  }
  return false;
}

/**
 * The levels of an id path in an instance (`ids` from `start`, the instance's root): a new level past each nested
 * use; each level's anchor the deepest node with a written origin. `offset` is where `ids` sit in the whole path.
 */
function levelsIn(sk: Skeletons, chain: readonly SkeletonNode[], offset: number): TraceLevel[] {
  const out: TraceLevel[] = [];
  let from = offset;
  let anchor = -1;
  let key: string | undefined;
  for (let j = 1; j < chain.length; j++) {
    const k = sk.originAddress(chain[j].origin);
    if (k !== undefined) {
      anchor = offset + j - 1;
      key = k;
    }
    if (chain[j].instance && j < chain.length - 1) {
      out.push({ from, to: offset + j, anchor, ...(key !== undefined ? { key } : {}) });
      from = offset + j;
      anchor = -1;
      key = undefined;
    }
  }
  out.push({ from, to: offset + chain.length - 1, anchor, ...(key !== undefined ? { key } : {}) });
  return out;
}

/** An id path read in an instance (from its root): what it names and its levels (`offset` as in `levelsIn`). */
export function traceIn(sk: Skeletons, start: SkeletonNode, ids: Address, offset = 0): Traced {
  const chain = chainOf(start, ids);
  if (!chain) return { kind: 'none', levels: [] };
  return { kind: onSurface(start, ids) ? 'instance' : 'surface', levels: levelsIn(sk, chain, offset) };
}

/**
 * An id path read from the written root, through uses: a written node (one level, the path its own key); past a use,
 * its def's skeleton with its `set` applied (_spec/definitions.md "The surface", Refs through a use): level 0 the
 * written ids to the use, then the instance's levels.
 */
export function traceIds(sk: Skeletons, root: Node, ids: Address): Traced {
  const i = firstUse(sk.d, root, ids);
  if (i < 0) {
    let n: Node | undefined = root;
    for (const id of ids) n = n && childById(n, id);
    return n
      ? { kind: 'written', levels: [{ from: 0, to: ids.length, anchor: ids.length - 1, key: `T${ids.join('/')}` }] }
      : { kind: 'none', levels: [] };
  }
  const at = ids.slice(0, i + 1);
  const use = resolveIds(root, at)!;
  const inst = sk.place(use, at, inBody(sk.d, root, at));
  if (typeof inst === 'string' || inst.unresolved) return { kind: 'none', levels: [] };
  const t = traceIn(sk, inst, ids.slice(i + 1), i + 1);
  return { kind: t.kind, levels: [{ from: 0, to: i + 1, anchor: i, key: `T${at.join('/')}` }, ...t.levels] };
}

function resolveIds(root: Node, ids: Address): Node | undefined {
  let n: Node | undefined = root;
  for (const id of ids) n = n && childById(n, id);
  return n;
}

/**
 * The nodes of one level below `start` (not past a nested use's instance), each by where it is written: a map from an
 * origin's key to its ids from `start`. Built once a level's start, per `Skeletons`.
 */
function levelIndex(sk: Skeletons, start: SkeletonNode, memo: WeakMap<SkeletonNode, Map<string, Address>>) {
  let m = memo.get(start);
  if (m) return m;
  const out = (m = new Map<string, Address>());
  const go = (n: SkeletonNode, at: Address) => {
    for (const c of n.children) {
      if (c.id === undefined) continue;
      const a = [...at, c.id];
      const k = sk.originAddress(c.origin);
      if (k !== undefined && !out.has(k)) out.set(k, a);
      if (!c.instance) go(c, a);
    }
  };
  go(start, []);
  memo.set(start, out);
  return out;
}

/**
 * Where an id path's levels lead in another instance (the same use read in a tree after an edit): each level's anchor
 * found by its key, `map`ped (an old key to the new tree's; undefined: gone), then the ids after it as they were.
 * Undefined when an anchor is found nowhere in its level, or a level does not end at a use.
 */
export function followIn(
  sk: Skeletons,
  start: SkeletonNode,
  ids: Address,
  levels: readonly TraceLevel[],
  map: (key: string) => string | undefined,
  memo: WeakMap<SkeletonNode, Map<string, Address>> = new WeakMap(),
): Address | undefined {
  const out: string[] = [];
  let at = start;
  for (let l = 0; l < levels.length; l++) {
    const { from, to, anchor, key } = levels[l];
    let run: Address;
    if (anchor >= 0 && key !== undefined) {
      const k = map(key);
      const found = k === undefined ? undefined : levelIndex(sk, at, memo).get(k);
      if (!found) return undefined;
      run = [...found, ...ids.slice(anchor + 1, to)];
    } else run = ids.slice(from, to);
    const n = findPath(at, run);
    if (!n) return undefined;
    out.push(...run);
    if (l < levels.length - 1) {
      if (!n.instance) return undefined;
      at = n;
    }
  }
  return out;
}

/** Whether two traces' levels name the same nodes: each level's anchor by key (the new ones `map`ped) and the ids after it. */
export function sameTrace(
  a: Traced,
  aIds: Address,
  b: Traced,
  bIds: Address,
  map: (key: string) => string | undefined,
): boolean {
  if (a.levels.length !== b.levels.length) return false;
  for (let l = 0; l < a.levels.length; l++) {
    const x = a.levels[l];
    const y = b.levels[l];
    if ((x.key === undefined) !== (y.key === undefined)) return false;
    if (x.key !== undefined && x.key !== map(y.key!)) return false;
    const xs = aIds.slice(x.anchor + 1, x.to);
    const ys = bIds.slice(y.anchor + 1, y.to);
    if (xs.length !== ys.length || xs.some((s, i) => s !== ys[i])) return false;
  }
  return true;
}

/**
 * What an exposed step after `ids` names (_spec/definitions.md "The surface", the exposed step): on a use, or on a node
 * holding one use in a slot, the node its def exposes under `name`, after the use's `set`; whether it names one.
 */
export function exposedNames(sk: Skeletons, root: Node, ids: Address, name: string): boolean {
  const n = traceNode(sk, root, ids);
  if (!n) return false;
  const inst = n.instance ? n : undefined;
  let target: SkeletonNode | undefined = inst;
  if (!target && 'written' in n) {
    const held = heldUses(sk.d, n.written).filter((h) => h.rel.length);
    if (held.length !== 1) return false;
    const p = sk.place(held[0].use, undefined, false);
    target = typeof p === 'string' || p.unresolved ? undefined : p;
  }
  const path = target?.instance?.exposes.get(name);
  return !!path && !!target && !!findPath(target, path);
}

/** The node at an id path read through uses: an instance's node, or a written one (placed when it is a use). */
function traceNode(sk: Skeletons, root: Node, ids: Address): (SkeletonNode & { written?: Node }) | undefined {
  const i = firstUse(sk.d, root, ids);
  if (i < 0) {
    const n = resolveIds(root, ids);
    if (!n) return undefined;
    if (n.kind !== sk.d.use) return { id: n.id, kind: n.kind, children: [], written: n };
    const p = sk.place(n, ids, inBody(sk.d, root, ids));
    return typeof p === 'string' || p.unresolved ? undefined : p;
  }
  const at = ids.slice(0, i + 1);
  const p = sk.place(resolveIds(root, at)!, at, inBody(sk.d, root, at));
  if (typeof p === 'string' || p.unresolved) return undefined;
  return findPath(p, ids.slice(i + 1));
}

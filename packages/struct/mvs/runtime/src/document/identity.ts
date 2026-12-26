/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

import { murmurHash3_128 } from '@molstar/core/data/util/hash-functions';
import { canonicalJsonString } from '@molstar/mvs-builder/json';
import { stringHash } from '../helpers/utils.js';
import type { MolstarSubtree, MolstarTree } from '../tree/molstar/molstar-tree.js';
import type { SaidNode } from './record.js';

// Which node of a document is which of its last load (`load.md §2`): by what it is under its parent (`keyOf`), equal
// ones (twins) by what they hold.

/** Kinds the conversion condenses: one node for all with these params, so the params say what it is, not a `ref`. */
const CondensedKinds = new Set<string>([
  'download',
  'parse',
  'trajectory',
  'trajectory_with_coordinates',
  'topology_with_coordinates',
]);

function keyOf(node: MolstarSubtree): string {
  const params = (node.params ?? {}) as Record<string, unknown>;
  if (CondensedKinds.has(node.kind)) return canonicalJsonString(params as never);
  // which model is shown is a value; structures that show the same share it, so what they are called is not its name
  if (node.kind === 'model') return '';
  if (node.ref) return `ref:${node.ref}`;
  switch (node.kind) {
    case 'structure':
    case 'component_from_uri':
    case 'component_from_source':
      return canonicalJsonString(params as never);
    case 'component':
      return canonicalJsonString((params.selector ?? null) as never);
    case 'primitives_from_uri':
      return String(params.uri);
    case 'coordinates':
      return String(params.format);
    case 'volume':
      return String(params.channel_id ?? '');
    case 'representation':
    case 'volume_representation':
      return String(params.type);
    default:
      return '';
  }
}

/** Of twins one had to be taken for another, and it holds what others put there. */
export interface TwinGuess {
  /** What the twins are: `structure`, `component`, … */
  readonly kind: string;
  /** The file they are of, if one is. */
  readonly url?: string;
}

export interface Identified {
  /** Each node's id: its own, of those that make something; of the others, their place under one that does. */
  readonly ids: ReadonlyMap<object, string>;
  readonly nodes: SaidNode[];
  readonly guesses: TwinGuess[];
}

/** How much a node of the last load is worth keeping: it holds what others made (2), it is there (1), it was removed. */
export type Worth = 0 | 1 | 2;

interface New {
  readonly node: MolstarSubtree;
  readonly key: string;
  readonly own: string;
  readonly all: string;
  readonly children: New[];
  /** The children that make nothing: values of the node (colors, a transform). */
  readonly values: MolstarSubtree[];
}

const digest = (text: string) => murmurHash3_128(text, 42).slice(0, 16);
/** A digest more twins than this hold tells them apart too little: skipped. */
const MaxHolders = 8;

export function identify(
  tree: MolstarTree,
  said: readonly SaidNode[],
  makes: (kind: string) => boolean,
  worthOf: (id: string) => Worth,
): Identified {
  const ids = new Map<object, string>();
  const nodes: SaidNode[] = [];
  const guesses: TwinGuess[] = [];
  const saidChildren = new Map<string, SaidNode[]>();
  for (const s of said) {
    const siblings = saidChildren.get(s.parent);
    if (siblings) siblings.push(s);
    else saidChildren.set(s.parent, [s]);
  }

  const read = (node: MolstarSubtree): New => {
    const children: New[] = [];
    const values: MolstarSubtree[] = [];
    for (const c of (node.children ?? []) as MolstarSubtree[]) {
      if (makes(c.kind)) children.push(read(c));
      else values.push(c);
    }
    const { kind, params, custom, ref } = node;
    const own = digest(canonicalJsonString([kind, params ?? null, custom ?? null, ref ?? null, values] as never));
    const all = children.length ? digest(`${own}${children.map((c) => c.all).join('')}`) : own;
    return { node, key: stringHash(`${kind}:${keyOf(node)}`), own, all, children, values };
  };

  const place = (id: string, values: readonly MolstarSubtree[]) => {
    values.forEach((v, i) => {
      ids.set(v, `${id}:${i}`);
      place(`${id}:${i}`, (v.children ?? []) as MolstarSubtree[]);
    });
  };

  const visit = (parent: New, id: string, known: boolean, url: string | undefined) => {
    place(id || 'root', parent.values);
    const byKey = new Map<string, New[]>();
    for (const c of parent.children) {
      const twins = byKey.get(c.key);
      if (twins) twins.push(c);
      else byKey.set(c.key, [c]);
    }
    const saidByKey = new Map<string, SaidNode[]>();
    for (const s of (known && saidChildren.get(id)) || []) {
      if (!byKey.has(s.key)) continue;
      const twins = saidByKey.get(s.key);
      if (twins) twins.push(s);
      else saidByKey.set(s.key, [s]);
    }
    const of = new Map<New, SaidNode>();
    const numbers = new Map<New, number>();
    for (const [key, news] of byKey) {
      const olds = saidByKey.get(key) ?? [];
      if (news.length === 1 && olds.length === 1) of.set(news[0], olds[0]);
      else if (olds.length && pairTwins(news, olds, saidChildren, worthOf, of)) {
        const { kind } = news[0].node;
        guesses.push({ kind: kind === 'model' ? 'structure' : kind, ...(url === undefined ? {} : { url }) });
      }
      // (never a number a twin of the last load has: its cells may go in this update)
      const taken = new Set(olds.map((o) => o.n));
      let next = 0;
      for (const n of news) {
        const old = of.get(n);
        if (!old) while (taken.has(next)) next++;
        numbers.set(n, old ? old.n : next++);
      }
    }
    for (const c of parent.children) {
      const old = of.get(c);
      const n = numbers.get(c)!;
      const own = old?.id ?? stringHash(`${id}:${c.key}#${n}`);
      ids.set(c.node, own);
      nodes.push({ id: own, parent: id, key: c.key, n, own: c.own, all: c.all });
      const file = c.node.kind === 'download' ? String((c.node.params as { url?: string }).url) : url;
      visit(c, own, !!old, file);
    }
  };
  const root = read(tree as MolstarSubtree);
  ids.set(root.node, 'root');
  visit(root, '', true, undefined);
  return { ids, nodes, guesses };
}

/**
 * Pairs twins with those of the last load: those with a child of the same `ref`, then equal ones (in order while all of
 * them stay), then the most in common (each node below counts by what it says itself and with all below it), then in
 * order; of equal choices the one that holds what others made. Returns whether one that does was paired, or left out,
 * by order alone.
 */
function pairTwins(
  news: readonly New[],
  olds: readonly SaidNode[],
  saidChildren: ReadonlyMap<string, readonly SaidNode[]>,
  worthOf: (id: string) => Worth,
  of: Map<New, SaidNode>,
): boolean {
  let guess = false;
  const worth = new Map(olds.map((o) => [o, worthOf(o.id)]));
  // (stable: of equal worth the first)
  const best = [...olds].sort((a, b) => worth.get(b)! - worth.get(a)!);
  const place = new Map(olds.map((o, i) => [o, i]));
  const freeOld = new Set(best);
  const freeNew = new Set(news);
  const pairUp = (n: New, o: SaidNode) => {
    of.set(n, o);
    freeOld.delete(o);
    freeNew.delete(n);
  };
  for (const n of news) {
    const refs = new Set(n.children.filter((c) => c.node.ref).map((c) => c.key));
    if (!refs.size) continue;
    const o = best.find((x) => freeOld.has(x) && saidChildren.get(x.id)?.some((c) => refs.has(c.key)));
    if (o) pairUp(n, o);
  }
  const equal = new Map<string, SaidNode[]>();
  for (const o of freeOld) {
    const same = equal.get(o.all);
    if (same) same.push(o);
    else equal.set(o.all, [o]);
  }
  const wanted = new Map<string, number>();
  for (const n of freeNew) wanted.set(n.all, (wanted.get(n.all) ?? 0) + 1);
  // (as many equal ones as before: which is which makes no difference)
  for (const [all, same] of equal) {
    const now = wanted.get(all);
    if (now && now !== same.length && same.some((o) => worth.get(o) === 2)) guess = true;
    // all of them stay: each in its place, whatever it holds
    if (now && now >= same.length) same.sort((a, b) => place.get(a)! - place.get(b)!);
  }
  const matched = new Set<string>();
  for (const n of [...freeNew]) {
    const o = equal.get(n.all)?.shift();
    if (!o) continue;
    matched.add(n.all);
    pairUp(n, o);
  }
  if (!freeNew.size || !freeOld.size) return guess;

  const itemsOfOld = (o: SaidNode, out: string[] = []) => {
    out.push(o.own, o.all === o.own ? '' : o.all);
    for (const c of saidChildren.get(o.id) ?? []) itemsOfOld(c, out);
    return out;
  };
  const itemsOfNew = (n: New, out: string[] = []) => {
    out.push(n.own, n.all === n.own ? '' : n.all);
    for (const c of n.children) itemsOfNew(c, out);
    return out;
  };
  const counted = (items: string[]) => {
    const out = new Map<string, number>();
    for (const x of items) if (x) out.set(x, (out.get(x) ?? 0) + 1);
    return out;
  };
  const holders = new Map<string, [SaidNode, number][]>();
  const oldOrder = [...freeOld];
  for (const o of oldOrder)
    for (const [x, count] of counted(itemsOfOld(o))) {
      const list = holders.get(x);
      if (list) list.push([o, count]);
      else holders.set(x, [[o, count]]);
    }
  const newOrder = [...freeNew];
  const scores = new Map<New, Map<SaidNode, number>>();
  const pairs: { n: New; o: SaidNode; score: number }[] = [];
  for (const n of newOrder) {
    const own = new Map<SaidNode, number>();
    for (const [x, count] of counted(itemsOfNew(n))) {
      const list = holders.get(x);
      if (!list || list.length > MaxHolders) continue;
      for (const [o, c] of list) own.set(o, (own.get(o) ?? 0) + Math.min(c, count));
    }
    scores.set(n, own);
    for (const [o, score] of own) pairs.push({ n, o, score });
  }
  const rank = new Map(oldOrder.map((o, i) => [o, i]));
  const nth = new Map(newOrder.map((n, i) => [n, i]));
  pairs.sort((a, b) => b.score - a.score || rank.get(a.o)! - rank.get(b.o)! || nth.get(a.n)! - nth.get(b.n)!);
  const scoreOf = (n: New, o: SaidNode) => scores.get(n)!.get(o) ?? 0;
  /** Another as good was free too. */
  const unsure = (n: New, o: SaidNode) => {
    const score = scoreOf(n, o);
    for (const x of freeNew) if (x !== n && scoreOf(x, o) === score) return true;
    for (const x of freeOld) if (x !== o && scoreOf(n, x) === score) return true;
    return false;
  };
  const take = (n: New, o: SaidNode) => {
    // (one like it has the equal one: which of the two that was, only their order says)
    if (worth.get(o) === 2 && !guess && (matched.has(n.all) || unsure(n, o))) guess = true;
    pairUp(n, o);
  };
  for (const { n, o } of pairs) if (freeNew.has(n) && freeOld.has(o)) take(n, o);
  const left = [...freeOld];
  for (const n of [...freeNew]) {
    const o = left.shift();
    if (!o) break;
    take(n, o);
  }
  return guess;
}

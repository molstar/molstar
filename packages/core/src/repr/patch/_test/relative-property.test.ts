/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

// Relative refs follow moves (_spec/README.md "Patches", Refs follow a move or a rename), a seeded property: random
// trees holding relative and absolute refs, a random patch of moves, renames and removes. The oracle walks both trees
// itself (ids, `..` and `.` read from the ref's text here, no ref index, no resolveRelative): every ref whose holder
// stays names the same node after as before, by a uid each node carries, or names none exactly when its target was
// removed; and the inverse gives the root back. A quick representative and a medium sweep of 100× its seeds.

import { describe, expect, it } from 'vitest';
import { applyPatch, type Op, type Patch } from '../../patch.js';
import { address, hashNode, isAddressAtom, type Node, revisionOf } from '../../tree/index.js';
import { PatchConformanceLanguage } from '../conformance.js';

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

/** Every node's address by its uid (its id is its uid, so ids are unique across the tree). */
function addresses(root: Node): Map<string, string[]> {
  const out = new Map<string, string[]>([['root', []]]);
  const go = (n: Node, at: string[]) => {
    for (const c of n.children ?? []) {
      const a = [...at, c.id!];
      out.set(c.id!, a);
      go(c, a);
    }
  };
  go(root, []);
  return out;
}

/** The node at a path, by ids, or undefined. */
function at(root: Node, path: readonly string[]): Node | undefined {
  let n: Node | undefined = root;
  for (const id of path) n = n?.children?.find((c) => c.id === id);
  return n;
}

/** A ref's target path from its holder's path, read from its text here: `/a/b`, `.`, `./a`, `../../a`. */
function targetOf(text: string, holder: readonly string[]): string[] | undefined {
  if (text.startsWith('/')) return text === '/' ? [] : text.slice(1).split('/');
  const steps = text.split('/');
  const out = [...holder];
  let i = 0;
  if (steps[0] === '.') i = 1;
  else
    while (steps[i] === '..') {
      if (!out.length) return undefined;
      out.pop();
      i++;
    }
  return [...out, ...steps.slice(i)];
}

/** The text of a relative ref from `h` to `t`, minimal or through `extra` more levels up and down again. */
function relativeText(h: readonly string[], t: readonly string[], extra: number): string {
  let c = 0;
  while (c < h.length && c < t.length && h[c] === t[c]) c++;
  c = Math.max(0, c - extra);
  const up = h.length - c;
  const head = up === 0 ? ['.'] : Array.from({ length: up }, () => '..');
  return [...head, ...t.slice(c)].join('/');
}

/** A random tree of boxes, ids their uids, and refs in custom data: relative mostly, absolute some. */
function randomTree(next: Rng): Node {
  let uid = 0;
  const build = (depth: number): Node[] =>
    Array.from({ length: depth > 3 ? 0 : 1 + Math.floor(next() * 3) }, () => {
      const id = `n${uid++}`;
      const kids = next() < 0.7 ? build(depth + 1) : [];
      return { kind: 'box', id, ...(kids.length ? { children: kids } : {}) };
    });
  const root: Node = { kind: 'doc', children: build(0) };
  const addr = addresses(root);
  const uids = [...addr.keys()].filter((u) => u !== 'root');
  const refs = new Map<string, Record<string, ReturnType<typeof address>>>();
  for (let k = 0; k < 2 + Math.floor(next() * 6); k++) {
    const h = pick(next, uids);
    const t = pick(next, [...uids, 'root']);
    const text =
      next() < 0.8 ? relativeText(addr.get(h)!, addr.get(t)!, next() < 0.3 ? 1 : 0) : `/${addr.get(t)!.join('/')}`;
    const own = refs.get(h) ?? {};
    own[`r${k}`] = address(text);
    refs.set(h, own);
  }
  const place = (n: Node): Node => ({
    ...n,
    ...(refs.has(n.id!) ? { custom: refs.get(n.id!) } : {}),
    ...(n.children ? { children: n.children.map(place) } : {}),
  });
  return { ...root, children: root.children!.map(place) };
}

/** A random op valid on `root`: a move to another parent, a rename, or a remove; fresh ids never reused. */
function randomOp(next: Rng, root: Node, fresh: () => string): Op | undefined {
  const addr = addresses(root);
  const uids = [...addr.keys()].filter((u) => u !== 'root');
  if (!uids.length) return undefined;
  const n = addr.get(pick(next, uids))!;
  const r = next();
  if (r < 0.15) return { op: 'remove', at: n };
  if (r < 0.45) return { op: 'move', at: n, parent: n.slice(0, -1), place: { last: true }, rename: fresh() };
  const parents = [...addr.values()].filter((p) => !(p.length >= n.length && n.every((s, i) => p[i] === s)));
  const parent = pick(next, parents);
  return { op: 'move', at: n, parent, place: { last: true }, ...(next() < 0.3 ? { rename: fresh() } : {}) };
}

/** Each ref by its holder's uid and key, with the uid of the node it names (null for none). */
function named(root: Node, holders: Map<string, string>): Map<string, string | null> {
  const out = new Map<string, string | null>();
  const addr = addresses(root);
  const go = (n: Node) => {
    for (const [key, v] of Object.entries(n.custom ?? {})) {
      if (!isAddressAtom(v)) continue;
      const path = targetOf(v.text, addr.get(n.id!)!);
      const t = path && at(root, path);
      out.set(`${uidOf(n, holders)}\u0000${key}`, t ? uidOf(t, holders) : null);
    }
    n.children?.forEach(go);
  };
  go(root);
  return out;
}

/** A node's uid: its first id (a rename gives it a fresh id, mapped back). */
const uidOf = (n: Node, renamed: Map<string, string>) => (n.kind === 'doc' ? 'root' : (renamed.get(n.id!) ?? n.id!));

function check(seed: number) {
  const next = random(seed);
  const root = randomTree(next);
  const options = seed % 2 ? { language: PatchConformanceLanguage } : {};
  const loose = { ...options, allowDangling: true, allowRebind: true };
  // the ops, each valid where the ones before it leave the tree; renames recorded to map ids back to uids
  let fresh = 0;
  const renamed = new Map<string, string>();
  const ops: Op[] = [];
  let state = root;
  for (let k = 0; k < 1 + Math.floor(next() * 4); k++) {
    const op = randomOp(next, state, () => `m${seed}x${fresh++}`);
    if (!op) break;
    const r = applyPatch(state, { ops: [op] }, loose);
    if (!r.ok) continue;
    if (op.op === 'move' && op.rename) {
      const was = op.at[op.at.length - 1];
      renamed.set(op.rename, renamed.get(was) ?? was);
    }
    ops.push(op);
    state = r.root;
  }
  const patch: Patch = { ops };
  const r = applyPatch(root, patch, loose);
  expect(r.ok, `seed ${seed}`).toBe(true);
  if (!r.ok) return;
  const before = named(root, new Map());
  const after = named(r.root, renamed);
  const survivors = new Set([...addresses(r.root).keys()].map((id) => renamed.get(id) ?? id));
  for (const [site, target] of before) {
    const holder = site.split('\u0000')[0];
    if (!survivors.has(holder)) continue;
    const now = after.get(site);
    if (target === null || !survivors.has(target)) expect(now ?? null, `seed ${seed}: ${site} dangles`).toBe(null);
    else expect(now, `seed ${seed}: ${site} names the same node`).toBe(target);
  }
  // the inverse gives the root back
  if (r.changed) {
    const back = applyPatch(r.root, r.inverse!, { ...options, ...r.inverseNeeds });
    expect(back.ok && revisionOf(back.root), `seed ${seed}: the inverse`).toBe(revisionOf(root));
    expect(back.ok && hashNode(back.root)).toBe(hashNode(root));
  }
}

const QuickSeeds = 30;

describe('relative refs follow moves: a seeded property', () => {
  it(`holds on ${QuickSeeds} seeds`, () => {
    for (let seed = 1; seed <= QuickSeeds; seed++) check(seed);
  });

  it(`holds on ${QuickSeeds * 100} seeds`, { tags: ['medium'] }, () => {
    for (let seed = 1; seed <= QuickSeeds * 100; seed++) check(seed);
  });
});

/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

// Relative refs follow moves (_spec/patches.md "Patches", Relative refs), a seeded property: random trees holding
// relative and absolute refs (in custom data, an `any` param, a list of refs, a data form's args, and the values of
// stored patches' ops), a random patch of moves, renames and removes. The oracle walks both trees itself (ids, `..`
// and `.` read from the ref's text here, no ref index, no resolveRelative): every ref whose holder stays names the
// same node after as before, by a uid each node carries, or names none exactly when its target was removed; the inverse
// gives the root back, and for refs written minimal it sets nothing back (a move and its reverse give each ref back).
// Some seeds allow nothing (link integrity judges every op), some allow dangling and rebinding. A quick representative
// and a medium sweep of 100× its seeds.

import { describe, expect, it } from 'vitest';
import { applyPatch, type Op, type Patch, patchFromNode, patchLanguage, patchToNode } from '../../patch.js';
import {
  type AddressAtom,
  address,
  hashNode,
  isAddressAtom,
  type Node,
  revisionOf,
  type Value,
} from '../../tree/index.js';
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

/** Every node's address by its id (ids are unique across the tree; anonymous data forms have none). */
function addresses(root: Node): Map<string, string[]> {
  const out = new Map<string, string[]>([['root', []]]);
  const go = (n: Node, at: string[]) => {
    for (const c of n.children ?? []) {
      if (c.id === undefined) continue;
      const a = [...at, c.id];
      out.set(c.id, a);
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
function targetOf(text: string, holder: readonly string[] | undefined): string[] | undefined {
  if (text.startsWith('/')) return text === '/' ? [] : text.slice(1).split('/');
  if (!holder) return undefined;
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

interface Variant {
  readonly language: boolean;
  /** Relative refs written minimal only: the inverse sets nothing back. */
  readonly minimal: boolean;
  /** Dangling and rebinding allowed; else link integrity judges every op. */
  readonly loose: boolean;
}

/** A random tree of boxes, ids their uids, and refs: relative mostly, absolute some, at every kind of place. */
function randomTree(next: Rng, v: Variant): Node {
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
  const ref = (h: string, t: string, absolute = false) =>
    address(
      absolute || next() < 0.2
        ? `/${addr.get(t)!.join('/')}`
        : relativeText(addr.get(h)!, addr.get(t)!, !v.minimal && next() < 0.3 ? 1 : 0),
    );
  const edits = new Map<string, (n: Node) => Node>();
  const edit = (h: string, f: (n: Node) => Node) => {
    const g = edits.get(h);
    edits.set(h, g ? (n) => f(g(n)) : f);
  };
  for (let k = 0; k < 2 + Math.floor(next() * 6); k++) {
    const h = pick(next, uids);
    const t = pick(next, [...uids, 'root']);
    // a data form only without a language (the conformance language has none), a stored patch only with one
    const place = [0, 1, 2, v.language ? 4 : 3][Math.floor(next() * 4)];
    if (place === 0) edit(h, (n) => ({ ...n, custom: { ...n.custom, [`r${k}`]: ref(h, t) } }));
    else if (place === 1) edit(h, (n) => ({ ...n, params: { ...n.params, extra: { deep: [1, ref(h, t)] } } }));
    else if (place === 2) {
      const links = [ref(h, t), ref(h, pick(next, uids))];
      edit(h, (n) => ({ ...n, params: { ...n.params, links } }));
    } else if (place === 3) {
      // a data form's args: no address, so an absolute ref (a relative one there names nothing)
      const a = ref(h, t, true);
      edit(h, (n) => ({ ...n, children: [...(n.children ?? []), { kind: 'data', args: [a] }] }));
    } else {
      // a stored patch's op value: relative from the op's target
      const target = pick(next, uids);
      const value = ref(target, t);
      const step = patchToNode({ ops: [{ op: 'set', at: addr.get(target)!, key: 'see', value, where: 'custom' }] });
      edit(h, (n) => ({ ...n, params: { ...n.params, step } }));
    }
  }
  const place = (n: Node): Node => {
    const kids = n.children?.map((c) => (c.id === undefined ? c : place(c)));
    const own = { ...n, ...(kids ? { children: kids } : {}) };
    return edits.get(n.id!)?.(own) ?? own;
  };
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

/** The address atoms in a value, by their path (lists and records, never a node). */
function atomsIn(v: Value | undefined, path: string, out: [string, AddressAtom][]) {
  if (isAddressAtom(v)) out.push([path, v]);
  else if (Array.isArray(v)) v.forEach((x, i) => atomsIn(x, `${path}.${i}`, out));
  else if (v && typeof v === 'object' && !('kind' in v) && !ArrayBuffer.isView(v))
    for (const [k, x] of Object.entries(v)) atomsIn(x as Value, `${path}.${k}`, out);
}

/**
 * Each ref by its holder's uid and place, with the uid of the node it names (null for none): a node's params and
 * custom data from the node, its data forms' args from the root (absolute only), a stored op's value from its target.
 */
function named(root: Node, renamed: Map<string, string>): Map<string, string | null> {
  const out = new Map<string, string | null>();
  const addr = addresses(root);
  const uid = (n: Node) => (n.kind === 'doc' ? 'root' : (renamed.get(n.id!) ?? n.id!));
  const name = (key: string, text: string, holder: readonly string[] | undefined) => {
    const path = targetOf(text, holder);
    const t = path && at(root, path);
    out.set(key, t ? uid(t) : null);
  };
  const go = (n: Node) => {
    const atoms: [string, AddressAtom][] = [];
    const { step, ...params } = n.params ?? {};
    atomsIn(params, 'params', atoms);
    atomsIn(n.custom, 'custom', atoms);
    for (const [p, a] of atoms) name(`${uid(n)} ${p}`, a.text, addr.get(n.id ?? 'root'));
    n.children?.forEach((c, i) => {
      if (c.id !== undefined) return go(c);
      const args: [string, AddressAtom][] = [];
      c.args?.forEach((x, j) => atomsIn(x, `args${i}.${j}`, args));
      for (const [p, a] of args) name(`${uid(n)} ${p}`, a.text, undefined);
    });
    const op = step ? patchFromNode(step as Node).patch?.ops[0] : undefined;
    if (op?.op === 'set' && isAddressAtom(op.value)) {
      const target = at(root, op.at);
      name(`${uid(n)} step`, op.value.text, target ? op.at : undefined);
      out.set(`${uid(n)} step at`, target ? uid(target) : null);
    }
  };
  go(root);
  return out;
}

const languages = (id: string) => (id === 'pc.patch' ? patchLanguage(PatchConformanceLanguage) : undefined);

function check(seed: number) {
  const next = random(seed);
  const v: Variant = { language: seed % 2 === 1, minimal: seed % 3 === 0, loose: seed % 4 !== 1 };
  const root = randomTree(next, v);
  const options = v.language ? { language: PatchConformanceLanguage, validate: { languages } } : {};
  const applying = v.loose ? { ...options, allowDangling: true, allowRebind: true } : options;
  // the ops, each valid where the ones before it leave the tree; renames recorded to map ids back to uids
  let fresh = 0;
  const renamed = new Map<string, string>();
  const ops: Op[] = [];
  let state = root;
  for (let k = 0; k < 1 + Math.floor(next() * 4); k++) {
    const op = randomOp(next, state, () => `m${seed}x${fresh++}`);
    if (!op) break;
    const r = applyPatch(state, { ops: [op] }, applying);
    if (!r.ok) continue;
    if (op.op === 'move' && op.rename) {
      const was = op.at[op.at.length - 1];
      renamed.set(op.rename, renamed.get(was) ?? was);
    }
    ops.push(op);
    state = r.root;
  }
  const patch: Patch = { ops };
  const r = applyPatch(root, patch, applying);
  expect(r.ok, `seed ${seed}: ${r.ok ? '' : r.issues.map((i) => i.code).join()}`).toBe(true);
  if (!r.ok) return;
  const before = named(root, new Map());
  const after = named(r.root, renamed);
  const survivors = new Set([...addresses(r.root).keys()].map((id) => renamed.get(id) ?? id));
  for (const [site, target] of before) {
    const holder = site.split(' ')[0];
    if (!survivors.has(holder) || site.endsWith(' step at')) continue;
    // a stored op's value is judged while its target stands
    if (site.endsWith(' step') && !survivors.has(before.get(`${holder} step at`) ?? '')) continue;
    const now = after.get(site);
    if (target === null || !survivors.has(target)) expect(now ?? null, `seed ${seed}: ${site} dangles`).toBe(null);
    else expect(now, `seed ${seed}: ${site} names the same node`).toBe(target);
  }
  if (!r.changed) return;
  // the inverse gives the root back; for minimal refs it sets nothing back
  if (v.minimal)
    expect(
      r.inverse!.ops.filter((o) => o.op === 'set'),
      `seed ${seed}: the inverse sets back`,
    ).toEqual([]);
  const back = applyPatch(r.root, r.inverse!, { ...options, ...r.inverseNeeds });
  expect(back.ok && revisionOf(back.root), `seed ${seed}: the inverse`).toBe(revisionOf(root));
  expect(back.ok && hashNode(back.root)).toBe(hashNode(root));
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

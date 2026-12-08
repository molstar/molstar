/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

// Link integrity through uses (_spec/patches.md "Patches", Link integrity), a seeded property: random defs (groups and
// leaves, nested uses of earlier defs, exposed names), hosts holding uses with overrides (`set` and `insert` ops by id
// path or exposed name), refs through the uses (to root children, exposed descendants, inserted nodes, nodes of nested
// instances) and by exposed name; then one edit of a def: a rename, a move inside the body, a remove, or its exposed
// names unset.
//
// The oracle shares no code with the ref index, the skeleton or the patch work: every written node carries a uid, its
// own expansion places each use's def body under the use (nested uses by their own), applies each override at the node
// it named in the tree before the edit (by uid), and reads the surface by the design's rule (the root's children, the
// exposed nodes, what an override inserted, a nested use's surface through a use on it). A ref is the node it names, by
// the uids of the uses it passes and its own. The edit applies when every ref, every override's target and every
// exposed name's target still exists, on the surface; then each ref, as rewritten, names the same node. Otherwise it is
// refused. A quick representative and a medium sweep of 100× its seeds.

import { describe, expect, it } from 'vitest';
import { applyPatch, type Op } from '../../patch.js';
import { normalize, validate } from '../../schema/index.js';
import { address, type Node, parseAddress, type Value } from '../../tree/index.js';
import { PatchDefsLanguage as L } from '../conformance-defs.js';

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
const Ids = ['a', 'b', 'c', 'g', 'k'];

const uidOf = (n: Node) => (n.custom as { uid: string }).uid;

/** A generated case: the tree, its refs by where they are, and the edit. */
interface Gen {
  readonly root: Node;
  readonly edit: Op;
}

function generate(next: Rng): Gen | undefined {
  let uid = 0;
  const mark = (n: Omit<Node, 'custom'>): Node => ({ ...n, custom: { uid: `n${uid++}` } }) as Node;
  const defs: Node[] = [];
  const count = 1 + Math.floor(next() * 4);
  for (let i = 0; i < count; i++) {
    const body = (depth: number, id: string): Node => {
      const kids: Node[] = [];
      if (depth > 0)
        for (let k = Math.floor(next() * 4); k > 0; k--) {
          const free = Ids.filter((x) => !kids.some((c) => c.id === x));
          if (!free.length) break;
          const cid = pick(next, free);
          const r = next();
          if (r < 0.35 && i > 0)
            kids.push(mark({ kind: 'use', id: cid, params: { def: address(`/defs/d${Math.floor(next() * i)}`) } }));
          else if (r < 0.5) kids.push(mark({ kind: 'leaf', id: cid }));
          else kids.push(body(depth - 1, cid));
        }
      return mark({ kind: 'group', id, ...(kids.length ? { children: kids } : {}) });
    };
    let root = body(3, 'r');
    // exposed names: own body nodes below the root
    const paths: string[][] = [];
    const walk = (n: Node, at: string[]) => {
      for (const c of n.children ?? []) {
        paths.push([...at, c.id!]);
        if (c.kind === 'group') walk(c, [...at, c.id!]);
      }
    };
    walk(root, []);
    if (paths.length && next() < 0.7) {
      const exposes: Record<string, Value> = {};
      for (const name of ['p', 'q']) if (next() < 0.6) exposes[name] = address(`./${pick(next, paths).join('/')}`);
      if (Object.keys(exposes).length) root = { ...root, params: { exposes } };
    }
    defs.push(mark({ kind: 'def', id: `d${i}`, children: [root] }));
  }
  const hosts: Node[] = [];
  for (const h of ['h0', 'h1']) {
    const uses: Node[] = [];
    for (const u of ['u', 'v'])
      if (!uses.length || next() < 0.5)
        uses.push(mark({ kind: 'use', id: u, params: { def: address(`/defs/d${Math.floor(next() * count)}`) } }));
    hosts.push(mark({ kind: 'group', id: h, children: uses }));
  }
  let root: Node = { kind: 'doc', children: [{ kind: 'defs', id: 'defs', children: defs }, ...hosts] };
  // overrides: set and insert ops, at nodes of the bare instance on its surface
  let ins = 0;
  root = mapUses(root, (use) => {
    const inst = expand(root, use, new Map(), new Map(), '');
    if (!inst) return use;
    const surf = surfaceOf(inst, new Map());
    const targets = [...surf.values()].filter((t) => t.node.kind !== 'leaf' || next() < 0.5);
    const ops: Node[] = [];
    for (let k = Math.floor(next() * 3); k > 0 && targets.length; k--) {
      const t = pick(next, targets);
      const text = t.name && next() < 0.5 ? `./(exposed ${t.name})` : `./${t.path.join('/')}`;
      if (t.node.kind === 'leaf' || next() < 0.4)
        ops.push({ kind: 'set', params: { at: text, key: 'label', value: 'x' } });
      else {
        const id = `i${ins++}`;
        ops.push({ kind: 'insert', params: { parent: text, last: true, node: mark({ kind: 'leaf', id }) } });
      }
    }
    return ops.length ? { ...use, params: { ...use.params, set: { kind: 'patch', children: ops } } } : use;
  });
  // refs through the uses and by exposed name
  root = {
    ...root,
    children: root.children!.map((h) => {
      if (h.kind !== 'group') return h;
      const refs: Value[] = [];
      for (const use of h.children ?? []) {
        const meta = oracleMeta(root);
        const inst = expand(root, use, meta.exposes, meta.ops, '');
        if (!inst) continue;
        const surf = [...surfaceOf(inst, meta.exposes).values()];
        for (let k = Math.floor(next() * 3); k > 0 && surf.length; k--)
          refs.push(address(`/${h.id}/${use.id}/${pick(next, surf).path.join('/')}`));
        const names = [...(meta.exposes.get(defOf(root, use)?.id ?? '') ?? new Map()).keys()];
        if (names.length && next() < 0.5) refs.push(address(`/${h.id}/${use.id}/(exposed ${pick(next, names)})`));
      }
      return refs.length ? { ...h, params: { extra: refs } } : h;
    }),
  };
  // one edit of a def's body
  const bodies: { def: string; path: string[]; node: Node }[] = [];
  for (const d of defs) {
    const go = (n: Node, at: string[]) => {
      for (const c of n.children ?? []) {
        bodies.push({ def: d.id!, path: [...at, c.id!], node: c });
        if (c.kind === 'group') go(c, [...at, c.id!]);
      }
    };
    go(resolveIds(root, ['defs', d.id!, 'r'])!, ['defs', d.id!, 'r']);
  }
  if (!bodies.length) return undefined;
  // mostly a node a ref or an override names, or one above it
  const named = new Set<string>();
  const meta = oracleMeta(root);
  for (const list of meta.ops.values()) for (const o of list) named.add(o.target.split('|').pop()!);
  for (const h of root.children!.slice(1))
    for (const a of (h.params?.extra ?? []) as { pattern: { segments: (string | Node)[] } }[]) {
      const use = h.children!.find((u) => u.id === a.pattern.segments[1])!;
      const inst = expand(root, use, meta.exposes, meta.ops, '');
      const ids = a.pattern.segments.slice(2);
      if (inst && ids.every((x) => typeof x === 'string')) {
        let e: E | undefined = inst;
        for (const id of ids as string[]) {
          e = e?.children.find((c) => c.id === id);
          if (e) named.add(e.uid);
        }
      }
    }
  const near = bodies.filter((x) => named.has(uidOf(x.node)));
  const b = near.length && next() < 0.75 ? pick(next, near) : pick(next, bodies);
  const kind = pick(next, ['rename', 'rename', 'move', 'move', 'remove', 'unset'] as const);
  let edit: Op;
  if (kind === 'rename')
    edit = {
      op: 'move',
      at: b.path,
      parent: b.path.slice(0, -1),
      place: { last: true },
      rename: `z${Math.floor(next() * 9)}`,
    };
  else if (kind === 'move') {
    const groups = bodies.filter(
      (x) =>
        x.def === b.def &&
        x.node.kind === 'group' &&
        !isUnder(x.path, b.path) &&
        !x.node.children?.some((c) => c.id === b.node.id),
    );
    const parents = [
      ...groups.map((g) => g.path),
      ...(['defs', b.def, 'r'].join() !== b.path.slice(0, -1).join() ? [['defs', b.def, 'r']] : []),
    ];
    const p = parents.length ? pick(next, parents) : undefined;
    // no other parent for it, or one holding its id: renamed instead
    if (!p || resolveIds(root, p)?.children?.some((c) => c.id === b.node.id && c !== b.node))
      edit = { op: 'move', at: b.path, parent: b.path.slice(0, -1), place: { last: true }, rename: 'z9' };
    else edit = { op: 'move', at: b.path, parent: p, place: { last: true } };
  } else if (kind === 'remove') edit = { op: 'remove', at: b.path };
  else edit = { op: 'unset', at: ['defs', b.def, 'r'], key: 'exposes' };
  return { root, edit };
}

const isUnder = (a: readonly string[], p: readonly string[]) => p.length <= a.length && p.every((x, i) => a[i] === x);

function resolveIds(root: Node, ids: readonly string[]): Node | undefined {
  let n: Node | undefined = root;
  for (const id of ids) n = n?.children?.find((c) => c.id === id);
  return n;
}

function mapUses(root: Node, f: (use: Node) => Node): Node {
  return {
    ...root,
    children: root.children!.map((h) =>
      h.kind === 'group' ? { ...h, children: (h.children ?? []).map((u) => (u.kind === 'use' ? f(u) : u)) } : h,
    ),
  };
}

const defOf = (root: Node, use: Node): Node | undefined => {
  const p = (use.params!.def as { pattern: { segments: string[] } }).pattern.segments;
  const d = resolveIds(root, p);
  return d?.kind === 'def' ? d : undefined;
};

// ---- the oracle: an expansion by uids ----

/** A node of an expansion: its id, its key (the uids of the uses it sits in, then its own), its kind. */
interface E {
  readonly id: string;
  readonly key: string;
  readonly uid: string;
  readonly kind: string;
  readonly children: E[];
  /** At a use's place: its def's id and the key prefix of its own nodes. */
  readonly inst?: { readonly def: string; readonly ctx: string };
  /** Inserted by the override of the instance whose ctx this is. */
  readonly insertedBy?: string;
}

/** Each def's exposed names (by id) to the uid of their node; each use's override ops (by uid), at their target's key. */
type Exposes = Map<string, Map<string, string>>;
type Ops = Map<string, { kind: 'set' | 'insert'; target: string; leaf?: Node; name?: string }[]>;

/** A use's instance: its def's body root under its id, nested uses expanded, its override ops applied by key. */
function expand(root: Node, use: Node, exposes: Exposes, ops: Ops, outer: string): E | undefined {
  const def = defOf(root, use);
  if (!def) return undefined;
  const body = def.children![0];
  const ctx = `${outer}/${uidOf(use)}`;
  const build = (n: Node, c: string): E | undefined => {
    if (n.kind === 'use') return expand(root, n, exposes, ops, c);
    const kids: E[] = [];
    for (const k of n.children ?? []) {
      const e = build(k, c);
      if (e) kids.push(e);
    }
    return { id: n.id!, key: `${c}|${uidOf(n)}`, uid: uidOf(n), kind: n.kind, children: kids };
  };
  const kids: E[] = [];
  for (const k of body.children ?? []) {
    const e = build(k, ctx);
    if (e) kids.push(e);
  }
  const inst: E = {
    id: use.id!,
    key: `${outer}|${uidOf(use)}`,
    uid: uidOf(use),
    kind: body.kind,
    children: kids,
    inst: { def: def.id!, ctx },
  };
  for (const o of ops.get(uidOf(use)) ?? []) {
    const t = findKey(inst, o.target);
    if (!t || o.kind !== 'insert' || t.children.some((c) => c.id === o.leaf!.id)) continue;
    t.children.push({
      id: o.leaf!.id!,
      key: `${ctx}|${uidOf(o.leaf!)}`,
      uid: uidOf(o.leaf!),
      kind: 'leaf',
      children: [],
      insertedBy: ctx,
    });
  }
  return inst;
}

function findKey(e: E, key: string): E | undefined {
  if (e.key === key) return e;
  for (const c of e.children) {
    const f = findKey(c, key);
    if (f) return f;
  }
  return undefined;
}

function findPath(e: E, ids: readonly string[]): E | undefined {
  let n: E | undefined = e;
  for (const id of ids) n = n?.children.find((c) => c.id === id);
  return n;
}

/** The surface of an instance, by key: the node, its ids from the instance's root, the exposed name it has (level 1). */
function surfaceOf(inst: E, exposes: Exposes) {
  const out = new Map<string, { node: E; path: string[]; name?: string }>();
  const paths = new Map<E, string[]>();
  const index = (e: E, at: string[]) => {
    paths.set(e, at);
    for (const c of e.children) index(c, [...at, c.id]);
  };
  index(inst, []);
  const add = (e: E, name?: string) => {
    if (!out.has(e.key)) out.set(e.key, { node: e, path: paths.get(e)!, ...(name ? { name } : {}) });
    else if (name && !out.get(e.key)!.name) out.set(e.key, { ...out.get(e.key)!, name });
  };
  const visit = (i: E, top: boolean) => {
    for (const c of i.children) {
      add(c);
      if (c.inst) visit(c, false);
    }
    for (const [name, uid] of exposes.get(i.inst!.def) ?? new Map<string, string>()) {
      const e = findKey(i, `${i.inst!.ctx}|${uid}`);
      if (!e) continue;
      add(e, top ? name : undefined);
      if (e.inst) visit(e, false);
    }
    const inserted = (e: E) => {
      for (const c of e.children) {
        // what its override inserted, a nested instance's content too
        if (c.insertedBy === i.inst!.ctx) add(c);
        inserted(c);
      }
    };
    inserted(i);
  };
  visit(inst, true);
  return out;
}

/** The oracle's reading of a tree: each def's exposed names and each use's override ops, by uid and key. */
function oracleMeta(root: Node) {
  const exposes: Exposes = new Map();
  for (const d of resolveIds(root, ['defs'])!.children ?? []) {
    const body = d.children![0];
    const names = new Map<string, string>();
    const r = body.params?.exposes as Record<string, { pattern: { segments: string[] } }> | undefined;
    for (const [name, a] of Object.entries(r ?? {})) {
      const n = resolveIds(body, a.pattern.segments);
      if (n) names.set(name, uidOf(n));
    }
    exposes.set(d.id!, names);
  }
  const ops: Ops = new Map();
  for (const h of root.children!.slice(1))
    for (const use of h.children ?? []) {
      const set = use.params?.set as Node | undefined;
      if (!set) continue;
      const list: { kind: 'set' | 'insert'; target: string; leaf?: Node; name?: string }[] = [];
      const bare = expand(root, use, exposes, new Map(), '')!;
      for (const o of set.children ?? []) {
        const text = (o.params!.at ?? o.params!.parent) as string;
        const t = targetOf(bare, text, exposes);
        const name = /^\.\/\(exposed (\w+)\)$/.exec(text)?.[1];
        list.push({
          kind: o.kind as 'set',
          target: t?.key ?? '?',
          ...(o.kind === 'insert' ? { leaf: o.params!.node as Node } : {}),
          ...(name ? { name } : {}),
        });
      }
      ops.set(uidOf(use), list);
    }
  return { exposes, ops };
}

/** An override's address read in an instance (ids, or an exposed name last). */
function targetOf(inst: E, text: string, exposes: Exposes): E | undefined {
  const m = /^\.\/\(exposed (\w+)\)$/.exec(text);
  if (m) {
    const uid = exposes.get(inst.inst!.def)?.get(m[1]);
    return uid ? findKey(inst, `${inst.inst!.ctx}|${uid}`) : undefined;
  }
  const p = parseAddress(text, { relative: true }).pattern!;
  return findPath(inst, p.segments as string[]);
}

/** The edit applied by the oracle: to the tree by ids, and to its reading (exposed names cleared by an unset). */
function naive(root: Node, edit: Op, meta: ReturnType<typeof oracleMeta>): Node {
  const exposes: Exposes = new Map([...meta.exposes].map(([k, v]) => [k, new Map(v)]));
  const at = (edit as { at: string[] }).at;
  const take = (n: Node, ids: readonly string[], f: (parent: Node, i: number) => Node): Node => {
    if (ids.length === 1) {
      const i = n.children!.findIndex((c) => c.id === ids[0]);
      return f(n, i);
    }
    return { ...n, children: n.children!.map((c) => (c.id === ids[0] ? take(c, ids.slice(1), f) : c)) };
  };
  let out = root;
  if (edit.op === 'unset') exposes.get(at[1])!.clear();
  else if (edit.op === 'remove')
    out = take(root, at, (p, i) => ({ ...p, children: p.children!.filter((_, j) => j !== i) }));
  else if (edit.op === 'move') {
    const node = resolveIds(root, at)!;
    const moved = { ...node, id: edit.rename ?? node.id };
    out = take(root, at, (p, i) => ({ ...p, children: p.children!.filter((_, j) => j !== i) }));
    const put = (n: Node, ids: readonly string[]): Node =>
      ids.length === 0
        ? { ...n, children: [...(n.children ?? []), moved] }
        : { ...n, children: n.children!.map((c) => (c.id === ids[0] ? put(c, ids.slice(1)) : c)) };
    out = put(out, edit.parent);
  }
  meta.exposes = exposes;
  return out;
}

// ---- the property ----

type Ref = {
  readonly host: string;
  readonly index: number;
  readonly use: string;
  readonly key?: string;
  readonly name?: string;
};

function check(seed: number): 'applied' | 'refused' | 'skipped' {
  const next = random(seed);
  const g = generate(next);
  if (!g) return 'skipped';
  const root = normalize(L, g.root);
  if (validate(L, root).some((i) => i.severity === 'error')) return 'skipped';
  const meta = oracleMeta(root);
  // the refs and override targets before, by key
  const refs: Ref[] = [];
  const instances = new Map<string, E>();
  for (const h of root.children!.slice(1)) {
    for (const use of h.children ?? [])
      instances.set(`${h.id}/${use.id}`, expand(root, use, meta.exposes, meta.ops, '')!);
    ((h.params?.extra ?? []) as { pattern: { segments: (string | Node)[] } }[]).forEach((a, index) => {
      const segs = a.pattern.segments;
      const use = segs[1] as string;
      const inst = instances.get(`${h.id}/${use}`)!;
      if (typeof segs[2] !== 'string') refs.push({ host: h.id!, index, use, name: String((segs[2] as Node).args![0]) });
      else refs.push({ host: h.id!, index, use, key: findPath(inst, segs.slice(2) as string[])!.key });
    });
  }
  const before = new Map(meta.exposes);
  const edited = naive(root, g.edit, meta);
  const after = new Map<string, E | undefined>();
  for (const h of edited.children!.slice(1))
    for (const use of h.children ?? []) after.set(`${h.id}/${use.id}`, expand(edited, use, meta.exposes, meta.ops, ''));
  // what must hold for the edit to apply: every ref, override target and exposed node still there, on the surface
  let expectOk = true;
  for (const r of refs) {
    const inst = after.get(`${r.host}/${r.use}`);
    const surf = inst ? surfaceOf(inst, meta.exposes) : new Map();
    if (r.key !== undefined && !surf.has(r.key)) expectOk = false;
    if (r.name !== undefined) {
      const uid = meta.exposes.get(inst?.inst?.def ?? '')?.get(r.name);
      if (!uid || !inst || !findKey(inst, `${inst.inst!.ctx}|${uid}`)) expectOk = false;
    }
  }
  for (const h of edited.children!.slice(1))
    for (const use of h.children ?? []) {
      const inst = after.get(`${h.id}/${use.id}`);
      const surf = inst ? surfaceOf(inst, meta.exposes) : new Map();
      for (const o of meta.ops.get(uidOf(use)) ?? []) {
        if (!surf.has(o.target)) expectOk = false;
        // an op by exposed name needs the name still to name its node
        if (o.name !== undefined && meta.exposes.get(inst?.inst?.def ?? '')?.get(o.name) === undefined)
          expectOk = false;
      }
    }
  // an exposed name's node removed: the map's ref dangles
  for (const [def, names] of before) {
    const d = resolveIds(edited, ['defs', def])!;
    const uids = new Set<string>();
    const go = (n: Node) => {
      uids.add(uidOf(n));
      for (const c of n.children ?? []) go(c);
    };
    go(d);
    for (const uid of names.values())
      if (g.edit.op !== 'unset' || g.edit.at[1] !== def) if (!uids.has(uid)) expectOk = false;
  }
  const r = applyPatch(root, { ops: [g.edit] }, { language: L });
  const why = `seed ${seed}: ${JSON.stringify(g.edit)} ${r.issues.map((i) => `${i.code} ${(i.path ?? []).join('.')}`).join('; ')}`;
  if (!expectOk) {
    expect(r.ok, why).toBe(false);
    for (const i of r.issues.filter((x) => x.severity === 'error'))
      expect(['repr.patch.dangling', 'repr.patch.rebound', 'repr.schema.def.surface'], why).toContain(i.code);
    return 'refused';
  }
  expect(r.ok, why).toBe(true);
  if (!r.ok) return 'refused';
  // each ref, as rewritten, names the node it named
  for (const ref of refs) {
    const h = resolveIds(r.root, [ref.host])!;
    const a = (h.params!.extra as { text: string; pattern: { segments: (string | Node)[] } }[])[ref.index];
    if (ref.name !== undefined) {
      expect(a.text, why).toBe(`/${ref.host}/${ref.use}/(exposed ${ref.name})`);
      continue;
    }
    const inst = after.get(`${ref.host}/${ref.use}`)!;
    expect(a.pattern.segments.slice(0, 2), why).toEqual([ref.host, ref.use]);
    expect(findPath(inst, a.pattern.segments.slice(2) as string[])?.key, `${why} ${a.text}`).toBe(ref.key);
  }
  // each override, as rewritten, names the node it named
  for (const h of r.root.children!.slice(1))
    for (const use of h.children ?? []) {
      const set = use.params?.set as Node | undefined;
      if (!set) continue;
      const bare = expand(edited, use, meta.exposes, new Map(), '')!;
      (set.children ?? []).forEach((o, i) => {
        const text = String(o.params!.at ?? o.params!.parent);
        expect(targetOf(bare, text, meta.exposes)?.key, `${why} ${text}`).toBe(meta.ops.get(uidOf(use))![i].target);
      });
    }
  return 'applied';
}

const QuickSeeds = 60;

describe('link integrity through uses, against an expansion by uids: a seeded property', () => {
  it(`holds on ${QuickSeeds} seeds, both outcomes`, () => {
    const seen = { applied: 0, refused: 0, skipped: 0 };
    for (let seed = 1; seed <= QuickSeeds; seed++) seen[check(seed)]++;
    expect(seen.applied).toBeGreaterThan(QuickSeeds / 6);
    expect(seen.refused).toBeGreaterThan(QuickSeeds / 10);
    expect(seen.skipped).toBeLessThan(QuickSeeds / 3);
  });

  it(`holds on ${QuickSeeds * 100} seeds`, { tags: ['medium'] }, () => {
    for (let seed = 1; seed <= QuickSeeds * 100; seed++) check(seed);
  });
});

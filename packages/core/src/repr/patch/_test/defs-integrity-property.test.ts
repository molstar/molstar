/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

// Link integrity through uses (_spec/patches.md "Patches", Link integrity), a seeded property: random defs (groups and
// leaves, nested uses of earlier defs and of a resolver's def, chains: a body root that is a use, exposed names, nested
// exposures `./x/(exposed y)`), hosts holding uses and a use in a slot, with overrides (`set` and `insert` ops by id
// path or exposed name, a `set` value a relative ref to another node of the instance), refs through the uses (to root
// children, exposed descendants, inserted nodes, nodes of nested instances) and by exposed name; then an edit of one or
// two ops on the defs: a rename, a move inside the body, a remove, its exposed names unset, and after a remove or a move
// another node put at the old id (an insert, a move renamed to it: a rebind).
//
// The oracle shares no code with the ref index, the skeleton or the patch work: every written node carries a uid, its
// own expansion places each use's def body under the use (nested uses by their own, a chain by its inner def), applies
// each override at the node it named in the tree before the edit (by uid), and reads the surface by the design's rule
// (the root's children, the exposed nodes, what an override inserted, a nested use's surface through a use on it). A
// ref is the node it names, by the uids of the uses it passes and its own. The edit applies when every ref, every
// override's target and value and every exposed name's target still exists, on the surface; then each ref, as
// rewritten, names the same node. Otherwise it is refused. A quick representative and a medium sweep of 100× its seeds.

import { describe, expect, it } from 'vitest';
import { applyPatch, type Op } from '../../patch.js';
import type { DefResolver } from '../../schema/index.js';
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
const mark = (n: Omit<Node, 'custom'>, uid: string): Node => ({ ...n, custom: { uid } }) as Node;

/** The resolver's def, `/lib/t`: r → a, g → b; it exposes `p` → ./g/b. Never edited. */
const Lib: Node = mark(
  {
    kind: 'def',
    id: 't',
    children: [
      mark(
        {
          kind: 'group',
          id: 'r',
          params: { exposes: { p: address('./g/b') } },
          children: [
            mark({ kind: 'leaf', id: 'a' }, 'L2'),
            mark({ kind: 'group', id: 'g', children: [mark({ kind: 'leaf', id: 'b' }, 'L4')] }, 'L3'),
          ],
        },
        'L1',
      ),
    ],
  },
  'L0',
);
const LibKey = 'lib/t';
const resolve: DefResolver = (a) => (a.join('/') === LibKey ? { def: Lib, hash: 'lib-t' } : undefined);
const options = { language: L, validate: { resolve } };

/** A generated case: the tree and the edit's ops. */
interface Gen {
  readonly root: Node;
  readonly ops: readonly Op[];
}

/** The uses of the hosts: each host's own (`h0/u`) and the one in h2's slot (`h2/~`), by the key the oracle reads. */
function usesOf(root: Node): { readonly key: string; readonly use: Node }[] {
  const out: { key: string; use: Node }[] = [];
  for (const h of root.children!.slice(1)) {
    for (const u of h.children ?? []) if (u.kind === 'use') out.push({ key: `${h.id}/${u.id}`, use: u });
    const s = h.params?.slot;
    if (s && (s as Node).kind === 'use') out.push({ key: `${h.id}/~`, use: s as Node });
  }
  return out;
}

function mapUses(root: Node, f: (use: Node, slot: boolean) => Node): Node {
  return {
    ...root,
    children: root.children!.map((h) => {
      if (h.kind !== 'group') return h;
      const s = h.params?.slot;
      const slot = s && (s as Node).kind === 'use' ? f(s as Node, true) : undefined;
      return {
        ...h,
        ...(slot ? { params: { ...h.params, slot } } : {}),
        ...(h.children ? { children: h.children.map((u) => (u.kind === 'use' ? f(u, false) : u)) } : {}),
      };
    }),
  };
}

/** The relative address from the node at `from` to the node at `to` (ids from one instance's root). */
function relative(from: readonly string[], to: readonly string[]): string {
  let c = 0;
  while (c < from.length && c < to.length && from[c] === to[c]) c++;
  const up = from.length - c;
  const rest = to.slice(c);
  if (!up) return rest.length ? `./${rest.join('/')}` : '.';
  return [...Array(up).fill('..'), ...rest].join('/');
}

function generate(next: Rng): Gen | undefined {
  let uid = 0;
  const marked = (n: Omit<Node, 'custom'>): Node => mark(n, `n${uid++}`);
  const defs: Node[] = [];
  /** The names each def exposes, as generated (a chain's its inner def's). */
  const names = new Map<string, string[]>([[LibKey, ['p']]]);
  const count = 1 + Math.floor(next() * 4);
  for (let i = 0; i < count; i++) {
    const target = () => (next() < 0.1 ? `/${LibKey}` : `/defs/d${Math.floor(next() * i)}`);
    if (i > 0 && next() < 0.15) {
      // a chain: the body root is a use of an earlier def
      const t = target();
      defs.push(
        marked({ kind: 'def', id: `d${i}`, children: [marked({ kind: 'use', id: 'r', params: { def: address(t) } })] }),
      );
      names.set(`d${i}`, names.get(t === `/${LibKey}` ? LibKey : t.split('/')[2]) ?? []);
      continue;
    }
    const body = (depth: number, id: string): Node => {
      const kids: Node[] = [];
      if (depth > 0)
        for (let k = Math.floor(next() * 4); k > 0; k--) {
          const free = Ids.filter((x) => !kids.some((c) => c.id === x));
          if (!free.length) break;
          const cid = pick(next, free);
          const r = next();
          if (r < 0.35 && i > 0) kids.push(marked({ kind: 'use', id: cid, params: { def: address(target()) } }));
          else if (r < 0.5) kids.push(marked({ kind: 'leaf', id: cid }));
          else kids.push(body(depth - 1, cid));
        }
      return marked({ kind: 'group', id, ...(kids.length ? { children: kids } : {}) });
    };
    let root = body(3, 'r');
    // exposed names: own body nodes below the root, or a name a nested use exposes
    const paths: { path: string[]; node: Node }[] = [];
    const walk = (n: Node, at: string[]) => {
      for (const c of n.children ?? []) {
        paths.push({ path: [...at, c.id!], node: c });
        if (c.kind === 'group') walk(c, [...at, c.id!]);
      }
    };
    walk(root, []);
    const own: string[] = [];
    if (paths.length && next() < 0.7) {
      const exposes: Record<string, Value> = {};
      for (const name of ['p', 'q'])
        if (next() < 0.6) {
          const t = pick(next, paths);
          const inner =
            t.node.kind === 'use'
              ? names.get(
                  (t.node.params!.def as { text: string }).text === `/${LibKey}`
                    ? LibKey
                    : (t.node.params!.def as { text: string }).text.split('/')[2],
                )
              : undefined;
          const nested = inner?.length && next() < 0.5 ? pick(next, inner) : undefined;
          exposes[name] = address(`./${t.path.join('/')}${nested ? `/(exposed ${nested})` : ''}`);
          own.push(name);
        }
      if (Object.keys(exposes).length) root = { ...root, params: { exposes } };
    }
    names.set(`d${i}`, own);
    defs.push(marked({ kind: 'def', id: `d${i}`, children: [root] }));
  }
  const hosts: Node[] = [];
  const anyDef = () => (next() < 0.1 ? `/${LibKey}` : `/defs/d${Math.floor(next() * count)}`);
  for (const h of ['h0', 'h1']) {
    const uses: Node[] = [];
    for (const u of ['u', 'v'])
      if (!uses.length || next() < 0.5) uses.push(marked({ kind: 'use', id: u, params: { def: address(anyDef()) } }));
    hosts.push(marked({ kind: 'group', id: h, children: uses }));
  }
  // a use held in a slot: named by its host and an exposed step only
  if (next() < 0.4)
    hosts.push(
      marked({
        kind: 'group',
        id: 'h2',
        params: { slot: marked({ kind: 'use', id: 's', params: { def: address(anyDef()) } }) },
      }),
    );
  let root: Node = { kind: 'doc', children: [{ kind: 'defs', id: 'defs', children: defs }, ...hosts] };
  // overrides: set and insert ops, at nodes of the bare instance on its surface; a set value a relative ref
  let ins = 0;
  const empty = oracleMeta(root);
  root = mapUses(root, (use, slot) => {
    const inst = expand(root, use, empty.exposes, new Map(), '');
    if (!inst) return use;
    const surf = [...surfaceOf(inst, empty.exposes).values()];
    const targets = surf.filter((t) => t.node.kind !== 'leaf' || next() < 0.5);
    const ops: Node[] = [];
    for (let k = Math.floor(next() * 3); k > 0 && targets.length; k--) {
      const t = pick(next, targets);
      const byName = t.name && next() < 0.5;
      const text = byName ? `./(exposed ${t.name})` : `./${t.path.join('/')}`;
      const r = next();
      if (!byName && !slot && t.node.kind === 'group' && r < 0.4) {
        // a relative ref from the node the op writes: through the use, rewritten as the node it names moves
        const v = pick(next, surf);
        ops.push({ kind: 'set', params: { at: text, key: 'target', value: address(relative(t.path, v.path)) } });
      } else if (t.node.kind === 'leaf' || r < 0.6)
        ops.push({ kind: 'set', params: { at: text, key: 'label', value: 'x' } });
      else {
        const id = `i${ins++}`;
        ops.push({ kind: 'insert', params: { parent: text, last: true, node: marked({ kind: 'leaf', id }) } });
      }
    }
    return ops.length ? { ...use, params: { ...use.params, set: { kind: 'patch', children: ops } } } : use;
  });
  // refs through the uses and by exposed name
  const meta = oracleMeta(root);
  const all = usesOf(root);
  root = {
    ...root,
    children: root.children!.map((h) => {
      if (h.kind !== 'group' || h.id === 'h2') return h;
      const refs: Value[] = [];
      for (const { key, use } of all) {
        if (!key.startsWith(`${h.id}/`) && !(key === 'h2/~' && next() < 0.5)) continue;
        const inst = expand(root, use, meta.exposes, meta.ops, '');
        if (!inst) continue;
        const slot = key.endsWith('/~');
        const at = slot ? '/h2' : `/${h.id}/${use.id}`;
        const surf = [...surfaceOf(inst, meta.exposes).values()];
        if (!slot)
          for (let k = Math.floor(next() * 3); k > 0 && surf.length; k--)
            refs.push(address(`${at}/${pick(next, surf).path.join('/')}`));
        const ns = [...(meta.exposes.get(inst.inst!.def) ?? new Map()).keys()];
        if (ns.length && next() < 0.5) refs.push(address(`${at}/(exposed ${pick(next, ns)})`));
      }
      return refs.length ? { ...h, params: { extra: refs } } : h;
    }),
  };
  const named = namedUids(root);
  const first = chooseEdit(root, next, named);
  if (!first) return undefined;
  if (next() >= 0.5) return { root, ops: [first] };
  // a second op on the tree the first left: another node at the old id (a rebind), or another edit
  const mid = naive(root, first, oracleMeta(root));
  const second = rebind(mid, first, next, () => marked({ kind: 'leaf', id: '' })) ?? chooseEdit(mid, next, named);
  return { root, ops: second ? [first, second] : [first] };
}

/** The body nodes of the tree's defs (a chain's body root has none below it). */
function bodiesOf(root: Node) {
  const out: { def: string; path: string[]; node: Node }[] = [];
  for (const d of resolveIds(root, ['defs'])!.children ?? []) {
    const go = (n: Node, at: string[]) => {
      for (const c of n.children ?? []) {
        out.push({ def: d.id!, path: [...at, c.id!], node: c });
        if (c.kind === 'group') go(c, [...at, c.id!]);
      }
    };
    go(d.children![0], ['defs', d.id!, 'r']);
  }
  return out;
}

/** The uids the refs and the overrides name (their targets, their values), and the nodes on the way. */
function namedUids(root: Node): Set<string> {
  const named = new Set<string>();
  const meta = oracleMeta(root);
  for (const list of meta.ops.values())
    for (const o of list) {
      named.add(o.target.split('|').pop()!);
      if (o.value) named.add(o.value.split('|').pop()!);
    }
  const uses = new Map(usesOf(root).map((x) => [x.key, x.use]));
  for (const h of root.children!.slice(1)) {
    const extra = h.params?.extra;
    if (!Array.isArray(extra)) continue;
    for (const a of extra as { pattern: { segments: (string | Node)[] } }[]) {
      const segs = a.pattern.segments;
      const use = uses.get(`${segs[0]}/${typeof segs[1] === 'string' ? segs[1] : '~'}`);
      const inst = use && expand(root, use, meta.exposes, meta.ops, '');
      let e: E | undefined = inst;
      for (const id of segs.slice(2)) {
        if (typeof id !== 'string') break;
        e = e?.children.find((c) => c.id === id);
        if (e) named.add(e.uid);
      }
    }
  }
  return named;
}

/** One edit of a def: mostly at a node a ref or an override names, or one above it. */
function chooseEdit(root: Node, next: Rng, named: Set<string>): Op | undefined {
  const bodies = bodiesOf(root);
  if (!bodies.length) return undefined;
  const near = bodies.filter((x) => named.has(uidOf(x.node)));
  const b = near.length && next() < 0.75 ? pick(next, near) : pick(next, bodies);
  const kind = pick(next, ['rename', 'rename', 'move', 'move', 'remove', 'unset'] as const);
  // a new id no sibling has
  const fresh = (k: number) => {
    const taken = new Set((resolveIds(root, b.path.slice(0, -1))?.children ?? []).map((c) => c.id));
    for (let i = 0; i < 10; i++) if (!taken.has(`z${(k + i) % 10}`)) return `z${(k + i) % 10}`;
    return 'zz';
  };
  const renamed = (k: number): Op => ({
    op: 'move',
    at: b.path,
    parent: b.path.slice(0, -1),
    place: { last: true },
    rename: fresh(k),
  });
  if (kind === 'rename') return renamed(Math.floor(next() * 9));
  if (kind === 'move') {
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
    if (!p || resolveIds(root, p)?.children?.some((c) => c.id === b.node.id && c !== b.node)) return renamed(9);
    return { op: 'move', at: b.path, parent: p, place: { last: true } };
  }
  if (kind === 'remove') return { op: 'remove', at: b.path };
  return { op: 'unset', at: ['defs', b.def, 'r'], key: 'exposes' };
}

/** After a remove or a move, another node at the old address: a new leaf inserted, or a sibling's node moved in. */
function rebind(mid: Node, first: Op, next: Rng, leaf: () => Node): Op | undefined {
  if ((first.op !== 'remove' && first.op !== 'move') || next() < 0.4) return undefined;
  const at = first.at;
  const parent = at.slice(0, -1);
  const id = at[at.length - 1];
  const p = resolveIds(mid, parent);
  if (!p || p.children?.some((c) => c.id === id)) return undefined;
  if (next() < 0.5) return { op: 'insert', parent, place: { last: true }, node: { ...leaf(), id } };
  const others = bodiesOf(mid).filter(
    (x) => x.def === at[1] && !isUnder(parent, x.path) && x.path.join() !== parent.join(),
  );
  if (!others.length) return undefined;
  return { op: 'move', at: pick(next, others).path, parent, place: { last: true }, rename: id };
}

const isUnder = (a: readonly string[], p: readonly string[]) => p.length <= a.length && p.every((x, i) => a[i] === x);

function resolveIds(root: Node, ids: readonly string[]): Node | undefined {
  let n: Node | undefined = root;
  for (const id of ids) n = n?.children?.find((c) => c.id === id);
  return n;
}

/** A use's def, the tree's or the resolver's: its key (`d0`, `lib/t`) and node. */
const defOf = (root: Node, use: Node): { readonly key: string; readonly node: Node } | undefined => {
  const p = (use.params!.def as { pattern: { segments: string[] } }).pattern.segments;
  if (p.join('/') === LibKey) return resolveIds(root, p) ? undefined : { key: LibKey, node: Lib };
  const d = resolveIds(root, p);
  return d?.kind === 'def' ? { key: d.id!, node: d } : undefined;
};

// ---- the oracle: an expansion by uids ----

/** A node of an expansion: its id, its key (the uids of the uses it sits in, then its own), its kind. */
interface E {
  readonly id: string;
  readonly key: string;
  readonly uid: string;
  readonly kind: string;
  readonly children: E[];
  /** At a use's place: its def's key and the key prefix of its own nodes (a chain's inner nodes one use below). */
  readonly inst?: { readonly def: string; readonly ctx: string };
  /** Inserted by the override of the instance whose ctx this is. */
  readonly insertedBy?: string;
}

/**
 * An exposed name: its node's key below the instance's ctx (`|uid`), or another def's name read through a nested use
 * (`prefix` the use's ctx step, `nested`: the map holds a ref) or a chain's inner def (inherited, no ref of its own).
 */
type Exposure =
  | { readonly rel: string }
  | { readonly prefix: string; readonly dep: readonly [string, string]; readonly nested: boolean };
/** Each def's exposed names; each use's override ops (by uid), at their target's key, a value's named key. */
type Exposes = Map<string, Map<string, Exposure>>;
type OracleOp = { kind: 'set' | 'insert'; target: string; leaf?: Node; name?: string; value?: string };
type Ops = Map<string, OracleOp[]>;

/** Where a def's exposed name leads below an instance's ctx, or undefined when it names nothing now. */
function resolveRel(exposes: Exposes, def: string, name: string, depth = 0): string | undefined {
  const e = exposes.get(def)?.get(name);
  if (!e || depth > 16) return undefined;
  if ('rel' in e) return e.rel;
  const inner = resolveRel(exposes, e.dep[0], e.dep[1], depth + 1);
  return inner === undefined ? undefined : e.prefix + inner;
}

/** A use's instance: its def's body root under its id, nested uses expanded, its override ops applied by key. */
function expand(root: Node, use: Node, exposes: Exposes, ops: Ops, outer: string, depth = 0): E | undefined {
  const def = defOf(root, use);
  if (!def || depth > 16) return undefined;
  const body = def.node.children![0];
  const ctx = `${outer}/${uidOf(use)}`;
  let inst: E;
  if (body.kind === 'use') {
    // a chain: the inner def's instance under this use's id, its nodes the inner instance's
    const inner = expand(root, body, exposes, ops, ctx, depth + 1);
    if (!inner) return undefined;
    inst = {
      ...inner,
      id: use.id!,
      key: `${outer}|${uidOf(use)}`,
      uid: uidOf(use),
      inst: { def: def.key, ctx },
    };
  } else {
    const build = (n: Node, c: string): E | undefined => {
      if (n.kind === 'use') return expand(root, n, exposes, ops, c, depth + 1);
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
    inst = {
      id: use.id!,
      key: `${outer}|${uidOf(use)}`,
      uid: uidOf(use),
      kind: body.kind,
      children: kids,
      inst: { def: def.key, ctx },
    };
  }
  const own = inst.inst!.ctx;
  for (const o of ops.get(uidOf(use)) ?? []) {
    const t = findKey(inst, o.target);
    if (!t || o.kind !== 'insert' || t.children.some((c) => c.id === o.leaf!.id)) continue;
    t.children.push({
      id: o.leaf!.id!,
      key: `${own}|${uidOf(o.leaf!)}`,
      uid: uidOf(o.leaf!),
      kind: 'leaf',
      children: [],
      insertedBy: own,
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
  const visit = (i: E, top: boolean, depth: number) => {
    if (depth > 16) return;
    for (const c of i.children) {
      add(c);
      if (c.inst) visit(c, false, depth + 1);
    }
    for (const name of exposes.get(i.inst!.def)?.keys() ?? []) {
      const rel = resolveRel(exposes, i.inst!.def, name);
      const e = rel === undefined ? undefined : findKey(i, `${i.inst!.ctx}${rel}`);
      if (!e) continue;
      add(e, top ? name : undefined);
      if (e.inst) visit(e, false, depth + 1);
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
  visit(inst, true, 0);
  return out;
}

/** The oracle's reading of a tree: each def's exposed names and each use's override ops, by uid and key. */
function oracleMeta(root: Node) {
  const exposes: Exposes = new Map();
  const read = (key: string, d: Node) => {
    const body = d.children![0];
    const names = new Map<string, Exposure>();
    if (body.kind === 'use') {
      const inner = defOf(root, body);
      if (inner) {
        if (!exposes.has(inner.key)) read(inner.key, inner.node);
        for (const name of exposes.get(inner.key)!.keys())
          names.set(name, { prefix: `/${uidOf(body)}`, dep: [inner.key, name], nested: false });
      }
    }
    const r = body.params?.exposes as Record<string, { pattern: { segments: (string | Node)[] } }> | undefined;
    for (const [name, a] of Object.entries(r ?? {})) {
      const segs = a.pattern.segments;
      const ids = segs.filter((s): s is string => typeof s === 'string');
      const n = resolveIds(body, ids);
      if (!n) continue;
      const form = segs.find((s) => typeof s !== 'string') as Node | undefined;
      const inner = form && n.kind === 'use' ? defOf(root, n) : undefined;
      if (form && inner) {
        if (!exposes.has(inner.key)) read(inner.key, inner.node);
        names.set(name, { prefix: `/${uidOf(n)}`, dep: [inner.key, String(form.args![0])], nested: true });
      } else if (!form) names.set(name, { rel: `|${uidOf(n)}` });
    }
    exposes.set(key, names);
  };
  read(LibKey, Lib);
  for (const d of resolveIds(root, ['defs'])!.children ?? []) if (!exposes.has(d.id!)) read(d.id!, d);
  const ops: Ops = new Map();
  for (const { use } of usesOf(root)) {
    const set = use.params?.set as Node | undefined;
    if (!set) continue;
    const list: OracleOp[] = [];
    const bare = expand(root, use, exposes, new Map(), '');
    if (!bare) continue;
    for (const o of set.children ?? []) {
      const text = (o.params!.at ?? o.params!.parent) as string;
      const t = targetOf(bare, text, exposes);
      const name = /^\.\/\(exposed (\w+)\)$/.exec(text)?.[1];
      const v = o.params!.value as { text?: string } | undefined;
      const value = v?.text !== undefined ? valueOf(bare, text, v.text) : undefined;
      list.push({
        kind: o.kind as 'set',
        target: t?.key ?? '?',
        ...(o.kind === 'insert' ? { leaf: o.params!.node as Node } : {}),
        ...(name ? { name } : {}),
        ...(v?.text !== undefined ? { value: value?.key ?? '?' } : {}),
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
    const rel = resolveRel(exposes, inst.inst!.def, m[1]);
    return rel === undefined ? undefined : findKey(inst, `${inst.inst!.ctx}${rel}`);
  }
  return findPath(inst, parseAddress(text, { relative: true }).pattern!.segments as string[]);
}

/** A relative ref in a set value, read from the node its op writes (`at`, ids from the instance's root). */
function valueOf(inst: E, at: string, text: string): E | undefined {
  const holder = parseAddress(at, { relative: true }).pattern!.segments as string[];
  const p = parseAddress(text, { relative: true }).pattern!;
  if (p.up === undefined || p.up > holder.length) return undefined;
  return findPath(inst, [...holder.slice(0, holder.length - p.up), ...(p.segments as string[])]);
}

/** One op applied by the oracle: to the tree by ids, and to its reading (exposed names cleared by an unset). */
function naive(root: Node, edit: Op, meta: ReturnType<typeof oracleMeta>): Node {
  const take = (n: Node, ids: readonly string[], f: (parent: Node, i: number) => Node): Node => {
    if (ids.length === 1)
      return f(
        n,
        n.children!.findIndex((c) => c.id === ids[0]),
      );
    return { ...n, children: n.children!.map((c) => (c.id === ids[0] ? take(c, ids.slice(1), f) : c)) };
  };
  const put = (n: Node, ids: readonly string[], node: Node): Node =>
    ids.length === 0
      ? { ...n, children: [...(n.children ?? []), node] }
      : { ...n, children: n.children!.map((c) => (c.id === ids[0] ? put(c, ids.slice(1), node) : c)) };
  if (edit.op === 'unset') {
    meta.exposes.set(edit.at[1], new Map());
    return root;
  }
  if (edit.op === 'remove')
    return take(root, edit.at, (p, i) => ({ ...p, children: p.children!.filter((_, j) => j !== i) }));
  if (edit.op === 'insert') return put(root, edit.parent, edit.node);
  if (edit.op === 'move') {
    const node = resolveIds(root, edit.at)!;
    const out = take(root, edit.at, (p, i) => ({ ...p, children: p.children!.filter((_, j) => j !== i) }));
    return put(out, edit.parent, { ...node, id: edit.rename ?? node.id });
  }
  return root;
}

/** Whether a def's exposed name still names its node after the edit (a name inherited by a chain holds no ref). */
function nameHolds(root: Node, exposes: Exposes, def: string, name: string, depth = 0): boolean {
  const e = exposes.get(def)?.get(name);
  if (!e || depth > 16) return false;
  if ('rel' in e) return def === LibKey || inDef(root, def, e.rel.slice(1));
  if (e.nested && def !== LibKey && !inDef(root, def, e.prefix.slice(1))) return false;
  return nameHolds(root, exposes, e.dep[0], e.dep[1], depth + 1);
}

function inDef(root: Node, def: string, uid: string): boolean {
  const go = (n: Node): boolean => uidOf(n) === uid || (n.children ?? []).some(go);
  const d = resolveIds(root, ['defs', def]);
  return !!d && go(d);
}

// ---- the property ----

type Ref = {
  readonly host: string;
  readonly index: number;
  /** The instance it reads: `h0/u`, `h2/~`. */
  readonly inst: string;
  readonly key?: string;
  readonly name?: string;
};

function check(seed: number): 'applied' | 'refused' | 'skipped' {
  const next = random(seed);
  const g = generate(next);
  if (!g) return 'skipped';
  const root = normalize(L, g.root);
  if (validate(L, root, { resolve }).some((i) => i.severity === 'error')) return 'skipped';
  const meta = oracleMeta(root);
  // the refs before, by key
  const refs: Ref[] = [];
  const instances = new Map<string, E>();
  for (const { key, use } of usesOf(root)) instances.set(key, expand(root, use, meta.exposes, meta.ops, '')!);
  for (const h of root.children!.slice(1)) {
    const extra = h.params?.extra;
    if (!Array.isArray(extra)) continue;
    (extra as { pattern: { segments: (string | Node)[] } }[]).forEach((a, index) => {
      const segs = a.pattern.segments;
      const slot = typeof segs[1] !== 'string';
      const inst = `${segs[0]}/${slot ? '~' : segs[1]}`;
      const step = slot ? segs[1] : segs[2];
      if (typeof step !== 'string') refs.push({ host: h.id!, index, inst, name: String((step as Node).args![0]) });
      else refs.push({ host: h.id!, index, inst, key: findPath(instances.get(inst)!, segs.slice(2) as string[])!.key });
    });
  }
  const before = new Map([...meta.exposes].map(([k, v]) => [k, new Map(v)]));
  let edited = root;
  for (const op of g.ops) edited = naive(edited, op, meta);
  const after = new Map<string, E | undefined>();
  for (const { key, use } of usesOf(edited)) after.set(key, expand(edited, use, meta.exposes, meta.ops, ''));
  const surfaceAt = (k: string) => {
    const inst = after.get(k);
    return inst ? surfaceOf(inst, meta.exposes) : new Map();
  };
  // what must hold for the edit to apply: every ref, override target and value, and exposed node still there, on
  // the surface
  let expectOk = true;
  for (const r of refs) {
    const inst = after.get(r.inst);
    if (r.key !== undefined && !surfaceAt(r.inst).has(r.key)) expectOk = false;
    if (r.name !== undefined) {
      const rel = inst ? resolveRel(meta.exposes, inst.inst!.def, r.name) : undefined;
      if (rel === undefined || !inst || !findKey(inst, `${inst.inst!.ctx}${rel}`)) expectOk = false;
    }
  }
  for (const { key, use } of usesOf(edited)) {
    const inst = after.get(key);
    const surf = surfaceAt(key);
    for (const o of meta.ops.get(uidOf(use)) ?? []) {
      if (!surf.has(o.target)) expectOk = false;
      if (o.value !== undefined && !surf.has(o.value)) expectOk = false;
      // an op by exposed name needs the name still to name its node
      if (o.name !== undefined && (!inst || resolveRel(meta.exposes, inst.inst!.def, o.name) === undefined))
        expectOk = false;
    }
  }
  // an exposed name's node removed, or a nested exposure's name gone: the map's ref dangles
  const unset = new Set(g.ops.filter((o) => o.op === 'unset').map((o) => o.at[1]));
  for (const [def, names] of before) {
    if (def === LibKey || unset.has(def)) continue;
    for (const [name, e] of names)
      if (!('dep' in e && !e.nested) && !nameHolds(edited, meta.exposes, def, name)) expectOk = false;
  }
  const r = applyPatch(root, { ops: [...g.ops] }, options);
  const why = `seed ${seed}: ${JSON.stringify(g.ops)} ${r.issues.map((i) => `${i.code} ${(i.path ?? []).join('.')}`).join('; ')}`;
  if (!expectOk) {
    expect(r.ok, why).toBe(false);
    // a relative value whose node is gone and whose op's node moved may leave the instance from there: outward
    for (const i of r.issues.filter((x) => x.severity === 'error'))
      expect(
        ['repr.patch.dangling', 'repr.patch.rebound', 'repr.schema.def.surface', 'repr.schema.def.outward'],
        why,
      ).toContain(i.code);
    return 'refused';
  }
  expect(r.ok, why).toBe(true);
  if (!r.ok) return 'refused';
  // each ref, as rewritten, names the node it named
  for (const ref of refs) {
    const h = resolveIds(r.root, [ref.host])!;
    const a = (h.params!.extra as { text: string; pattern: { segments: (string | Node)[] } }[])[ref.index];
    const [host, use] = ref.inst.split('/');
    if (ref.name !== undefined) {
      expect(a.text, why).toBe(`/${host}${use === '~' ? '' : `/${use}`}/(exposed ${ref.name})`);
      continue;
    }
    expect(a.pattern.segments.slice(0, 2), why).toEqual([host, use]);
    expect(findPath(after.get(ref.inst)!, a.pattern.segments.slice(2) as string[])?.key, `${why} ${a.text}`).toBe(
      ref.key,
    );
  }
  // each override, as rewritten, names the node it named, and its value the node it named
  for (const { use } of usesOf(r.root)) {
    const set = use.params?.set as Node | undefined;
    if (!set) continue;
    const bare = expand(edited, use, meta.exposes, new Map(), '')!;
    (set.children ?? []).forEach((o, i) => {
      const text = String(o.params!.at ?? o.params!.parent);
      const was = meta.ops.get(uidOf(use))![i];
      expect(targetOf(bare, text, meta.exposes)?.key, `${why} ${text}`).toBe(was.target);
      const v = o.params!.value as { text?: string } | undefined;
      if (was.value !== undefined)
        expect(valueOf(bare, text, v!.text!)?.key, `${why} ${text} ${v!.text}`).toBe(was.value);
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

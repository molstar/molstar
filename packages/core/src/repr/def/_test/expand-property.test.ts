/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

// `expand` against an oracle that expands by plain substitution (_spec/definitions.md "Expansion"), a seeded property:
// random defs (holes of every parameter kind, defaults, an optional parameter left out, nested uses passing their holes
// on, chains: a body root that is a use, exposed names and nested exposures `./u/(exposed tip)`), a resolver's def,
// hosts with uses (arguments, a relative ref argument, own params and remarks, overrides of every op: at the root, by
// id, by exposed name, an insert of a leaf or of a use, a remove, a move renamed, a remark, an op whose node an earlier
// op removed), a use in a slot, an unresolved use, and outside refs through exposed steps.
//
// The oracle shares no code with `expand`, the skeleton or the override work: it finds defs and nodes by its own walk,
// fills holes by its own substitution, places each use's def body under the use (inner uses first), overlays the use's
// own params and remarks, and applies the use's overrides one op at a time with `applyPatch` (no language: the generated
// values are already normal, and no generated move takes a ref's node), its addresses read by its own reader and its
// exposed names followed through moves and removes by its own rule. Compared: the derived tree by revision (both
// hashes), the placed node count, the exposed table, and whether an op was skipped; the same tree spelled with a
// record kind (its parameters, arguments and exposed names nodes of it) against the oracle's tree spelled so. A quick
// representative and a medium sweep of 100× its seeds.

import { describe, expect, it } from 'vitest';
import { applyPatch, type Op } from '../../patch.js';
import { doc, hole, Lab, n, RecLab, set, spellNodes, use } from '../../schema/_test/defs-fixtures.js';
import { type DefResolver, normalize, validate } from '../../schema/index.js';
import {
  type Address,
  type AddressAtom,
  address,
  isAddressAtom,
  isNode,
  type Node,
  revisionOf,
  type Value,
} from '../../tree/index.js';
import { expandCache } from '../cache.js';
import { expand } from '../expand.js';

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
const op = (kind: string, params: Record<string, Value>) => n(kind, undefined, params);
const comment = (text: string) => [{ type: 'comment', text, at: 'head' as const }];

/** The resolver's def, `/lib/t`: a group with a leaf `a` and a group `g` of `x`; it exposes `tip` → ./g/x. */
const Lib = n(
  'def',
  't',
  {
    params: {
      s: { type: 'number', min: 0, default: 4 },
      c: { type: 'string' },
      t: { type: 'ref' },
      k: { type: 'string' },
      x: { type: 'any' },
    },
  },
  n(
    'group',
    'r',
    { size: hole('s'), exposes: { tip: address('./g/x') } },
    n('leaf', 'a', { radius: 1 }),
    n('group', 'g', undefined, n('leaf', 'x', { radius: 2 })),
  ),
);
const resolve: DefResolver = (a) => (a.join('/') === 'lib/t' ? { def: Lib, hash: 'lib-t-1' } : undefined);
/** The resolver's def spelled with the record kind (its parameters and exposed names nodes of it). */
const LibNodes = spellNodes(Lib);
const resolveNodes: DefResolver = (a) => (a.join('/') === 'lib/t' ? { def: LibNodes, hash: 'lib-t-nodes' } : undefined);

interface DefMeta {
  /** The names it exposes, the deep ones through a nested use among them. */
  readonly names: readonly string[];
  /** Whether its instance holds a nested use `u` (on its surface: an override may touch it). */
  readonly nested: boolean;
}

function generate(next: Rng): Node {
  const count = 1 + Math.floor(next() * 4);
  const metas: DefMeta[] = [];
  const defs: Node[] = [];
  let fresh = 0;
  const targetDef = (below: number) => (next() < 0.15 ? '/lib/t' : `/defs/d${Math.floor(next() * below)}`);
  const namesOf = (def: string) => (def === '/lib/t' ? ['tip'] : metas[+def.slice(7)].names);
  const nestedIn = (def: string) => def !== '/lib/t' && metas[+def.slice(7)].nested;
  /** An argument doubled on to a nested use: `x` lands at twice the places, one object. */
  const doubled = () => (next() < 0.5 ? { x: [hole('x'), hole('x')] } : {});
  /** A use's overrides, by ops a use of its def may write; `rich` adds the ones that change ids. */
  const overrides = (def: string, rich: boolean, below: number): Node | undefined => {
    const ops: Node[] = [];
    const k = Math.floor(next() * (rich ? 6 : 3));
    for (let i = 0; i < k; i++) {
      const r = next();
      const names = namesOf(def);
      if (r < 0.2) ops.push(op('set', { at: '.', key: 'color', value: `c${fresh++}` }));
      else if (r < 0.35) ops.push(op('set', { at: './a', key: 'radius', value: fresh++ }));
      else if (r < 0.5) ops.push(op('set', { at: `./(exposed ${pick(next, names)})`, key: 'radius', value: fresh++ }));
      else if (r < 0.56 && nestedIn(def)) ops.push(op('set', { at: './u', key: 'color', value: `n${fresh++}` }));
      else if (!rich) ops.push(op('set', { at: './g', key: 'size', value: fresh++ }));
      else if (r < 0.58)
        ops.push(op('insert', { parent: '.', last: true, node: n('leaf', `i${fresh++}`, { radius: 3 }) }));
      else if (r < 0.64)
        ops.push(op('insert', { parent: './g', after: 'x', node: n('leaf', `i${fresh++}`, { radius: 5 }) }));
      else if (r < 0.7 && below > 0)
        ops.push(
          op('insert', {
            parent: '.',
            first: true,
            node: use(`w${fresh++}`, `/defs/d${Math.floor(next() * below)}`, { with: { s: 2 } }),
          }),
        );
      else if (r < 0.78) ops.push(op('remove', { at: pick(next, ['./a', `./(exposed ${pick(next, names)})`]) }));
      else if (r < 0.86) ops.push(op('move', { at: './g', parent: '.', first: true, rename: `h${fresh++}` }));
      else if (r < 0.92) ops.push(op('remark', { at: '.', remarks: comment(`set ${fresh++}`) as unknown as Value }));
      else ops.push(op('unset', { at: '.', key: 'color' }));
    }
    return ops.length ? set(...ops) : undefined;
  };
  for (let i = 0; i < count; i++) {
    const params: Record<string, Value> = {
      c: { type: 'string', default: 'red' },
      s: { type: 'number', min: 0, default: 1 },
      t: { type: 'ref' },
      k: { type: 'string' },
      // optional, or a default holding a use of an earlier def
      x:
        i > 0 && next() < 0.3
          ? { type: 'any', default: use(undefined, `/defs/d${Math.floor(next() * i)}`, { with: { s: 2 } }) }
          : { type: 'any' },
    };
    const names = ['tip'];
    let nested = false;
    const exposes: Record<string, Value> = { tip: address('./g/x') };
    let root: Node;
    if (i > 0 && next() < 0.3) {
      // a chain: the body root is a use of an earlier def, its arguments this def's holes
      const inner = targetDef(i);
      const s = overrides(inner, false, i);
      nested = nestedIn(inner);
      root = use('r', inner, {
        with: { s: hole('s'), ...(next() < 0.5 ? { c: hole('c') } : {}), ...doubled() },
        ...(s ? { set: s } : {}),
        ...(next() < 0.5 ? { count: 7 } : {}),
      });
      names.push(...namesOf(inner).filter((x) => x !== 'tip'));
      if (next() < 0.5) {
        exposes.top = address('./a');
        names.push('top');
      }
      root = { ...root, params: { ...root.params, exposes } };
    } else {
      const children: Node[] = [
        n('leaf', 'a', { radius: 1, ...(next() < 0.5 ? { label: hole('k') } : {}) }),
        n('group', 'g', next() < 0.5 ? { size: hole('s') } : undefined, n('leaf', 'x', { radius: 2 })),
      ];
      if (i > 0 && next() < 0.6) {
        const inner = targetDef(i);
        const s = overrides(inner, false, i);
        nested = true;
        children.push(
          use('u', inner, {
            with: { ...(next() < 0.5 ? { s: hole('s') } : { s: 6, c: 'teal' }), ...doubled() },
            ...(s ? { set: s } : {}),
          }),
        );
        exposes.deep = address('./u/(exposed tip)');
        names.push('deep');
      }
      const rp: Record<string, Value> = { color: hole('c'), size: hole('s'), tags: ['x', hole('c')], exposes };
      if (next() < 0.5) rp.target = hole('t');
      if (next() < 0.6) rp.any = hole('x');
      root = { ...n('group', 'r', rp, ...children), ...(next() < 0.3 ? { remarks: comment(`body ${i}`) } : {}) };
    }
    defs.push(n('def', `d${i}`, { params }, root));
    metas.push({ names, nested });
  }
  const hosts: Node[] = [];
  const hostUses = 1 + Math.floor(next() * 5);
  for (let j = 0; j < hostUses; j++) {
    const def = next() < 0.08 ? '/defs/missing' : targetDef(count);
    const args: Record<string, Value> = {};
    if (next() < 0.6) args.s = Math.floor(next() * 9);
    if (next() < 0.4) args.c = `arg${j}`;
    if (next() < 0.4) args.t = next() < 0.5 ? address('../../refs/r0') : address('/refs/r1');
    if (next() < 0.4) args.x = next() < 0.5 ? Math.floor(next() * 9) : n('leaf', undefined, { radius: 7 });
    const s = def === '/defs/missing' ? undefined : overrides(def, true, count);
    const u = use(`u${j}`, def, {
      ...(Object.keys(args).length ? { with: args } : {}),
      ...(s ? { set: s } : {}),
      ...(next() < 0.3 ? { color: 'own', size: 8 } : {}),
    });
    hosts.push(next() < 0.3 ? { ...u, remarks: comment(`use ${j}`) } : u);
  }
  const refs: Node[] = [n('group', 'r0'), n('group', 'r1')];
  hosts.forEach((u, j) => {
    const def = (u.params!.def as AddressAtom).text;
    if (def === '/defs/missing') return;
    refs.push(n('group', `x${j}`, { target: address(`/host/u${j}/(exposed tip)`) }));
    // through the nested use on the instance's surface (an override may have touched it)
    if (nestedIn(def)) refs.push(n('group', `y${j}`, { target: address(`/host/u${j}/u/(exposed tip)`) }));
  });
  const slot = n('group', 'slotted', { look: use(undefined, targetDef(count), { with: { s: 3 } }) });
  return normalize(
    Lab,
    doc(defs, n('group', 'host', undefined, ...hosts), n('group', 'refs', undefined, ...refs), slot),
  );
}

// ---- the oracle: expansion by plain substitution ----

type Exposes = Map<string, string[]>;
interface Placed {
  readonly node: Node;
  readonly exposes: Exposes;
  /** The names of the instances nested at its root's children, by their id path (followed through moves). */
  readonly nested: Map<string, Exposes>;
}

class Oracle {
  skipped = 0;
  readonly exposedOf = new Map<string, Exposes>();
  readonly nestedOf = new Map<string, Map<string, Exposes>>();
  /** The names of an instance root as placed (before an outer override copies it). */
  private readonly placedExposes = new WeakMap<Node, Exposes>();
  constructor(readonly root: Node) {}

  find(ids: readonly string[]): Node | undefined {
    let x: Node | undefined = this.root;
    for (const id of ids) x = x?.children?.find((c) => c.id === id);
    return x;
  }

  defAt(a: AddressAtom, holder: readonly string[] | undefined): { def: Node; key: string } | undefined {
    let ids = a.pattern.segments as string[];
    if (a.pattern.up !== undefined) {
      if (!holder) return undefined;
      ids = [...holder.slice(0, holder.length - a.pattern.up), ...ids];
    }
    if (ids.join('/') === 'lib/t') return { def: Lib, key: 'lib/t' };
    const d = this.find(ids);
    return d?.kind === 'def' ? { def: d, key: ids.join('/') } : undefined;
  }

  /** A node with its uses placed. */
  node(x: Node, at: string[] | undefined): Node {
    if (x.kind === 'def') return x;
    if (x.kind === 'use') return this.instance(x, at).node;
    const out: Node = { ...x };
    if (x.params) {
      const p: Record<string, Value> = {};
      for (const [k, v] of Object.entries(x.params)) p[k] = this.value(v);
      (out as { params: object }).params = p;
    }
    if (x.children)
      (out as { children: Node[] }).children = x.children.map((c) =>
        this.node(c, at && c.id !== undefined ? [...at, c.id] : undefined),
      );
    return out;
  }

  value(v: Value): Value {
    if (isNode(v)) return this.node(v, undefined);
    if (Array.isArray(v)) return v.map((x) => this.value(x));
    return v;
  }

  fill(v: Value, env: (name: string) => Value | undefined | null): Value | null {
    if (isNode(v)) {
      if (v.kind === 'arg') {
        const got = env(v.args![0] as string);
        return got === undefined ? null : got;
      }
      if (v.kind === 'def') return v;
      const out: Record<string, unknown> = { ...v };
      if (v.params) {
        const p: Record<string, Value> = {};
        for (const [k, x] of Object.entries(v.params)) {
          const f = this.fill(x, env);
          if (f !== null) p[k] = f;
        }
        out.params = p;
      }
      if (v.children) out.children = v.children.map((c) => this.fill(c, env));
      return out as unknown as Node;
    }
    if (Array.isArray(v)) return v.map((x) => this.fill(x, env)).filter((x) => x !== null) as Value[];
    if (v !== null && typeof v === 'object' && !isAddressAtom(v) && Object.getPrototypeOf(v) === Object.prototype) {
      const out: Record<string, Value> = {};
      for (const [k, x] of Object.entries(v)) {
        const f = this.fill(x as Value, env);
        if (f !== null) out[k] = f;
      }
      return out;
    }
    return v;
  }

  instance(u: Node, at: string[] | undefined): Placed {
    const found = this.defAt(u.params!.def as AddressAtom, at);
    if (!found) return { node: u, exposes: new Map(), nested: new Map() };
    const decl = (found.def.params?.params ?? {}) as Record<string, Record<string, Value>>;
    const args: Record<string, Value> = { ...((u.params!.with as Record<string, Value>) ?? {}) };
    for (const [k, v] of Object.entries(args))
      if (isAddressAtom(v) && v.pattern.up !== undefined && at) {
        const ids = [...at.slice(0, at.length - v.pattern.up), ...(v.pattern.segments as string[])];
        args[k] = address(`/${ids.join('/')}`);
      }
    const env = (name: string) =>
      name in args ? args[name] : 'default' in (decl[name] ?? {}) ? decl[name].default : undefined;
    const body = this.fill(found.def.children![0], env) as Node;
    const exposes: Exposes = new Map();
    let nested = new Map<string, Exposes>();
    let root: Node;
    if (body.kind === 'use') {
      const inner = this.instance(body, undefined);
      root = inner.node;
      for (const [k, v] of inner.exposes) exposes.set(k, v);
      nested = new Map([...inner.nested].map(([k, v]) => [k, new Map(v)]));
    } else {
      root = this.node(body, undefined);
      for (const c of root.children ?? []) {
        const ex = this.placedExposes.get(c);
        if (ex && c.id !== undefined) nested.set(c.id, new Map(ex));
      }
    }
    // the body root's own names, read in the instance before the use's overrides (the outer's win)
    const own = (body.params?.exposes ?? {}) as Record<string, AddressAtom>;
    for (const [name, a] of Object.entries(own)) {
      const segs = a.pattern.segments;
      const last = segs[segs.length - 1];
      let path: string[] | undefined;
      if (typeof last === 'string') path = segs as string[];
      else {
        const prefix = segs.slice(0, -1) as string[];
        const nested = this.exposedOf.get(this.keyOf(root, prefix));
        const p = nested?.get(last.args![0] as string);
        path = p && [...prefix, ...p];
      }
      if (path && this.at(root, path)) exposes.set(name, path);
      else exposes.delete(name);
    }
    const { exposes: _, ...params } = root.params ?? {};
    root = { ...root, params };
    // the use's own params and remarks
    for (const [k, v] of Object.entries(u.params!)) if (k !== 'def' && k !== 'with' && k !== 'set') params[k] = v;
    if (u.remarks?.length) root = { ...root, remarks: [...(root.remarks ?? []), ...u.remarks] };
    if (!Object.keys(params).length) {
      const { params: __, ...rest } = root;
      root = rest;
    }
    root = { ...root, id: u.id };
    if (u.id === undefined) {
      const { id: __, ...rest } = root;
      root = rest;
    }
    for (const o of ((u.params!.set as Node | undefined)?.children ?? []) as Node[])
      root = this.apply(root, o, exposes, nested);
    // a name whose node is gone names nothing
    for (const [k, p] of exposes) if (!this.at(root, p)) exposes.delete(k);
    for (const [base, ex] of nested) {
      const b = base.split('/');
      if (!this.at(root, b)) nested.delete(base);
      else for (const [k, p] of ex) if (!this.at(root, [...b, ...p])) ex.delete(k);
    }
    this.exposedOf.set(this.keyOf(root, []), exposes);
    this.nestedOf.set(this.keyOf(root, []), nested);
    this.placedExposes.set(root, exposes);
    return { node: root, exposes, nested };
  }

  /** A key of an instance by its object and a path below it (nested instances are found by where they sit). */
  private readonly ids = new WeakMap<Node, number>();
  private counter = 0;
  keyOf(root: Node, path: readonly string[]): string {
    const x = this.at(root, path)!;
    if (!this.ids.has(x)) this.ids.set(x, this.counter++);
    return `${this.ids.get(x)}`;
  }

  at(root: Node, path: readonly string[]): Node | undefined {
    let x: Node | undefined = root;
    for (const id of path) x = x?.children?.find((c) => c.id === id);
    return x;
  }

  address(text: string, exposes: Exposes): string[] | undefined {
    if (text === '.') return [];
    const steps = text.slice(2).split('/');
    const m = /^\(exposed (\w+)\)$/.exec(steps[steps.length - 1]);
    if (!m) return steps;
    return exposes.get(m[1]);
  }

  apply(root: Node, o: Node, exposes: Exposes, nested: Map<string, Exposes>): Node {
    const p = o.params as Record<string, Value>;
    const at = typeof p.at === 'string' ? this.address(p.at, exposes) : undefined;
    const parent = typeof p.parent === 'string' ? this.address(p.parent, exposes) : undefined;
    const skip = () => {
      this.skipped++;
      return root;
    };
    if (
      (p.at !== undefined && (!at || !this.at(root, at))) ||
      (p.parent !== undefined && (!parent || !this.at(root, parent)))
    )
      return skip();
    const place = p.last ? { last: true as const } : { after: p.first ? null : (p.after as string) };
    let x: Op;
    switch (o.kind) {
      case 'set':
        x = { op: 'set', at: at!, key: p.key as string, value: p.value };
        break;
      case 'unset':
        x = { op: 'unset', at: at!, key: p.key as string };
        break;
      case 'remark':
        x = { op: 'remark', at: at!, remarks: p.remarks as never };
        break;
      case 'insert':
        x = { op: 'insert', parent: parent!, place, node: this.node(p.node as Node, undefined) };
        break;
      case 'remove':
        x = { op: 'remove', at: at! };
        break;
      case 'move':
        x = { op: 'move', at: at!, parent: parent!, place, rename: p.rename as string };
        break;
      default:
        throw new Error(`no ${o.kind}`);
    }
    const r = applyPatch(root, { ops: [x] }, { allowDangling: true, allowRebind: true });
    if (!r.ok) return skip();
    // the names follow a move and are gone with a remove
    const under = (a: readonly string[], b: readonly string[]) => b.length <= a.length && b.every((s, i) => a[i] === s);
    for (const [k, v] of exposes) {
      if (x.op === 'remove' && under(v, x.at)) exposes.delete(k);
      if (x.op === 'move' && under(v, x.at))
        exposes.set(k, [...x.parent, x.rename ?? x.at[x.at.length - 1], ...v.slice(x.at.length)]);
    }
    // a nested instance's names: gone or moved with it, and its names' nodes inside it as the instance's own
    for (const [base, ex] of [...nested]) {
      const b = base.split('/');
      if (x.op === 'remove' && under(b, x.at)) nested.delete(base);
      else if (x.op === 'move' && under(b, x.at)) {
        nested.delete(base);
        nested.set([...x.parent, x.rename ?? x.at[x.at.length - 1], ...b.slice(x.at.length)].join('/'), ex);
      } else
        for (const [k, v] of ex) {
          const full = [...b, ...v];
          if (x.op === 'remove' && under(full, x.at)) ex.delete(k);
          if (x.op === 'move' && under(full, x.at)) {
            const moved = [...x.parent, x.rename ?? x.at[x.at.length - 1], ...full.slice(x.at.length)];
            if (under(moved, b)) ex.set(k, moved.slice(b.length));
            else ex.delete(k);
          }
        }
    }
    return r.root;
  }
}

/**
 * Every value placed: the children, and the nodes, list items and record fields in params, custom data and args (read as
 * params are), at every place.
 */
function placed(x: Node): number {
  let s = 1;
  const value = (v: Value) => {
    if (isNode(v)) s += placed(v);
    else if (Array.isArray(v)) v.forEach(item);
    else if (v !== null && typeof v === 'object' && !isAddressAtom(v) && Object.getPrototypeOf(v) === Object.prototype)
      Object.values(v).forEach((y) => y !== undefined && item(y as Value));
  };
  const item = (v: Value) => {
    if (!isNode(v)) s++;
    value(v);
  };
  for (const v of [...Object.values(x.params ?? {}), ...Object.values(x.custom ?? {}), ...(x.args ?? [])]) value(v);
  for (const c of x.children ?? []) s += placed(c);
  return s;
}

/**
 * A random edit of a generated tree: a def's default, a leaf of a def's body, or a use's argument; the tree normalized
 * again. What a cache across the edit must serve as a fresh expansion would.
 */
function edit(tree: Node, next: Rng): Node {
  const swap = (xs: readonly Node[], i: number, x: Node) => xs.map((c, j) => (j === i ? x : c));
  const top = tree.children!;
  const di = top.findIndex((c) => c.id === 'defs');
  const hi = top.findIndex((c) => c.id === 'host');
  const defs = top[di].children!;
  const r = next();
  let out: readonly Node[];
  if (r < 0.7) {
    const i = Math.floor(next() * defs.length);
    const d = defs[i];
    let changed: Node;
    const body = d.children![0];
    if (r < 0.35 || body.kind !== 'group') {
      const params = d.params!.params as Record<string, Value>;
      changed = { ...d, params: { ...d.params, params: { ...params, c: { type: 'string', default: `e${i}` } } } };
    } else {
      const leaf = body.children![0];
      changed = {
        ...d,
        children: [{ ...body, children: swap(body.children!, 0, { ...leaf, params: { ...leaf.params, radius: 42 } }) }],
      };
    }
    out = swap(top, di, { ...top[di], children: swap(defs, i, changed) });
  } else {
    const hosts = top[hi].children!;
    const j = Math.floor(next() * hosts.length);
    const u = hosts[j];
    const w = (u.params!.with as Record<string, Value> | undefined) ?? {};
    const changed = { ...u, params: { ...u.params, with: { ...w, s: 11 } } };
    out = swap(top, hi, { ...top[hi], children: swap(hosts, j, changed) });
  }
  return normalize(Lab, { ...tree, children: out });
}

function check(seed: number) {
  const tree = generate(random(seed));
  const errors = validate(Lab, tree, { resolve }).filter((i) => i.severity === 'error');
  expect(
    errors.map((i) => `${i.code} ${i.address} ${i.message}`),
    `seed ${seed}: the generated tree is valid`,
  ).toEqual([]);
  const e = expand(Lab, tree, { resolve });
  expect(
    e.issues.filter((i) => i.severity === 'error'),
    `seed ${seed}`,
  ).toEqual([]);
  const oracle = new Oracle(tree);
  const want = oracle.node(tree, []);
  expect(revisionOf(e.root!), `seed ${seed}: the derived tree`).toBe(revisionOf(want));
  expect(e.nodes, `seed ${seed}: placed nodes`).toBe(placed(want));
  expect(
    e.issues.some((i) => i.code === 'repr.def.set'),
    `seed ${seed}: a skipped op`,
  ).toBe(oracle.skipped > 0);
  // the exposed table: each outside ref by its text, to the instance's id path
  const table = new Map<string, Address>();
  for (const r of tree.children!.find((c) => c.id === 'refs')!.children ?? []) {
    const t = r.params?.target as AddressAtom | undefined;
    if (!t) continue;
    const id = t.pattern.segments[1] as string;
    const u = want.children!.find((c) => c.id === 'host')!.children!.find((c) => c.id === id);
    if (!u) continue;
    // `/host/uj/(exposed tip)`, or `/host/uj/u/(exposed tip)` through the nested use
    const through = t.pattern.segments.length === 4;
    const ex = through ? oracle.nestedOf.get(oracle.keyOf(u, []))?.get('u') : oracle.exposedOf.get(oracle.keyOf(u, []));
    const p = ex?.get('tip');
    if (p) table.set(t.text, ['host', id, ...(through ? ['u'] : []), ...p]);
  }
  expect(new Map([...e.exposed].sort()), `seed ${seed}: the exposed table`).toEqual(new Map([...table].sort()));
  // the same tree spelled with a record kind derives the oracle's tree spelled so, places as many values and maps the
  // same exposed refs
  const spelled = expand(RecLab, spellNodes(tree), { resolve: resolveNodes });
  expect(
    spelled.issues.filter((i) => i.severity === 'error'),
    `seed ${seed}: spelled`,
  ).toEqual([]);
  expect(revisionOf(spelled.root!), `seed ${seed}: the derived tree, spelled`).toBe(revisionOf(spellNodes(want)));
  expect(spelled.nodes, `seed ${seed}: placed nodes, spelled`).toBe(e.nodes);
  expect(new Map([...spelled.exposed].sort()), `seed ${seed}: the exposed table, spelled`).toEqual(
    new Map([...table].sort()),
  );
  // the cache leg: one cache across the tree and a random edit of it serves what a fresh expansion gives
  const edited = edit(tree, random(seed * 7919));
  const cache = expandCache();
  expand(Lab, tree, { resolve, cache });
  const cached = expand(Lab, edited, { resolve, cache });
  const fresh = expand(Lab, edited, { resolve });
  expect(cached.root && revisionOf(cached.root), `seed ${seed}: the cache across an edit`).toBe(
    fresh.root && revisionOf(fresh.root),
  );
  expect(cached.nodes, `seed ${seed}: the cache's placed nodes`).toBe(fresh.nodes);
  expect([...cached.exposed].sort(), `seed ${seed}: the cache's exposed table`).toEqual([...fresh.exposed].sort());
  expect(cached.issues.map((i) => i.code).sort(), `seed ${seed}: the cache's issues`).toEqual(
    fresh.issues.map((i) => i.code).sort(),
  );
}

const QuickSeeds = 60;

describe('repr/def: expand against an oracle that expands by substitution', () => {
  it(`agrees on ${QuickSeeds} seeds`, () => {
    for (let seed = 1; seed <= QuickSeeds; seed++) check(seed);
  });

  it(`agrees on ${QuickSeeds * 100} seeds`, { tags: ['medium'] }, () => {
    for (let seed = 1; seed <= QuickSeeds * 100; seed++) check(seed);
  });
});

/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

// The instance skeleton (_spec/schema.md "Definitions", The instance skeleton; _spec/definitions.md "The surface"): a
// def's body as written, its chain followed, the uses inside it placed as their instances, every use's `set` dry-run
// over ids (inserts, removes, moves, renames, replaces), holes left unfilled. Validation (a use's kind, its `set`'s
// surface), refs through a use in the written tree, the exposed step's resolver and expansion read it. The dry run
// is the patch work's on ids: the same op refused for the same reason (a test holds them equal), so an override's
// ids are judged where `applyPatch` would find them.

import {
  type Address,
  type AddressPattern,
  IdPattern,
  isNode,
  isSym,
  KindPattern,
  type Node,
  own,
  resolveRelative,
  type Segment,
  type Value,
} from '../tree/index.js';
import {
  addressValue,
  bodyOf,
  type DefinitionsSpec,
  type DefResolver,
  findDef,
  maxNestingOf,
  recordAt,
} from './definitions.js';
import type { Language } from './language.js';
import { type IdOp, type Op, type Place, readIdOps } from './ops.js';

/** A node of a skeleton: ids and kinds only, mutable while a dry run edits it. */
export interface SkeletonNode {
  id: string | undefined;
  /** Its kind; at an instance's root, its def root's kind (a chain followed). */
  kind: string;
  children: SkeletonNode[];
  parent: SkeletonNode | undefined;
  /** At a use's place: the instance's names and the nodes its `set` inserted (both on its surface). */
  instance?: Instance;
  /** A use whose def is found nowhere: kept as written, a leaf. */
  unresolved?: true;
}

export interface Instance {
  /** The names its def exposes, each to its node (a node an op removed is detached: the name names nothing). */
  readonly exposes: Map<string, SkeletonNode>;
  /** The nodes its `set` inserted, and theirs below them. */
  readonly inserted: Set<SkeletonNode>;
}

/** Why a def has no skeleton: a cycle of definitions, nesting past the bound, or no body root. */
export type SkeletonProblem = 'cycle' | 'nesting' | 'body';

export interface DefSkeleton {
  /** The body root's skeleton (an instance root: its `instance` holds the def's exposed names). */
  readonly root: SkeletonNode;
  /** The deepest nesting of uses inside it, itself counted: 1 for a body with no use. */
  readonly depth: number;
}

/** What a use's `def` names, read at its place: a def, or why not. */
export type DefLookup =
  | { readonly def: Node; readonly address: Address }
  | { readonly problem: 'outward' | 'relative' | 'spelling' | 'unresolved' };

/** What an override's address names in an instance: a node, nothing, or why it names no node it may. */
export type OverrideTarget = { readonly node: SkeletonNode } | { readonly missing: true } | { readonly wrong: string };

/** Reports a `set` op off the surface (validation's), by the op's index and the key (`at`, `parent`). */
export type SurfaceReport = (index: number, key: 'at' | 'parent', message: string) => void;

/**
 * Skeletons over one tree: the defs it holds (and a resolver's) by node, each built once, a cycle and the nesting
 * bound found while building. One object a validation, a resolver call or a lookup.
 */
export class Skeletons {
  private readonly defs = new Map<Node, DefSkeleton | SkeletonProblem>();
  private readonly building = new Set<Node>();
  /** A build was cut at the nesting bound: what it found below the bound is not kept. */
  private cut = false;
  readonly maxNesting: number;

  constructor(
    readonly language: Language,
    readonly d: DefinitionsSpec,
    readonly root: Node | undefined,
    readonly resolve: DefResolver | undefined,
  ) {
    this.maxNesting = maxNestingOf(d);
  }

  /**
   * The def a use names: its `def` value read at its place (a relative one resolved against the use, `holder` its
   * address; inside a body or with no address, refused), then the tree's def there or the resolver's.
   */
  defOf(use: Node, holder: Address | undefined, inBody: boolean): DefLookup {
    const p = addressValue(use.params ? own(use.params, this.d.keys.def) : undefined);
    if (!p || p.subtree) return { problem: 'spelling' };
    let pattern: AddressPattern | undefined = p;
    if (p.up !== undefined) {
      if (inBody) return { problem: 'outward' };
      pattern = resolveRelative(p, holder).pattern;
      if (!pattern) return { problem: 'relative' };
    }
    if (pattern.segments.some((s) => typeof s !== 'string')) return { problem: 'spelling' };
    const def = findDef(this.d, this.root, pattern, this.resolve);
    return def ? { def, address: pattern.segments as Address } : { problem: 'unresolved' };
  }

  /** A def's skeleton, built once; a problem when it has none. */
  def(def: Node): DefSkeleton | SkeletonProblem {
    const known = this.defs.get(def);
    if (known !== undefined) return known;
    if (this.building.has(def)) return 'cycle';
    // a stack of defs past the bound: the outermost nests past it, whatever this one's own depth; nothing on the
    // stack is kept, so a def's answer never depends on where its build started
    if (this.building.size >= this.maxNesting) {
      this.cut = true;
      return 'nesting';
    }
    const body = bodyOf(def);
    if (!body) {
      this.defs.set(def, 'body');
      return 'body';
    }
    this.building.add(def);
    let out: DefSkeleton | SkeletonProblem;
    try {
      const depth = { value: 0 };
      const root = this.build(body, undefined, depth);
      if (typeof root === 'string') out = root;
      else {
        // the chain's names, then the body root's own (the outer's wins on a name both hold), each resolved in the
        // skeleton: through an inner use's instance and its exposed names too;
        // what the chain's own `set` inserted is the def's body, on its surface only as a root child or by a name
        const instance: Instance = { exposes: new Map(root.instance?.exposes), inserted: new Set() };
        root.instance = instance;
        const own = recordAt(body, this.d.keys.exposes);
        if (own)
          for (const name of Object.keys(own)) {
            const p = addressValue(own[name]);
            const t = p && this.target(root, p);
            if (t && 'node' in t) instance.exposes.set(name, t.node);
          }
        out = { root, depth: depth.value + 1 };
        if (out.depth > this.maxNesting) out = 'nesting';
      }
    } finally {
      this.building.delete(def);
    }
    if (!this.cut) this.defs.set(def, out);
    else if (this.building.size === 0) this.cut = false;
    return out;
  }

  /** A written node's skeleton, uses placed as instances; `depth` the deepest def nesting met below it. */
  build(n: Node, parent: SkeletonNode | undefined, depth: { value: number }): SkeletonNode | SkeletonProblem {
    if (n.kind === this.d.use) return this.place(n, undefined, true, parent, depth);
    const s: SkeletonNode = { id: n.id, kind: n.kind, children: [], parent };
    if (n.children)
      for (const c of n.children) {
        const k = this.build(c, s, depth);
        if (typeof k === 'string') return k;
        s.children.push(k);
      }
    return s;
  }

  /**
   * A use's instance at its place: its def's skeleton copied, the use's id at its root, its `set` dry-run (ops that
   * name no node, or one off the surface, skipped; `report` told of the latter). A use whose def is found nowhere is a
   * leaf; a def with no skeleton is the problem.
   */
  place(
    use: Node,
    holder: Address | undefined,
    inBody: boolean,
    parent: SkeletonNode | undefined,
    depth: { value: number } = { value: 0 },
    report?: SurfaceReport,
  ): SkeletonNode | SkeletonProblem {
    const found = this.defOf(use, holder, inBody);
    if (!('def' in found)) return { id: use.id, kind: use.kind, children: [], parent, unresolved: true };
    const ds = this.def(found.def);
    if (typeof ds === 'string') return ds;
    depth.value = Math.max(depth.value, ds.depth);
    const inst = copy(ds.root, parent);
    inst.id = use.id;
    const set = use.params ? own(use.params, this.d.keys.set) : undefined;
    if (isNode(set)) this.override(inst, set, report);
    return inst;
  }

  /**
   * An override's address read in an instance (_spec/definitions.md "The surface"): from its root (`.`, `./a/b`), its
   * ids then at most one exposed step, last (`./x/(exposed y)`: the node `y` the use `x` exposes). An address from the
   * root, one stepping above the instance, or one with any other form names no node an override may.
   */
  target(inst: SkeletonNode, p: AddressPattern): OverrideTarget {
    if (p.up === undefined) return { wrong: "An override names its nodes from the instance's root (./a)" };
    if (p.up > 0) return { wrong: 'An override stays inside its instance' };
    if (p.subtree) return { wrong: 'An override names one node' };
    let n: SkeletonNode | undefined = inst;
    const segs = p.segments;
    for (let i = 0; i < segs.length; i++) {
      const s = segs[i];
      if (typeof s === 'string') {
        n = childOf(n, s);
        if (!n) return { missing: true };
        continue;
      }
      if (s.kind !== this.d.exposed) return { wrong: 'An override never targets a form' };
      if (i !== segs.length - 1) return { wrong: 'An exposed step ends an address' };
      const name = exposedName(s);
      if (name === undefined) return { wrong: 'An exposed step names one exposed node' };
      if (!n.instance) return { wrong: 'An exposed step follows a use' };
      const e = n.instance.exposes.get(name);
      if (!e) return { wrong: 'Not a name the definition exposes' };
      return under(inst, e) ? { node: e } : { missing: true };
    }
    return { node: n };
  }

  /**
   * Dry-runs a use's `set` over an instance's ids, op by op: an op whose address is wrong, or names a node off the
   * surface (or any op but `set`, `unset` and `remark` at the root), is reported and skipped; one whose node is gone,
   * or that the patch work would refuse, is skipped.
   */
  override(inst: SkeletonNode, set: Node, report?: SurfaceReport): void {
    const instance = inst.instance!;
    const at = (o: IdOp, key: 'at' | 'parent'): SkeletonNode | undefined => {
      const p = o[key];
      if (!p) return undefined;
      const t = this.target(inst, p);
      if ('wrong' in t) report?.(o.index, key, t.wrong);
      if (!('node' in t)) return undefined;
      if (t.node === inst) {
        if (key === 'at' && o.op !== 'set' && o.op !== 'unset' && o.op !== 'remark') {
          report?.(o.index, key, "At the instance's root only set, unset and remark apply");
          return undefined;
        }
        return t.node;
      }
      if (!onSurface(inst, t.node)) {
        report?.(o.index, key, 'A node off the surface: its def does not expose it');
        return undefined;
      }
      return t.node;
    };
    for (const o of readIdOps(set)) {
      const a = o.at ? at(o, 'at') : undefined;
      const p = o.parent ? at(o, 'parent') : undefined;
      if ((o.at && !a) || (o.parent && !p)) continue;
      const op = plainOp(o, a && pathTo(inst, a), p && pathTo(inst, p));
      if (op) applyIdOp(inst, op, (n, parent) => this.inserted(n, parent, instance));
    }
  }

  /** A node an override inserts or replaces with, as a skeleton, its nodes on the instance's surface. */
  private inserted(n: Node, parent: SkeletonNode | undefined, instance: Instance): SkeletonNode | undefined {
    const s = this.build(n, parent, { value: 0 });
    if (typeof s === 'string') return undefined;
    visit(s, (x) => instance.inserted.add(x));
    return s;
  }
}

/** The exposed step's name: its one positional value, a string (or a symbol's name). */
export function exposedName(form: Node): string | undefined {
  const a = form.args;
  if (!a || a.length !== 1) return undefined;
  const v: Value = a[0];
  return typeof v === 'string' ? v : isSym(v) ? v.name : undefined;
}

function visit(n: SkeletonNode, f: (n: SkeletonNode) => void) {
  f(n);
  for (const c of n.children) visit(c, f);
}

/** A copy of a skeleton below `parent`: its instances' names and inserted nodes mapped to the copies. */
export function copy(n: SkeletonNode, parent: SkeletonNode | undefined): SkeletonNode {
  const map = new Map<SkeletonNode, SkeletonNode>();
  const go = (x: SkeletonNode, p: SkeletonNode | undefined): SkeletonNode => {
    const y: SkeletonNode = { id: x.id, kind: x.kind, children: [], parent: p };
    if (x.unresolved) y.unresolved = true;
    map.set(x, y);
    for (const c of x.children) y.children.push(go(c, y));
    return y;
  };
  const out = go(n, parent);
  for (const [x, y] of map) {
    if (!x.instance) continue;
    const exposes = new Map<string, SkeletonNode>();
    // a name whose node is not below the copy (removed by an op) stays detached: a fresh object under no parent
    for (const [name, e] of x.instance.exposes)
      exposes.set(name, map.get(e) ?? { id: e.id, kind: e.kind, children: [], parent: undefined });
    const inserted = new Set<SkeletonNode>();
    for (const e of x.instance.inserted) {
      const z = map.get(e);
      if (z) inserted.add(z);
    }
    y.instance = { exposes, inserted };
  }
  return out;
}

/** The first child with an id, as the patch work and `resolveAddress` find it. */
export function childOf(n: SkeletonNode, id: string): SkeletonNode | undefined {
  for (const c of n.children) if (c.id === id) return c;
  return undefined;
}

/** The node at a path of ids, or undefined. */
export function findPath(root: SkeletonNode, path: readonly string[]): SkeletonNode | undefined {
  let n: SkeletonNode | undefined = root;
  for (const id of path) {
    n = childOf(n, id);
    if (!n) return undefined;
  }
  return n;
}

/** Whether a node is `root` or below it (a removed node is under nothing). */
export function under(root: SkeletonNode, n: SkeletonNode): boolean {
  for (let x: SkeletonNode | undefined = n; x; x = x.parent) if (x === root) return true;
  return false;
}

/** The ids from `root` to a node below it, or undefined when it is not there or an id-less node is on the way. */
export function pathTo(root: SkeletonNode, n: SkeletonNode): Address | undefined {
  const out: string[] = [];
  let x: SkeletonNode | undefined = n;
  for (; x && x !== root; x = x.parent) {
    if (x.id === undefined) return undefined;
    out.push(x.id);
  }
  return x === root ? out.reverse() : undefined;
}

/**
 * Whether a node below an instance's root is on its surface (_spec/definitions.md "The surface"): a root child, a
 * node its def exposes, a node its `set` inserted, or a node on the surface of a use that is itself on it.
 */
export function onSurface(inst: SkeletonNode, n: SkeletonNode): boolean {
  const chain: SkeletonNode[] = [];
  for (let x: SkeletonNode | undefined = n; x; x = x.parent) {
    chain.push(x);
    if (x === inst) break;
  }
  if (chain[chain.length - 1] !== inst) return false;
  chain.reverse();
  const judge = (s: number): boolean => {
    const top = chain[s];
    if (chain.length - 1 - s <= 1) return true;
    const reached = (x: SkeletonNode) =>
      !!top.instance && (top.instance.inserted.has(x) || [...top.instance.exposes.values()].includes(x));
    if (reached(n)) return true;
    for (let k = s + 1; k < chain.length - 1; k++) {
      const x = chain[k];
      if (x.instance && (k === s + 1 || reached(x))) return judge(k);
    }
    return false;
  };
  return judge(0);
}

/** An op of ids from an override's op, its addresses read to paths from the instance's root. */
function plainOp(o: IdOp, at: Address | undefined, parent: Address | undefined): Op | undefined {
  switch (o.op) {
    case 'set':
    case 'unset':
    case 'remark':
    case 'set-rows':
      // what they change is no id: they need their node, already found
      return undefined;
    case 'remove':
      return at ? { op: 'remove', at } : undefined;
    case 'insert':
      return parent && o.place && o.node ? { op: 'insert', parent, place: o.place, node: o.node } : undefined;
    case 'move':
      return at && parent && o.place
        ? { op: 'move', at, parent, place: o.place, ...(o.rename !== undefined ? { rename: o.rename } : {}) }
        : undefined;
    case 'replace':
      return at && o.node ? { op: 'replace', at, node: o.node } : undefined;
  }
}

/** Whether a parent has a child without an id: an insert, remove or move under it is refused. */
const anonymous = (n: SkeletonNode) => n.children.some((c) => c.id === undefined);

/** Whether `a` is `b` or below it, by ids. */
const isUnder = (a: Address, b: Address) => a.length >= b.length && b.every((s, i) => a[i] === s);

/** Where a place puts a node among a parent's children (the node itself out of them); -1 when it names no sibling. */
function position(p: SkeletonNode, place: Place): number {
  if ('last' in place) return p.children.length;
  if (place.after === null) return 0;
  const k = childOf(p, place.after);
  return k ? p.children.indexOf(k) + 1 : -1;
}

/**
 * Applies one op to a skeleton's ids, as the patch work does (_spec/patches.md "Patches", Eight ops): false when the
 * work would refuse it (a node or parent missing, the root removed or moved, an id missing, malformed or taken, a
 * place naming no sibling, a move under itself, a parent with an id-less child), and then nothing changes. `make`
 * builds an embedded node's skeleton. Values are not read: `set`, `unset`, `remark` and `set-rows` need their node.
 */
export function applyIdOp(
  root: SkeletonNode,
  op: Op,
  make: (n: Node, parent: SkeletonNode | undefined) => SkeletonNode | undefined,
): boolean {
  switch (op.op) {
    case 'set':
    case 'unset':
    case 'remark':
    case 'set-rows':
      return findPath(root, op.at) !== undefined;
    case 'insert': {
      const p = findPath(root, op.parent);
      const n = op.node;
      if (!p || !isNode(n) || !KindPattern.test(n.kind) || anonymous(p)) return false;
      if (n.id === undefined || !IdPattern.test(n.id) || childOf(p, n.id)) return false;
      const i = position(p, op.place);
      if (i < 0) return false;
      const s = make(n, p);
      if (!s) return false;
      p.children.splice(i, 0, s);
      return true;
    }
    case 'remove': {
      if (!op.at.length) return false;
      const p = findPath(root, op.at.slice(0, -1));
      const d = p && childOf(p, op.at[op.at.length - 1]);
      if (!p || !d || anonymous(p)) return false;
      p.children.splice(p.children.indexOf(d), 1);
      d.parent = undefined;
      return true;
    }
    case 'move': {
      if (!op.at.length) return false;
      if (op.rename !== undefined && !IdPattern.test(op.rename)) return false;
      const src = findPath(root, op.at.slice(0, -1));
      const d = src && childOf(src, op.at[op.at.length - 1]);
      const dst = findPath(root, op.parent);
      if (!src || !d || !dst || isUnder(op.parent, op.at) || anonymous(src) || anonymous(dst)) return false;
      const id = op.rename ?? d.id!;
      const taken = childOf(dst, id);
      if (taken && taken !== d) return false;
      const place = op.place;
      if (!('last' in place) && place.after !== null) {
        const k = childOf(dst, place.after);
        if (!k || k === d) return false;
      }
      src.children.splice(src.children.indexOf(d), 1);
      const i = position(dst, place);
      dst.children.splice(i, 0, d);
      d.id = id;
      d.parent = dst;
      return true;
    }
    case 'replace': {
      const d = findPath(root, op.at);
      const n = op.node;
      if (!d || !isNode(n) || !KindPattern.test(n.kind) || n.id !== d.id) return false;
      const s = make(n, d.parent);
      if (!s) return false;
      // what named a node of the old content names the node at the same ids in the new one, as a ref does
      const old = { id: d.id, kind: d.kind, children: d.children, parent: undefined } as SkeletonNode;
      for (const c of old.children) c.parent = old;
      d.kind = s.kind;
      d.children = s.children;
      for (const c of d.children) c.parent = d;
      d.unresolved = s.unresolved;
      if (s.instance) d.instance = s.instance;
      else if (d.instance && d !== root) delete d.instance;
      for (let x: SkeletonNode | undefined = d; x; x = x.parent) if (x.instance) remap(x.instance, old, d);
      return true;
    }
  }
}

/** An instance's names and inserted nodes that were below `old`: the node at the same ids below `now`, or detached. */
function remap(instance: Instance, old: SkeletonNode, now: SkeletonNode) {
  for (const [name, e] of instance.exposes) {
    if (!under(old, e)) continue;
    const rel = pathTo(old, e);
    const n = rel && findPath(now, rel);
    instance.exposes.set(name, n ?? { id: e.id, kind: e.kind, children: [], parent: undefined });
  }
}

/** A skeleton of a written node with no definitions read: ids and kinds (the dry run's own test reads it). */
export function plainSkeleton(n: Node, parent?: SkeletonNode): SkeletonNode {
  const s: SkeletonNode = { id: n.id, kind: n.kind, children: [], parent };
  if (n.children) for (const c of n.children) s.children.push(plainSkeleton(c, s));
  return s;
}

/** The address segments of a selected node as ids, or undefined when a form names it. */
export const idsOf = (segments: readonly Segment[]): Address | undefined =>
  segments.every((s) => typeof s === 'string') ? (segments as Address) : undefined;

/**
 * Applies ops to a skeleton's ids in order, stopping at the first the patch work would refuse: its index, or
 * undefined when every op applies. What `applyPatch` does to ids, all or nothing (a test holds them equal).
 */
export function dryRunIds(root: SkeletonNode, ops: readonly Op[]): number | undefined {
  for (let i = 0; i < ops.length; i++) if (!applyIdOp(root, ops[i], (n, p) => plainSkeleton(n, p))) return i;
  return undefined;
}

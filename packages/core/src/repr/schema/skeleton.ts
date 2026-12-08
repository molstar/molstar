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
//
// Skeletons are immutable and shared: a use with no `set` places its def's skeleton by reference (one node, its id),
// and a `set` copies only the paths its ops change; an exposed name is an id path from its instance's root, rewritten
// as a ref is by the moves. The placed nodes (a shared instance at every place) are a number summed over the distinct
// ones and checked against the language's `maxNodes`, so memory stays the distinct nodes and the bound expansion's.

import { isUnder } from '../tree/address.js';
import {
  type Address,
  type AddressPattern,
  IdPattern,
  isNode,
  isRecord,
  KindPattern,
  type Node,
  own,
  resolveAddress,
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
  maxNodesOf,
  nameOf,
  recordAt,
  type ResolvedDef,
} from './definitions.js';
import type { Language } from './language.js';
import { type IdOp, type Op, type Place, readIdOps } from './ops.js';

/** A node of a skeleton: ids and kinds only, immutable, shared between the instances that hold it. */
export interface SkeletonNode {
  readonly id: string | undefined;
  /** Its kind; at an instance's root, its def root's kind (a chain followed). */
  readonly kind: string;
  readonly children: readonly SkeletonNode[];
  /** At a use's place: the names its def exposes and who owns its inserts. */
  readonly instance?: Instance;
  /** A use whose def is found nowhere: kept as written, a leaf. */
  readonly unresolved?: true;
  /** The override that inserted it (an instance's `owner`): on that instance's surface. */
  readonly insertedBy?: object;
  /** The nodes placed in its params (a use's: its arguments), each counted as `placed` counts. */
  readonly slots?: number;
  /**
   * The written node it was built from: a body's node, a node an override embeds, or at an instance's root its use;
   * what link integrity follows a node of an instance by (`Skeletons.originAddress`).
   */
  readonly origin?: Node;
}

export interface Instance {
  /** The names its def exposes, each to an id path from the instance's root; undefined: the name names nothing. */
  readonly exposes: ReadonlyMap<string, Address | undefined>;
  /** The token its `set`'s inserts carry (`SkeletonNode.insertedBy`). */
  readonly owner: object;
  /** The tokens of its def's chain's sets: their inserts are on its surface as its own are. */
  readonly chained?: readonly object[];
}

/**
 * Why a def has no skeleton: it is on a cycle of definitions, or reaches one; nesting past the bound; more placed nodes than
 * the bound; no body root.
 */
export type SkeletonProblem = 'cycle' | 'reach' | 'nesting' | 'nodes' | 'body';

export interface DefSkeleton {
  /** The body root's skeleton (an instance root: its `instance` holds the def's exposed names). */
  readonly root: SkeletonNode;
  /** The deepest nesting of uses inside it, itself counted: 1 for a body with no use. */
  readonly depth: number;
  /** Its body root's exposed names it cannot read, or that reach off a nested use's surface: why, by name. */
  readonly exposeIssues: ReadonlyMap<string, string>;
}

/** What a use's `def` names, read at its place: a def, or why not. */
export type DefLookup =
  | { readonly def: Node; readonly address: Address }
  | { readonly problem: 'outward' | 'relative' | 'spelling' | 'unresolved' };

/** What an override's address names in an instance: an id path, nothing, or why it names no node it may. */
export type OverrideTarget =
  | { readonly path: Address }
  | { readonly missing: true }
  /** Malformed: the address names no node an override may (`repr.patch.op`); else well formed, off the surface. */
  | { readonly wrong: string; readonly malformed?: true };

/** What a use's `set` does wrong, by op: off the surface, or an inserted use with no instance. */
export type OverrideIssue = 'surface' | 'op' | Exclude<SkeletonProblem, 'body'>;

/**
 * An override's address read at an op of a use's `set`, in the instance the earlier ops left (`state`): by default
 * `Skeletons.target`; link integrity reads it to follow a rename (patch/def-refs.ts).
 */
export type OverrideAddress = (o: IdOp, key: 'at' | 'parent', state: SkeletonNode) => OverrideTarget;

/** Reports an op of a use's `set` (validation's), by its index and key (`at`, `parent`; `node` for an insert). */
export type OverrideReport = (
  index: number,
  key: 'at' | 'parent' | 'node',
  issue: OverrideIssue,
  message: string,
) => void;

/**
 * Skeletons over one tree: the defs it holds (and a resolver's, asked once an address) by node, each built once, a
 * cycle, the nesting bound and the node bound found while building. One object a validation or a selection.
 */
export class Skeletons {
  private readonly defs = new Map<Node, DefSkeleton | SkeletonProblem>();
  private readonly building: Node[] = [];
  /** The defs found on a cycle. */
  private readonly members = new Set<Node>();
  /** A build was cut at a bound: what it found below the cut is not kept. */
  private cut = false;
  private readonly lookup: DefResolver | undefined;
  readonly maxNesting: number;
  readonly maxNodes: number;
  /** A skeleton's placed nodes, up to one past the bound (shared nodes counted once a place, never materialized). */
  private readonly sizes = new WeakMap<SkeletonNode, number>();
  /** The defs found, each at the address a use named it by; their nodes' addresses read once a def. */
  private readonly defAt = new Map<Node, { readonly address: Address; readonly resolved: boolean }>();
  private readonly addressed = new Set<Node>();
  private readonly addresses = new WeakMap<Node, string>();

  constructor(
    readonly language: Language,
    readonly d: DefinitionsSpec,
    readonly root: Node | undefined,
    resolve: DefResolver | undefined,
  ) {
    this.maxNesting = maxNestingOf(d);
    this.maxNodes = maxNodesOf(d);
    if (resolve) {
      // one answer an address: a resolver making fresh objects reads as one def, and is asked once
      const memo = new Map<string, ResolvedDef | undefined>();
      this.lookup = (a) => {
        const key = a.join('/');
        if (!memo.has(key)) memo.set(key, resolve(a));
        return memo.get(key);
      };
    }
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
    const def = findDef(this.d, this.root, pattern, this.lookup);
    if (!def) return { problem: 'unresolved' };
    const address = pattern.segments as Address;
    if (!this.defAt.has(def))
      this.defAt.set(def, { address, resolved: !this.root || def !== resolveAddress(this.root, address) });
    return { def, address };
  }

  /**
   * Where a skeleton's origin is written (_spec/patches.md "Patches", Link integrity): `T` and its address in the tree
   * for a node of a def the tree holds, `R` and the resolver's address and the path below it for a resolver's; undefined
   * for a node an override embeds (no address: it is named through its op). Each def found is read once, on demand.
   */
  originAddress(origin: Node | undefined): string | undefined {
    if (!origin) return undefined;
    const known = this.addresses.get(origin);
    if (known !== undefined || this.addressed.size === this.defAt.size) return known;
    for (const [def, at] of this.defAt) {
      if (this.addressed.has(def)) continue;
      this.addressed.add(def);
      const tag = at.resolved ? 'R' : 'T';
      const walk = (n: Node, a: Address) => {
        if (!this.addresses.has(n)) this.addresses.set(n, `${tag}${a.join('/')}`);
        for (const c of n.children ?? []) if (c.id !== undefined) walk(c, [...a, c.id]);
      };
      walk(def, at.address);
      const found = this.addresses.get(origin);
      if (found !== undefined) return found;
    }
    return undefined;
  }

  /** A def's skeleton, built once; a problem when it has none. */
  def(def: Node): DefSkeleton | SkeletonProblem {
    const known = this.defs.get(def);
    if (known !== undefined) return known;
    const at = this.building.indexOf(def);
    if (at >= 0) {
      for (const x of this.building.slice(at)) this.members.add(x);
      return 'cycle';
    }
    // a stack of defs at the bound: the outermost nests past it, whatever this one's own depth; nothing on the stack
    // is kept, so a def's answer never depends on where its build started
    if (this.building.length >= this.maxNesting) {
      this.cut = true;
      return 'nesting';
    }
    const body = bodyOf(def);
    if (!body) {
      this.defs.set(def, 'body');
      return 'body';
    }
    this.building.push(def);
    let out: DefSkeleton | SkeletonProblem;
    try {
      const depth = { value: 0 };
      const root = this.build(body, depth);
      if (typeof root === 'string') out = root;
      else {
        out = this.exposing(root, body, depth.value + 1);
        if (out.depth > this.maxNesting) out = 'nesting';
        else if (this.placed(out.root) > this.maxNodes) out = 'nodes';
      }
    } finally {
      this.building.pop();
    }
    if (out === 'cycle' || out === 'reach') out = this.members.has(def) ? 'cycle' : 'reach';
    if (!this.cut) this.defs.set(def, out);
    else if (!this.building.length) this.cut = false;
    return out;
  }

  /**
   * A body root's instance: the chain's names, then the body root's own (the outer's winning on a name both hold),
   * each resolved through the skeleton and judged on the surface of a use it passes (_spec/definitions.md "The
   * surface"). What a chain's `set` inserted is on its surface, as what a use's own `set` inserts is.
   */
  private exposing(root: SkeletonNode, body: Node, depth: number): DefSkeleton {
    const exposes = new Map(root.instance?.exposes);
    const issues = new Map<string, string>();
    const names = recordAt(body, this.d.keys.exposes);
    if (names)
      for (const name of Object.keys(names)) {
        const p = addressValue(names[name]);
        if (!p || p.up !== 0) continue; // not a relative address from the root: validation's shape issue
        const t = this.target(root, p);
        if ('wrong' in t) issues.set(name, t.wrong);
        else if ('missing' in t) exposes.set(name, undefined);
        else if (!reachable(root, t.path)) issues.set(name, "A node off a use's surface: its def does not expose it");
        else exposes.set(name, t.path);
      }
    for (const name of issues.keys()) exposes.delete(name);
    // a chain's inserts are children of this instance's root's content: on its surface, as a nested use's are
    const chained = root.instance ? [...(root.instance.chained ?? []), root.instance.owner] : undefined;
    return {
      root: { ...root, instance: { exposes, owner: {}, ...(chained ? { chained } : {}) } },
      depth,
      exposeIssues: issues,
    };
  }

  /** A written node's skeleton, uses placed as instances; `token` marks it inserted by that override. */
  build(n: Node, depth: { value: number }, token?: object): SkeletonNode | SkeletonProblem {
    if (n.kind === this.d.use) {
      const p = this.place(n, undefined, true, depth);
      // an inserted use is on its instance's surface, its own instance's nodes on its own surface only
      return typeof p === 'string' || !token ? p : { ...p, insertedBy: token };
    }
    const slots = n.params ? this.slotSize(n.params, true, depth) : 0;
    if (typeof slots === 'string') return slots;
    const children: SkeletonNode[] = [];
    if (n.children)
      for (const c of n.children) {
        const k = this.build(c, depth, token);
        if (typeof k === 'string') return k;
        children.push(k);
      }
    return {
      id: n.id,
      kind: n.kind,
      children,
      origin: n,
      ...(token ? { insertedBy: token } : {}),
      ...(slots ? { slots } : {}),
    };
  }

  /**
   * The nodes a value places (_spec/schema.md "Definitions", The instance skeleton): a node in it as `placed` counts
   * it, a use as its instance; up to one past the bound, or the problem of a use in it with no instance.
   */
  private slotSize(v: Value, inBody: boolean, depth: { value: number }): number | SkeletonProblem {
    let s = 0;
    const add = (x: Value): SkeletonProblem | undefined => {
      if (s > this.maxNodes) return undefined;
      if (isNode(x)) {
        const k = x.kind === this.d.use ? this.place(x, undefined, inBody, depth) : this.build(x, depth);
        if (typeof k === 'string') return k;
        s += this.placed(k);
      } else if (Array.isArray(x)) {
        for (const y of x) {
          const r = add(y);
          if (r) return r;
        }
      } else if (isRecord(x)) {
        for (const key of Object.keys(x)) {
          const y = x[key];
          if (y === undefined) continue;
          const r = add(y);
          if (r) return r;
        }
      }
      return undefined;
    };
    const r = add(v);
    return r ?? Math.min(s, this.maxNodes + 1);
  }

  /**
   * The nodes placed at a skeleton (_spec/definitions.md "Bounded"): itself, its slots and its children's, a shared
   * instance once at every place; computed by sums over the distinct nodes, never by materializing, and counting
   * stops one past `maxNodes`.
   */
  placed(n: SkeletonNode): number {
    const known = this.sizes.get(n);
    if (known !== undefined) return known;
    let s = 1 + (n.slots ?? 0);
    for (const c of n.children) {
      if (s > this.maxNodes) break;
      s += this.placed(c);
    }
    s = Math.min(s, this.maxNodes + 1);
    this.sizes.set(n, s);
    return s;
  }

  /**
   * A use's instance at its place: its def's skeleton under the use's id (shared, one node), its arguments' nodes in
   * its slots, its `set` dry-run on a copy of the paths it changes (ops that name no node, or one off the surface,
   * skipped; `report` told of the latter). A use whose def is found nowhere is a leaf; a def with no skeleton, an
   * inserted use with none, or an instance placing more nodes than `maxNodes` is the problem.
   */
  place(
    use: Node,
    holder: Address | undefined,
    inBody: boolean,
    depth: { value: number } = { value: 0 },
    report?: OverrideReport,
    address?: OverrideAddress,
  ): SkeletonNode | SkeletonProblem {
    const bare = this.bare(use, holder, inBody, depth);
    if (typeof bare === 'string' || bare.unresolved) return bare;
    const set = use.params ? own(use.params, this.d.keys.set) : undefined;
    let inst: SkeletonNode | SkeletonProblem = bare;
    if (isNode(set)) inst = this.override(inst, set, depth, report, address);
    return typeof inst !== 'string' && this.placed(inst) > this.maxNodes ? 'nodes' : inst;
  }

  /**
   * A use's instance before its `set`: its def's skeleton under the use's id, its arguments' nodes in its slots, its
   * origin the use; a leaf when its def is found nowhere, or the problem of a def with no skeleton.
   */
  bare(
    use: Node,
    holder: Address | undefined,
    inBody: boolean,
    depth: { value: number } = { value: 0 },
  ): SkeletonNode | SkeletonProblem {
    const found = this.defOf(use, holder, inBody);
    if (!('def' in found)) return { id: use.id, kind: use.kind, children: [], unresolved: true, origin: use };
    const ds = this.def(found.def);
    if (typeof ds === 'string') return ds;
    depth.value = Math.max(depth.value, ds.depth);
    const w = use.params ? own(use.params, this.d.keys.with) : undefined;
    const args = w === undefined ? 0 : this.slotSize(w, inBody, depth);
    if (typeof args === 'string') return args;
    const slots = args ? { slots: (ds.root.slots ?? 0) + args } : {};
    const set = use.params ? own(use.params, this.d.keys.set) : undefined;
    return isNode(set)
      ? { ...ds.root, id: use.id, origin: use, instance: { ...ds.root.instance!, owner: {} }, ...slots }
      : { ...ds.root, id: use.id, origin: use, ...slots };
  }

  /**
   * An override's address read in an instance (_spec/definitions.md "The surface"): from its root (`.`, `./a/b`), its
   * ids then at most one exposed step, last (`./x/(exposed y)`: the node `y` the use `x` exposes). An address from the
   * root, one stepping above the instance, or one with any other form names no node an override may.
   */
  target(inst: SkeletonNode, p: AddressPattern): OverrideTarget {
    if (p.up === undefined)
      return { wrong: "An override names its nodes from the instance's root (./a)", malformed: true };
    if (p.up > 0) return { wrong: 'An override stays inside its instance', malformed: true };
    if (p.subtree) return { wrong: 'An override names one node', malformed: true };
    let n: SkeletonNode | undefined = inst;
    const segs = p.segments;
    for (let i = 0; i < segs.length; i++) {
      const s = segs[i];
      if (typeof s === 'string') {
        n = childOf(n, s);
        if (!n) return { missing: true };
        continue;
      }
      if (s.kind !== this.d.exposed) return { wrong: 'An override never targets a form', malformed: true };
      if (i !== segs.length - 1) return { wrong: 'An exposed step ends an address', malformed: true };
      const name = nameOf(s);
      if (name === undefined) return { wrong: 'An exposed step names one exposed node', malformed: true };
      if (!n.instance) return { wrong: 'An exposed step follows a use' };
      if (!n.instance.exposes.has(name)) return { wrong: 'Not a name the definition exposes' };
      const e = n.instance.exposes.get(name);
      const path = e && [...(segs.slice(0, i) as Address), ...e];
      return path && findPath(inst, path) ? { path } : { missing: true };
    }
    return { path: segs as Address };
  }

  /**
   * Dry-runs a use's `set` over an instance's ids, op by op: an op whose address is wrong, or names a node off the
   * surface (or any op but `set`, `unset` and `remark` at the root), is reported and skipped; one whose node is gone,
   * or that the patch work would refuse, is skipped; an inserted use with no instance is reported, and is the
   * instance's problem.
   */
  private override(
    inst: SkeletonNode,
    set: Node,
    depth: { value: number },
    report?: OverrideReport,
    address?: OverrideAddress,
  ): SkeletonNode | SkeletonProblem {
    let problem: SkeletonProblem | undefined;
    for (const o of readIdOps(set)) {
      const r = this.overrideOp(inst, o, depth, report, address);
      if (r === undefined) continue;
      if (typeof r === 'string') problem ??= r;
      else inst = r;
    }
    return problem ?? inst;
  }

  /**
   * One op of a use's `set` dry-run on the instance the earlier ops left: the next instance, undefined when the op is
   * skipped (its address wrong, off the surface, naming no node, or refused as the patch work refuses it), or the
   * problem of an inserted use with no instance (reported). `address` reads its addresses (by default `target`).
   */
  overrideOp(
    inst: SkeletonNode,
    o: IdOp,
    depth: { value: number },
    report?: OverrideReport,
    address?: OverrideAddress,
  ): SkeletonNode | SkeletonProblem | undefined {
    const owner = inst.instance!.owner;
    const at = (o: IdOp, key: 'at' | 'parent', root: SkeletonNode): Address | undefined => {
      const p = o[key];
      if (!p) return undefined;
      const t = address ? address(o, key, root) : this.target(root, p);
      if ('wrong' in t) report?.(o.index, key, t.malformed ? 'op' : 'surface', t.wrong);
      if (!('path' in t)) return undefined;
      if (!t.path.length) {
        if (key === 'at' && o.op !== 'set' && o.op !== 'unset' && o.op !== 'remark') {
          report?.(o.index, key, 'surface', "At the instance's root only set, unset and remark apply");
          return undefined;
        }
        return t.path;
      }
      if (!onSurface(root, t.path)) {
        report?.(o.index, key, 'surface', 'A node off the surface: its def does not expose it');
        return undefined;
      }
      return t.path;
    };
    const a = o.at ? at(o, 'at', inst) : undefined;
    const p = o.parent ? at(o, 'parent', inst) : undefined;
    if ((o.at && !a) || (o.parent && !p)) return undefined;
    const op = plainOp(o, a, p);
    if (!op) return undefined;
    const r = applyIdOp(inst, op, (n) => this.build(n, depth, owner));
    if (typeof r === 'string') {
      if (r === 'body') return undefined;
      report?.(o.index, 'node', r, problemMessage(r));
      return r;
    }
    return r || undefined;
  }
}

/** What an inserted use's missing instance is, said at the op. */
function problemMessage(p: Exclude<SkeletonProblem, 'body'>): string {
  switch (p) {
    case 'cycle':
      return 'The inserted use reaches the definition it sits in';
    case 'reach':
      return "The inserted use's definition reaches a cycle of definitions";
    case 'nesting':
      return 'The inserted use nests past the bound';
    case 'nodes':
      return 'The instances place more nodes than the bound';
  }
}

/** The first child with an id, as the patch work and `resolveAddress` find it. */
export function childOf(n: SkeletonNode, id: string): SkeletonNode | undefined {
  for (const c of n.children) if (c.id === id) return c;
  return undefined;
}

/** The node at a path of ids, or undefined. */
export function findPath(root: SkeletonNode, path: Address): SkeletonNode | undefined {
  let n: SkeletonNode | undefined = root;
  for (const id of path) {
    n = childOf(n, id);
    if (!n) return undefined;
  }
  return n;
}

/** The nodes from `root` along a path of ids, `root` first, or undefined when a step is missing. */
export function chainOf(root: SkeletonNode, path: Address): SkeletonNode[] | undefined {
  const out = [root];
  let n: SkeletonNode | undefined = root;
  for (const id of path) {
    n = childOf(n, id);
    if (!n) return undefined;
    out.push(n);
  }
  return out;
}

/** An instance's exposed paths, each joined, read once an instance. */
const ExposedSets = new WeakMap<Instance, ReadonlySet<string>>();
function exposedSet(i: Instance): ReadonlySet<string> {
  let s = ExposedSets.get(i);
  if (!s) {
    s = new Set([...i.exposes.values()].filter((p): p is Address => !!p).map((p) => p.join('/')));
    ExposedSets.set(i, s);
  }
  return s;
}

/** Whether a node's insert token is an instance's own `set`'s or its def's chain's. */
const inserted = (i: Instance, by: object | undefined) =>
  by !== undefined && (by === i.owner || (i.chained?.includes(by) ?? false));

/**
 * Whether the last node of a chain is on the surface of the instance at `chain[s]` (`ids` the chain's path from
 * `chain[0]`): a root child, a node its def exposes, a node its `set` inserted, or a node on the surface of a use
 * that is itself on it.
 */
function judge(chain: readonly SkeletonNode[], ids: Address, s: number): boolean {
  const last = chain.length - 1;
  if (last - s <= 1) return true;
  const inst = chain[s].instance;
  const reached = (j: number) =>
    !!inst && (inserted(inst, chain[j].insertedBy) || exposedSet(inst).has(ids.slice(s, j).join('/')));
  if (reached(last)) return true;
  for (let k = s + 1; k < last; k++) if (chain[k].instance && (k === s + 1 || reached(k))) return judge(chain, ids, k);
  return false;
}

/**
 * Whether the node at a path below an instance's root is on its surface (_spec/definitions.md "The surface"): a root
 * child, a node its def exposes, a node its `set` inserted, or a node on the surface of a use that is itself on it.
 */
export function onSurface(inst: SkeletonNode, path: Address): boolean {
  const chain = chainOf(inst, path);
  return !!chain && judge(chain, path, 0);
}

/**
 * Whether a body root reaches the node at a path: through the instance of the first use on the way (the body root's
 * own, for a chain), only on its surface; the body's own nodes, always.
 */
function reachable(root: SkeletonNode, path: Address): boolean {
  const chain = chainOf(root, path);
  if (!chain) return false;
  if (root.instance) return judge(chain, path, 0);
  for (let k = 1; k < chain.length - 1; k++) if (chain[k].instance) return judge(chain, path, k);
  return true;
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

/** Where a place puts a node among a parent's children (the node itself out of them); -1 when it names no sibling. */
function position(children: readonly SkeletonNode[], place: Place): number {
  if ('last' in place) return children.length;
  if (place.after === null) return 0;
  const i = children.findIndex((c) => c.id === place.after);
  return i < 0 ? -1 : i + 1;
}

/** The skeleton with the node at `path` made `f(node)`, the nodes on the way copied, the rest shared. */
function update(n: SkeletonNode, path: Address, i: number, f: (n: SkeletonNode) => SkeletonNode) {
  if (i === path.length) return f(n);
  const k = n.children.findIndex((c) => c.id === path[i]);
  const children = n.children.slice();
  children[k] = update(n.children[k], path, i + 1, f);
  return { ...n, children };
}

/**
 * The instances on the way to `path` with their exposed names rewritten (`fn` from an id path from the root to the
 * new one, undefined when it names nothing), as refs follow a move or dangle on a remove.
 */
function rewrite(
  n: SkeletonNode,
  path: Address,
  i: number,
  prefix: Address,
  fn: (abs: Address) => Address | undefined,
): SkeletonNode {
  let instance = n.instance;
  if (instance) {
    let changed = false;
    const exposes = new Map<string, Address | undefined>();
    for (const [name, e] of instance.exposes) {
      const w = e && fn([...prefix, ...e]);
      const rel = w && isUnder(w, prefix) ? w.slice(prefix.length) : undefined;
      if (rel?.join('/') !== e?.join('/')) changed = true;
      exposes.set(name, rel);
    }
    if (changed) instance = { ...instance, exposes };
  }
  let children = n.children;
  if (i < path.length) {
    const k = children.findIndex((c) => c.id === path[i]);
    const c = rewrite(children[k], path, i + 1, [...prefix, path[i]], fn);
    if (c !== children[k]) {
      const copy = children.slice();
      copy[k] = c;
      children = copy;
    }
  }
  return instance === n.instance && children === n.children ? n : { ...n, children, instance };
}

/**
 * Applies one op to a skeleton's ids, as the patch work does (_spec/patches.md "Patches", Eight ops): the new root,
 * or false when the work would refuse it (a node or parent missing, the root removed or moved, an id missing,
 * malformed or taken, a place naming no sibling, a move under itself, a parent with an id-less child), or the problem
 * of a node `make` could not build. Values are not read: `set`, `unset`, `remark` and `set-rows` need their node.
 */
export function applyIdOp(
  root: SkeletonNode,
  op: Op,
  make: (n: Node) => SkeletonNode | SkeletonProblem,
): SkeletonNode | false | SkeletonProblem {
  switch (op.op) {
    case 'set':
    case 'unset':
    case 'remark':
    case 'set-rows':
      return findPath(root, op.at) ? root : false;
    case 'insert': {
      const p = findPath(root, op.parent);
      const n = op.node;
      if (!p || !isNode(n) || !KindPattern.test(n.kind) || anonymous(p)) return false;
      if (n.id === undefined || !IdPattern.test(n.id) || childOf(p, n.id)) return false;
      const i = position(p.children, op.place);
      if (i < 0) return false;
      const s = make(n);
      if (typeof s === 'string') return s;
      return update(root, op.parent, 0, (x) => ({
        ...x,
        children: [...x.children.slice(0, i), s, ...x.children.slice(i)],
      }));
    }
    case 'remove': {
      if (!op.at.length) return false;
      const from = op.at.slice(0, -1);
      const p = findPath(root, from);
      const d = p && childOf(p, op.at[op.at.length - 1]);
      if (!p || !d || anonymous(p)) return false;
      const r = update(root, from, 0, (x) => ({ ...x, children: x.children.filter((c) => c !== d) }));
      return rewrite(r, from, 0, [], (abs) => (isUnder(abs, op.at) ? undefined : abs));
    }
    case 'move': {
      if (!op.at.length) return false;
      if (op.rename !== undefined && !IdPattern.test(op.rename)) return false;
      const from = op.at.slice(0, -1);
      const src = findPath(root, from);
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
      const out = update(root, from, 0, (x) => ({ ...x, children: x.children.filter((c) => c !== d) }));
      const moved = { ...d, id };
      const into = update(out, op.parent, 0, (x) => {
        const i = position(x.children, place);
        return { ...x, children: [...x.children.slice(0, i), moved, ...x.children.slice(i)] };
      });
      const to = [...op.parent, id];
      return rewrite(into, from, 0, [], (abs) => (isUnder(abs, op.at) ? [...to, ...abs.slice(op.at.length)] : abs));
    }
    case 'replace': {
      const d = findPath(root, op.at);
      const n = op.node;
      if (!d || !isNode(n) || !KindPattern.test(n.kind) || n.id !== d.id) return false;
      const s = make(n);
      if (typeof s === 'string') return s;
      // a name below it names the node at the same ids in the new content, as a ref does
      return update(root, op.at, 0, (x) => ({
        ...s,
        id: x.id,
        instance: s.instance ?? (op.at.length ? undefined : x.instance),
      }));
    }
  }
}

/** A skeleton of a written node with no definitions read: ids and kinds (the dry run's own test reads it). */
export function plainSkeleton(n: Node): SkeletonNode {
  return { id: n.id, kind: n.kind, children: (n.children ?? []).map(plainSkeleton) };
}

/** The address segments of a selected node as ids, or undefined when a form names it. */
export const idsOf = (segments: readonly Segment[]): Address | undefined =>
  segments.every((s) => typeof s === 'string') ? (segments as Address) : undefined;

/**
 * Applies ops to a skeleton's ids in order, stopping at the first the patch work would refuse: the new root, or the
 * index of that op. What `applyPatch` does to ids, all or nothing (a test holds them equal).
 */
export function dryRunIds(root: SkeletonNode, ops: readonly Op[]): SkeletonNode | number {
  let r = root;
  for (let i = 0; i < ops.length; i++) {
    const next = applyIdOp(r, ops[i], plainSkeleton);
    if (!next || typeof next === 'string') return i;
    r = next;
  }
  return r;
}

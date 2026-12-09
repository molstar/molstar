/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

// The instance skeleton (_spec/schema.md "Definitions", The instance skeleton; _spec/definitions.md "The surface"): a
// def's body as written, its chain followed, the uses inside it placed as their instances, every use's `set` dry-run
// over ids (inserts, removes, moves, renames, replaces), holes left unfilled. Validation (a use's kind, its `set`'s
// surface), refs through a use in the written tree, the exposed step's resolver and expansion read it. The dry run
// (override-run.ts) is the patch work's on ids: the same op refused for the same reason (a test holds them equal), so
// an override's ids are judged where `applyPatch` would find them.
//
// Skeletons are immutable and shared: a use with no `set` places its def's skeleton by reference (one node, its id),
// and a `set` copies only the paths its ops change; an exposed name is an id path from its instance's root, rewritten
// as a ref is by the moves. The placed values (a shared instance at every place) are a number summed over the distinct
// objects and checked against the language's `maxNodes`, so memory stays the distinct nodes and the bound expansion's.

import {
  type Address,
  type AddressPattern,
  isColumn,
  isNode,
  isRecord,
  type Node,
  own,
  resolveAddress,
  resolveRelative,
  type Segment,
  type Value,
  type ValueRecord,
} from '../tree/index.js';
import { isAtomObject } from '../tree/values.js';
import {
  addressValue,
  bodyOf,
  type DefinitionsSpec,
  type DefResolver,
  findDef,
  keyRecord,
  maxNestingOf,
  maxNodesOf,
  recordAt,
  type RecordReading,
  recordReading,
  type ResolvedDef,
  parametersOf,
} from './definitions.js';
import type { Language } from './language.js';
import type { IdOp } from './ops.js';
import { overrideOpIn, runOverride, targetIn } from './override-run.js';
import { heldNodes, slotsNodes, valueNodes } from './placed.js';

export { applyIdOp, dryRunIds, plainSkeleton } from './override-run.js';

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
  /**
   * The values placed in its params (a use's: its arguments), each counted as `placed` counts, and in its custom data
   * and args as written (no use in them is placed).
   */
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
 * Why a def has no skeleton: it is on a cycle of definitions, or reaches one; nesting past the bound; more placed
 * values than the bound; no body root.
 */
export type SkeletonProblem = 'cycle' | 'reach' | 'nesting' | 'nodes' | 'body';

/** Why a use built inside another has no instance: a use whose def has no body is a leaf there. */
export type InstanceProblem = Exclude<SkeletonProblem, 'body'>;

export interface DefSkeleton {
  /** The body root's skeleton (an instance root: its `instance` holds the def's exposed names). */
  readonly root: SkeletonNode;
  /** The deepest nesting of uses inside it, itself counted: 1 for a body with no use. */
  readonly depth: number;
  /** Its body root's exposed names it cannot read, or that reach off a nested use's surface: why, by name. */
  readonly exposeIssues: ReadonlyMap<string, string>;
}

/**
 * What a use's `def` names, read at its place: a def, or why not (`spelling`: no address, said by its type; `form`: a
 * subtree or a form, not a plain address of one node).
 */
export type DefLookup =
  | { readonly def: Node; readonly address: Address }
  | { readonly problem: 'outward' | 'relative' | 'spelling' | 'form' | 'unresolved' };

/** What an override's address names in an instance: an id path, nothing, or why it names no node it may. */
export type OverrideTarget =
  | { readonly path: Address }
  | { readonly missing: true }
  /** Malformed: the address names no node an override may (`repr.patch.op`); else well formed, off the surface. */
  | { readonly wrong: string; readonly malformed?: true };

/** What a use's `set` does wrong, by op: off the surface, or an inserted use with no instance. */
export type OverrideIssue = 'surface' | 'op' | InstanceProblem;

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
  /** How the placed values read a record-kind node at a key of definitions (none without a record kind). */
  private readonly reading: RecordReading | undefined;
  /** A skeleton's placed values, up to one past the bound (shared nodes counted once a place, never materialized). */
  private readonly sizes = new WeakMap<SkeletonNode, number>();
  /**
   * What a node, list or record in a value places (capped one past the bound) and the nesting it reaches, by object, in
   * a body or not.
   */
  private readonly valueSizes = [
    new WeakMap<object, { readonly size: number; readonly depth: number }>(),
    new WeakMap<object, { readonly size: number; readonly depth: number }>(),
  ];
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
    this.reading = recordReading(language);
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
    if (!p) return { problem: 'spelling' };
    if (p.subtree) return { problem: 'form' };
    let pattern: AddressPattern | undefined = p;
    if (p.up !== undefined) {
      if (inBody) return { problem: 'outward' };
      pattern = resolveRelative(p, holder).pattern;
      if (!pattern) return { problem: 'relative' };
    }
    if (pattern.segments.some((s) => typeof s !== 'string')) return { problem: 'form' };
    const def = findDef(this.d, this.root, pattern, this.lookup);
    if (!def) return { problem: 'unresolved' };
    const address = pattern.segments as Address;
    if (!this.defAt.has(def))
      this.defAt.set(def, { address, resolved: !this.root || def !== resolveAddress(this.root, address) });
    return { def, address };
  }

  /**
   * Where a skeleton's origin is written (_spec/patches.md "Patches", Link integrity): `T` and its address in the tree
   * for a node of a def the tree holds, `R` and the resolver's address and the path below it for a resolver's;
   * undefined for a node an override embeds (no address: it is named through its op). Each def found is read once, on
   * demand.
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
      // the body root's `exposes` is no value of the instance (expansion drops it)
      let root = this.build(body, depth, undefined, this.d.keys.exposes);
      // a default holding a use is placed where its hole is: its def reached as the body's are (a cycle through it)
      if (typeof root !== 'string')
        for (const p of parametersOf(this.language, def).values()) {
          if (p?.default === undefined || !usesSome(this.d, p.default)) continue;
          const k = this.slotSize(p.default, true, depth);
          if (typeof k === 'string') {
            root = k;
            break;
          }
        }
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
    const names = recordAt(this.language, body, this.d.keys.exposes);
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

  /**
   * A written node's skeleton, uses placed as instances; `token` marks it inserted by that override. A use whose def
   * has no body is unresolved where it sits, a leaf: the def holding it keeps its skeleton.
   */
  build(
    n: Node,
    depth: { value: number },
    token?: object,
    skip?: string,
    bodyRoot = false,
  ): SkeletonNode | InstanceProblem {
    // (a lean frame: a tower of uses nests this MaxDepth deep)
    if (n.kind === this.d.use) {
      const p = this.place(n, undefined, true, depth);
      if (p === 'body') return unresolvedLeaf(n, token);
      // an inserted use is on its instance's surface, its own instance's nodes on its own surface only
      return typeof p === 'string' || !token ? p : { ...p, insertedBy: token };
    }
    const slots = this.nodeSlots(n, depth, skip, bodyRoot);
    if (typeof slots === 'string') return slots;
    const children: SkeletonNode[] = [];
    // a def held here is placed as written: its body root's exposed names read by their role
    const body = this.reading && n.kind === this.d.def ? bodyOf(n) : undefined;
    if (n.children)
      for (const c of n.children) {
        const k = this.build(c, depth, token, undefined, c === body);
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
   * The values a node's params place (its uses as instances; a record-kind node at a key of definitions as the record
   * it is read as), and its custom data and args as written.
   */
  private nodeSlots(
    n: Node,
    depth: { value: number },
    skip: string | undefined,
    bodyRoot: boolean,
  ): number | InstanceProblem {
    const r = this.reading;
    const held = r ? (key: string) => heldNodes(r, n, key, bodyRoot) : undefined;
    const params = n.params ? this.slotSize(n.params, true, depth, true, skip, held) : 0;
    if (typeof params === 'string') return params;
    // custom data and args as written: expansion places no use in them
    let slots = params + (n.custom ? slotsNodes(n.custom, r) : 0);
    if (n.args) for (const x of n.args) slots += valueNodes(x, r);
    return Math.min(slots, this.maxNodes + 1);
  }

  /**
   * The values a value places (_spec/schema.md "Definitions", Placed values are bounded): a node in it as `placed`
   * counts it, a use as its instance, a list item or record field one and what it holds (`slots`: a record of slots,
   * its fields not counted); up to one past the bound, or the problem of a use in it with no instance.
   */
  private slotSize(
    v: Value,
    inBody: boolean,
    depth: { value: number },
    slots = false,
    skip?: string,
    held?: (key: string) => number | undefined,
  ): number | InstanceProblem {
    const cap = this.maxNodes + 1;
    // a list item or record field is one value, or a node's count, and what it holds
    const item = (x: Value): number | InstanceProblem => {
      if (isNode(x)) return size(x);
      const r = size(x);
      return typeof r === 'string' ? r : Math.min(1 + r, cap);
    };
    // a node, list or record sized once an object (an argument doubled is one object at two places): what it places
    // and the nesting it reaches are its own, read with no holder; a problem, or a build cut at a bound, is not kept
    const sized = this.valueSizes[inBody ? 1 : 0];
    const size = (x: Value): number | InstanceProblem => {
      if (x === null || typeof x !== 'object' || isAtomObject(x) || isColumn(x)) return 0;
      if (!isNode(x) && !Array.isArray(x) && !isRecord(x)) return 0;
      const known = sized.get(x);
      if (known) {
        depth.value = Math.max(depth.value, known.depth);
        return known.size;
      }
      const outer = depth.value;
      depth.value = 0;
      const r = sizeOnce(x);
      const reached = depth.value;
      depth.value = Math.max(outer, reached);
      if (typeof r !== 'string' && !this.cut) sized.set(x, { size: r, depth: reached });
      return r;
    };
    const sizeOnce = (x: Value): number | InstanceProblem => {
      if (isNode(x)) {
        if (x.kind !== this.d.use) {
          const k = this.build(x, depth);
          return typeof k === 'string' ? k : this.placed(k);
        }
        // a use whose def has no body is a leaf where it sits (`build`)
        const k = this.place(x, undefined, inBody, depth);
        return k === 'body' ? 1 : typeof k === 'string' ? k : this.placed(k);
      }
      let s = 0;
      for (const y of Array.isArray(x) ? x : Object.values(x as ValueRecord)) {
        if (y === undefined) continue;
        const r = item(y);
        if (typeof r === 'string') return r;
        s = Math.min(s + r, cap);
      }
      return s;
    };
    if (!slots || !isRecord(v)) return size(v);
    // a record of slots (a node's params, a use's arguments): its fields' values, not the fields
    let s = 0;
    for (const key of Object.keys(v)) {
      const y = (v as ValueRecord)[key];
      if (y === undefined || key === skip) continue;
      const r = held?.(key) ?? size(y);
      if (typeof r === 'string') return r;
      s = Math.min(s + r, cap);
    }
    return s;
  }

  /**
   * The values placed at a skeleton (_spec/schema.md "Definitions", Placed values are bounded): itself, its slots and
   * its children's, a shared instance once at every place; computed by sums over the distinct nodes, never by
   * materializing, and counting stops one past `maxNodes`.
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
   * inserted use with none, or an instance placing more values than `maxNodes` is the problem.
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
    if (isNode(set)) inst = runOverride(this, inst, set, depth, report, address);
    return typeof inst !== 'string' && this.placed(inst) > this.maxNodes ? 'nodes' : inst;
  }

  /**
   * A use's instance before its `set`: its def's skeleton under the use's id, its arguments' nodes and its own params
   * and custom data in its slots (`useSlots`), its origin the use; a leaf when its def is found nowhere, or the problem
   * of a def with no skeleton.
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
    // (few locals: a tower of uses nests this frame MaxDepth deep)
    const extra = this.useSlots(use, ds.root, inBody, depth);
    if (typeof extra === 'string') return extra;
    const slots = extra ? { slots: Math.min((ds.root.slots ?? 0) + extra, this.maxNodes + 1) } : {};
    const set = use.params ? own(use.params, this.d.keys.set) : undefined;
    return isNode(set)
      ? { ...ds.root, id: use.id, origin: use, instance: { ...ds.root.instance!, owner: {} }, ...slots }
      : { ...ds.root, id: use.id, origin: use, ...slots };
  }

  /**
   * What a use adds to its instance root's values, as expansion places them (_spec/definitions.md "Expansion", The
   * instance at its place): its arguments (once, at the use), and its own params (other than the definition keys) and
   * custom data as written, each less the root's value it overlays.
   */
  private useSlots(use: Node, root: SkeletonNode, inBody: boolean, depth: { value: number }): number | InstanceProblem {
    const k = this.d.keys;
    // read by the one reader: a node of the record kind as its params' record (_spec/schema.md "Definitions", Record
    // kinds); a malformed one is no record of slots, its value sized as written
    const read = keyRecord(this.language, use, k.with);
    const w = read === 'malformed' ? own(use.params!, k.with) : read?.record;
    const args = w === undefined ? 0 : this.slotSize(w, inBody, depth, true);
    if (typeof args === 'string') return args;
    let s = args;
    for (const field of ['params', 'custom'] as const) {
      const r = use[field];
      if (!r) continue;
      for (const key of Object.keys(r)) {
        const v = r[key];
        if (v === undefined || (field === 'params' && (key === k.def || key === k.with || key === k.set))) continue;
        s += valueNodes(v, this.reading) - this.rootValue(root.origin, field, key, depth);
      }
    }
    return s;
  }

  /**
   * The values an instance root's param or custom key holds, as its skeleton counted them: a body root's (its params
   * with their uses placed, `exposes` none), else, down a chain, the nearest use's own value as written.
   */
  private rootValue(origin: Node | undefined, field: 'params' | 'custom', key: string, depth: { value: number }) {
    const k = this.d.keys;
    let x = origin;
    for (let i = 0; x && i <= this.maxNesting; i++) {
      const v = x[field] ? own(x[field]!, key) : undefined;
      if (x.kind !== this.d.use) {
        if (v === undefined || (field === 'params' && key === k.exposes)) return 0;
        if (field === 'custom') return valueNodes(v, this.reading);
        const r = this.slotSize(v, true, depth);
        return typeof r === 'string' ? 0 : r;
      }
      if (v !== undefined && !(field === 'params' && (key === k.def || key === k.with || key === k.set)))
        return valueNodes(v, this.reading);
      const f = this.defOf(x, undefined, true);
      x = 'def' in f ? bodyOf(f.def) : undefined;
    }
    return 0;
  }

  /** An override's address read in an instance (override-run.ts). */
  target(inst: SkeletonNode, p: AddressPattern): OverrideTarget {
    return targetIn(this.d, inst, p);
  }

  /** One op of a use's `set` dry-run on the instance the earlier ops left (override-run.ts). */
  overrideOp(
    inst: SkeletonNode,
    o: IdOp,
    depth: { value: number },
    report?: OverrideReport,
    address?: OverrideAddress,
  ): SkeletonNode | InstanceProblem | undefined {
    return overrideOpIn(this, inst, o, depth, report, address);
  }
}

/**
 * A use built inside another (a body, a value, an inserted node) whose def has no body: unresolved where it sits, a
 * leaf, so the def holding it keeps its skeleton (only that use is unresolved).
 */
function unresolvedLeaf(use: Node, token: object | undefined): SkeletonNode {
  return {
    id: use.id,
    kind: use.kind,
    children: [],
    unresolved: true,
    origin: use,
    ...(token ? { insertedBy: token } : {}),
  };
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

/** The address segments of a selected node as ids, or undefined when a form names it. */
export const idsOf = (segments: readonly Segment[]): Address | undefined =>
  segments.every((s) => typeof s === 'string') ? (segments as Address) : undefined;

const HoldsUses = new WeakMap<DefinitionsSpec, WeakMap<object, boolean>>();

/** Whether a value holds a use (a def node's are its own), by object. */
function usesSome(d: DefinitionsSpec, v: Value): boolean {
  if (v === null || typeof v !== 'object' || isAtomObject(v) || isColumn(v)) return false;
  let memo = HoldsUses.get(d);
  if (!memo) HoldsUses.set(d, (memo = new WeakMap()));
  const known = memo.get(v);
  if (known !== undefined) return known;
  let r: boolean;
  if (Array.isArray(v)) r = v.some((x) => usesSome(d, x));
  else if (isNode(v))
    r =
      v.kind !== d.def &&
      (v.kind === d.use ||
        (!!v.params && usesSome(d, v.params)) ||
        (!!v.custom && usesSome(d, v.custom)) ||
        (v.children ?? []).some((c) => usesSome(d, c)));
  else r = Object.values(v as ValueRecord).some((x) => x !== undefined && usesSome(d, x));
  memo.set(v, r);
  return r;
}

/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

// Expansion (_spec/definitions.md "Expansion"): the derived tree, every use outside a def body replaced by its instance.
// Holes are filled top-down, instances built bottom-up and their uses' overrides applied inner to outer, so an outer
// override wins over an inner one and an override over its def. An instance is built once a key (its def's expanded
// hash, its arguments' and its overrides') and shared below its root by every use with that key; the instance skeleton
// (the one validation and the ref index read) finds cycles and nesting before an instance is built, and says where an
// override's address leads, op by op, as the patch work applies the op. Placed nodes are summed over distinct objects,
// so what a caller would walk is bounded without walking it.

import { OverrideWork } from '../patch/override.js';
import {
  bodyOf,
  type DefinitionsSpec,
  type DefResolver,
  maxNestingOf,
  maxNodesOf,
  nameOf,
  parametersOf,
  type ResolvedDef,
} from '../schema/definitions.js';
import { type Language, normalize } from '../schema/index.js';
import { readIdOps } from '../schema/ops.js';
import { type OverrideTarget, type SkeletonNode, type SkeletonProblem, Skeletons } from '../schema/skeleton.js';
import {
  type Address,
  hashNode,
  type Issue,
  type IssuePlace,
  isAddressAtom,
  isColumn,
  isNode,
  isRecord,
  issueOf,
  MaxDepth,
  type Node,
  own,
  printAddress,
  printPattern,
  resolveAddress,
  resolveRelative,
  revisionOf,
  type Value,
  type ValueRecord,
} from '../tree/index.js';
import { isAtomObject } from '../tree/values.js';
import { type Entry, type ExpandCache, Instances } from './cache.js';
import { type DefCode, DefIssues } from './issues.js';
import { absoluteArgs, type Filling, fillHoles, heightOf, placedNodes, usesIn } from './values.js';

export interface ExpandOptions {
  /** The bound on nested uses; default the language's (`DefinitionsSpec.maxNesting`), else 32. */
  readonly maxNesting?: number;
  /** The bound on placed nodes; default the language's (`DefinitionsSpec.maxNodes`), else 10^7. */
  readonly maxNodes?: number;
  /** Defs outside the tree (a library's); absent: the tree's only. */
  readonly resolve?: DefResolver;
  /** Instances kept across calls (`expandCache()`); absent: shared within the call. */
  readonly cache?: ExpandCache;
  /** The languages slots name, as normalization takes them. */
  readonly languages?: (id: string) => Language | undefined;
}

export interface Expansion {
  /** The derived tree; absent only past a bound (nesting, nodes, depth) or on a cycle. */
  readonly root?: Node;
  readonly issues: readonly Issue[];
  /** The placed nodes of the derived tree (past the node bound, the count that passed it). */
  readonly nodes: number;
  /** Each outside ref through an exposed step, by its resolved absolute text, to its id path in the derived tree. */
  readonly exposed: ReadonlyMap<string, Address>;
}

/** Past a bound or on a cycle: the error, and no derived tree. */
class Stop {
  constructor(
    readonly code: DefCode,
    readonly message: string,
    readonly where: Address | undefined,
    readonly nodes = 0,
  ) {}
}

type Said = Entry['said'][number];

/** What a build collects for its entry: what it says and the absolute refs inside it. */
interface Frame {
  readonly said: Said[];
  readonly refs: Map<string, Address>;
}

/**
 * The derived tree of a written one (_spec/definitions.md "Expansion"): every use outside a def body replaced by its
 * instance, def nodes kept as written. Past `maxNesting` or `maxNodes`, deeper than `MaxDepth` or on a cycle of
 * definitions: the issue and no tree, never a truncation.
 */
export function expand(language: Language, root: Node, options: ExpandOptions = {}): Expansion {
  if (!language.definitions) return { root, issues: [], nodes: placedNodes(root), exposed: new Map() };
  return new Expander(language, language.definitions, root, options).run();
}

/** The arguments' revisions, by record object. */
const ArgsRevisions = new WeakMap<ValueRecord, string>();

class Expander {
  private readonly maxNesting: number;
  private readonly maxNodes: number;
  private readonly sk: Skeletons;
  private readonly instances: Instances;
  private readonly lookup: ((a: Address) => ResolvedDef | undefined) | undefined;
  private readonly defHashes = new Map<Node, string>();
  private readonly hashing = new Set<Node>();
  private readonly issues = new Map<string, { issue: Issue; count: number; places: IssuePlace[] }>();
  /** The placed instance roots and the names they expose. */
  private readonly exposesAt = new WeakMap<Node, ReadonlyMap<string, Address | undefined>>();
  /** The absolute refs inside instances, by text, and a place one sits. */
  private readonly refs = new Map<string, { readonly address: Address; readonly where?: Address }>();
  /** Outside refs through an exposed step: their resolved text, the ids before the step and its name. */
  private readonly exposedRefs: { readonly text: string; readonly prefix: Address; readonly name: string }[] = [];
  private readonly frames: Frame[] = [];
  /** The nodes whose refs are judged: a shared instance's once. */
  private readonly judged = new WeakSet<Node>();
  /** The nesting of the use being placed (1: a use outside every body). */
  private level = 0;
  /** The deepest nesting reached under the instance being built. */
  private deep = 0;

  constructor(
    private readonly language: Language,
    private readonly d: DefinitionsSpec,
    private readonly root: Node,
    private readonly options: ExpandOptions,
  ) {
    this.maxNesting = options.maxNesting ?? maxNestingOf(d);
    this.maxNodes = options.maxNodes ?? maxNodesOf(d);
    if (options.resolve) {
      // call-stable: one answer an address
      const memo = new Map<string, ResolvedDef | undefined>();
      const resolve = options.resolve;
      this.lookup = (a) => {
        const k = a.join('/');
        if (!memo.has(k)) memo.set(k, resolve(a));
        return memo.get(k);
      };
    }
    // the skeleton's own node bound is lifted: expansion counts placed nodes over the derived tree (a hole's argument
    // at each place it lands), not validation's per def
    this.sk = new Skeletons(
      language,
      { ...d, maxNesting: this.maxNesting, maxNodes: Number.MAX_SAFE_INTEGER },
      root,
      this.lookup,
    );
    this.instances = new Instances(options.cache, language);
  }

  run(): Expansion {
    try {
      const derived = this.place(this.root, [], false, []);
      const nodes = placedNodes(derived);
      if (nodes > this.maxNodes)
        throw new Stop('repr.def.nodes', `The derived tree places ${nodes} nodes, past ${this.maxNodes}`, [], nodes);
      if (heightOf(derived) > MaxDepth)
        throw new Stop('repr.def.depth', `The derived tree is deeper than ${MaxDepth} levels`, []);
      for (const [, r] of this.refs)
        if (!resolveAddress(derived, r.address))
          this.say('repr.def.ref', 'A ref inside an instance names no node of the derived tree', r.where);
      return { root: derived, issues: this.said(), nodes, exposed: this.exposedTable(derived) };
    } catch (e) {
      if (!(e instanceof Stop)) throw e;
      const error = issueOf(DefIssues, e.code, e.message, e.where ? { address: printAddress(e.where) } : {});
      return { issues: [...this.said(), error], nodes: e.nodes, exposed: new Map() };
    } finally {
      this.instances.close();
    }
  }

  /** A warning, said once a code and cause with its count and first places. */
  private say(code: Said['code'], message: string, where: Address | undefined) {
    for (const f of this.frames) f.said.push({ code, message });
    const key = `${code}\u0000${message}`;
    const place: IssuePlace = where ? { address: printAddress(where) } : {};
    const known = this.issues.get(key);
    if (!known) {
      this.issues.set(key, { issue: issueOf(DefIssues, code, message, place), count: 1, places: [place] });
      return;
    }
    known.count++;
    if (known.places.length < 10) known.places.push(place);
  }

  private said(): Issue[] {
    return [...this.issues.values()].map((x) =>
      x.count === 1 ? x.issue : { ...x.issue, count: x.count, places: x.places },
    );
  }

  private ref(text: string, address: Address, where: Address | undefined) {
    for (const f of this.frames) f.refs.set(text, address);
    if (!this.refs.has(text)) this.refs.set(text, { address, ...(where ? { where } : {}) });
  }

  /**
   * A node with its uses placed (a use itself replaced by its instance): its children, and the nodes in its params'
   * slots. `at` is its address (none inside an instance, or under a node with no id), `where` the address its issues
   * are said at; def nodes are kept as written.
   */
  private place(n: Node, at: Address | undefined, inBody: boolean, where: Address | undefined): Node {
    if (n.kind === this.d.def) return n;
    if (!inBody && at) this.outsideRefs(n, at);
    if (n.kind === this.d.use) return this.instanceAt(n, at, inBody, at ?? where);
    const params = n.params && (this.slots(n.params, inBody, where) as ValueRecord);
    let children = n.children;
    if (children) {
      const out = children.map((c) =>
        this.place(c, at && c.id !== undefined ? [...at, c.id] : undefined, inBody, where),
      );
      if (out.some((c, i) => c !== children![i])) children = out;
    }
    if (params === n.params && children === n.children) return n;
    return { ...n, ...(params ? { params } : {}), ...(children ? { children } : {}) };
  }

  /** A value with the uses in it placed: a node in a slot has no address. */
  private slots(v: Value, inBody: boolean, where: Address | undefined): Value {
    if (v === null || typeof v !== 'object' || isAtomObject(v) || isColumn(v)) return v;
    if (isNode(v)) return this.place(v, undefined, inBody, where);
    if (Array.isArray(v)) {
      const out = v.map((x) => this.slots(x, inBody, where));
      return out.some((x, i) => x !== v[i]) ? out : v;
    }
    const r = v as ValueRecord;
    let out: Record<string, Value> | undefined;
    for (const k of Object.keys(r)) {
      if (r[k] === undefined) continue;
      const x = this.slots(r[k], inBody, where);
      if (x !== r[k]) (out ??= { ...r })[k] = x;
    }
    return out ?? r;
  }

  /** The outside refs through an exposed step in a written node's params (a use's arguments too, not its overrides). */
  private outsideRefs(n: Node, at: Address) {
    if (!n.params) return;
    const isUse = n.kind === this.d.use;
    const walk = (v: Value | undefined, holder: Address | undefined) => {
      if (v === null || v === undefined || typeof v !== 'object' || isColumn(v)) return;
      if (isAddressAtom(v)) {
        const ex = v.pattern.segments.findIndex((s) => typeof s !== 'string' && s.kind === this.d.exposed);
        if (ex < 0) return;
        const p = resolveRelative(v.pattern, holder).pattern;
        if (!p || p.subtree) return;
        const step = p.segments[p.segments.length - 1];
        const prefix = p.segments.slice(0, -1);
        if (typeof step === 'string' || step.kind !== this.d.exposed || prefix.some((s) => typeof s !== 'string'))
          return;
        const name = nameOf(step);
        if (name !== undefined) this.exposedRefs.push({ text: printPattern(p), prefix: prefix as Address, name });
        return;
      }
      if (isAtomObject(v)) return;
      if (Array.isArray(v)) for (const x of v) walk(x, holder);
      else if (isNode(v)) {
        if (v.kind === this.d.def) return;
        for (const x of Object.values(v.params ?? {})) walk(x, undefined);
        for (const c of v.children ?? []) walk(c, undefined);
      } else for (const x of Object.values(v as ValueRecord)) walk(x, holder);
    };
    for (const k of Object.keys(n.params)) {
      if (isUse && (k === this.d.keys.def || k === this.d.keys.set)) continue;
      walk(n.params[k], at);
    }
  }

  /** What an exposed step names in the derived tree: a placed instance at the ids before it, or one held in a slot. */
  private exposedTable(derived: Node): Map<string, Address> {
    const out = new Map<string, Address>();
    for (const r of this.exposedRefs) {
      const n = resolveAddress(derived, r.prefix);
      if (!n) continue;
      let ex = this.exposesAt.get(n);
      let slot = false;
      if (!ex) {
        const held: ReadonlyMap<string, Address | undefined>[] = [];
        for (const v of Object.values(n.params ?? {}))
          for (const x of Array.isArray(v) ? v : [v]) {
            const e = isNode(x) ? this.exposesAt.get(x) : undefined;
            if (e) held.push(e);
          }
        if (held.length !== 1) continue;
        ex = held[0];
        slot = true;
      }
      const path = ex.get(r.name);
      if (!path) continue;
      const full = [...r.prefix, ...path];
      if (slot || resolveAddress(derived, full)) out.set(r.text, full);
    }
    return out;
  }

  /** The error of a use with no instance (the skeleton's answer). */
  private problem(p: Exclude<SkeletonProblem, 'body'>, where: Address | undefined): never {
    switch (p) {
      case 'cycle':
      case 'reach':
        throw new Stop('repr.def.cycle', 'A definition reaches itself through its uses', where);
      case 'nesting':
        throw new Stop('repr.def.nesting', `Uses nest past ${this.maxNesting}`, where);
      case 'nodes':
        throw new Stop('repr.def.nodes', `An instance places more than ${this.maxNodes} nodes`, where);
    }
  }

  /** A use's instance at its place (a use whose def is found nowhere kept as written). */
  private instanceAt(use: Node, holder: Address | undefined, inBody: boolean, where: Address | undefined): Node {
    const found = this.sk.defOf(use, holder, inBody);
    if (!('def' in found)) {
      this.say('repr.def.unresolved', "The use's definition is found nowhere: kept as written", where);
      return use;
    }
    this.level++;
    try {
      if (this.level > this.maxNesting) throw new Stop('repr.def.nesting', `Uses nest past ${this.maxNesting}`, where);
      const w = use.params ? own(use.params, this.d.keys.with) : undefined;
      const args = isRecord(w) ? absoluteArgs(w, inBody ? undefined : holder) : {};
      const s = use.params ? own(use.params, this.d.keys.set) : undefined;
      const set = isNode(s) ? s : undefined;
      // a map key, never stored: the three parts side by side
      const key = `${this.defHash(found.def, found.address)} ${this.argsKey(args)} ${set ? this.valueKey(set) : ''}`;
      // a hit was built with no cycle and the same defs (its key holds their expanded hashes): only the call's bounds
      let e = this.instances.get(key);
      if (e) {
        if (this.level - 1 + e.nesting > this.maxNesting)
          throw new Stop('repr.def.nesting', `Uses nest past ${this.maxNesting}`, where);
        if (e.placed > this.maxNodes)
          throw new Stop('repr.def.nodes', `An instance places more than ${this.maxNodes} nodes`, where, e.placed);
        for (const x of e.said) this.say(x.code, x.message, where);
      } else {
        // the skeleton first: a cycle and the nesting found before anything is built
        const bare = this.sk.bare(use, holder, inBody);
        if (bare === 'body') {
          this.say('repr.def.unresolved', "The use's definition has no body root: kept as written", where);
          return use;
        }
        if (typeof bare === 'string') this.problem(bare, where);
        e = this.build(found.def, args, set, bare, where);
        this.instances.set(key, e);
      }
      for (const [t, a] of e.refs) this.ref(t, a, where);
      this.deep = Math.max(this.deep, this.level - 1 + e.nesting);
      return this.rootAt(e, use);
    } finally {
      this.level--;
    }
  }

  /** An instance built: holes filled, the uses inside placed, the use's overrides applied op by op. */
  private build(def: Node, args: ValueRecord, set: Node | undefined, bare: SkeletonNode, where: Address | undefined) {
    const level = this.level;
    const deep = this.deep;
    this.deep = level;
    const frame: Frame = { said: [], refs: new Map() };
    this.frames.push(frame);
    try {
      const params = parametersOf(this.d, def);
      const fill = (name: string): Filling => {
        const a = own(args, name);
        if (a !== undefined) return { value: a };
        if (!params.has(name)) return undefined;
        const p = params.get(name);
        return p?.default !== undefined ? { value: p.default } : 'drop';
      };
      const body = bodyOf(def)!;
      let filled = fillHoles(this.d, body, fill);
      if (filled !== body) filled = normalize(this.language, filled, { languages: this.options.languages });
      // a chain: the body root is a use, its instance placed here (an inner level)
      let inst = withoutKey(this.place(filled, undefined, true, where), this.d.keys.exposes);
      const pre = { params: inst.params, custom: inst.custom, remarks: inst.remarks };
      let exposes = bare.instance?.exposes ?? new Map<string, Address | undefined>();
      const rootOps: Node[] = [];
      if (set) ({ inst, exposes } = this.override(inst, set, bare, where, rootOps));
      const placed = placedNodes(inst);
      if (placed > this.maxNodes)
        throw new Stop('repr.def.nodes', `An instance places more than ${this.maxNodes} nodes`, where, placed);
      if (heightOf(inst) > MaxDepth)
        throw new Stop('repr.def.depth', `An instance is deeper than ${MaxDepth} levels`, where);
      this.judge(inst, where);
      return {
        node: inst,
        pre,
        rootOps,
        exposes,
        nesting: this.deep - level + 1,
        placed,
        refs: frame.refs,
        said: frame.said,
      } satisfies Entry;
    } finally {
      this.frames.pop();
      this.deep = Math.max(deep, this.deep);
    }
  }

  /**
   * A use's overrides applied to its instance, op by op (_spec/definitions.md "Expansion", A `set` applied): each
   * address read in the skeleton the earlier ops left (an exposed step to its ids), an op off the surface or whose node
   * is gone skipped (`repr.def.set`), the rest applied by the patch work in its skip mode; a node an op inserts with its
   * uses placed first. The ops at the root are kept, to replay over a use's own params.
   */
  private override(
    inst: Node,
    set: Node,
    bare: SkeletonNode,
    where: Address | undefined,
    rootOps: Node[],
  ): { inst: Node; exposes: ReadonlyMap<string, Address | undefined> } {
    const work = new OverrideWork(this.language, inst, this.options.languages, heightOf);
    const ops = readIdOps(set);
    const read = new Set(ops.map((o) => o.index));
    (set.children ?? []).forEach((_, i) => {
      if (!read.has(i)) this.say('repr.def.set', 'An override op that cannot be read is skipped', where);
    });
    let state = bare;
    const depth = { value: 0 };
    for (const o of ops) {
      let wrong: string | undefined;
      const cap: { at?: OverrideTarget; parent?: OverrideTarget } = {};
      const next = this.sk.overrideOp(
        state,
        o,
        depth,
        (_i, _k, _issue, message) => {
          wrong ??= message;
        },
        (op, key, st) => (cap[key] = this.sk.target(st, op[key]!)),
      );
      if (typeof next === 'string') this.problem(next === 'body' ? 'cycle' : next, where);
      if (wrong !== undefined) {
        this.say('repr.def.set', `An override op is skipped: ${wrong}`, where);
        continue;
      }
      const at = cap.at && 'path' in cap.at ? cap.at.path : undefined;
      const parent = cap.parent && 'path' in cap.parent ? cap.parent.path : undefined;
      const ids = o.op === 'insert' || o.op === 'remove' || o.op === 'move' || o.op === 'replace';
      if ((cap.at && !at) || (cap.parent && !parent) || (ids && !next)) {
        this.say('repr.def.set', 'An override op whose node is gone from the instance is skipped', where);
        continue;
      }
      let node = set.children![o.index];
      const embedded = node.params ? own(node.params, 'node') : undefined;
      if ((o.op === 'insert' || o.op === 'replace') && isNode(embedded))
        node = {
          ...node,
          params: {
            ...node.params,
            node: this.place(
              normalize(this.language, embedded, { languages: this.options.languages }),
              undefined,
              true,
              where,
            ),
          },
        };
      const r = work.apply(node, o.index, at, parent);
      if ('refused' in r) {
        this.say('repr.def.set', `An override op is skipped: ${r.refused}`, where);
        continue;
      }
      if (next) state = next;
      if (!ids && at && !at.length) rootOps.push(node);
    }
    return { inst: work.finalize(), exposes: state.instance?.exposes ?? new Map() };
  }

  /**
   * The refs inside an instance (_spec/definitions.md "Expansion", Severities): a relative one that leaves it, or names
   * no node of it, is `repr.def.ref`; an absolute one is judged in the derived tree at the end. Kept as written.
   */
  private judge(inst: Node, where: Address | undefined) {
    const value = (v: Value | undefined, holder: Address | undefined) => {
      if (v === null || v === undefined || typeof v !== 'object' || isColumn(v)) return;
      if (isAddressAtom(v)) {
        const p = v.pattern;
        if (p.up === undefined) {
          if (p.segments.some((s) => typeof s !== 'string' && s.kind === this.d.exposed))
            this.say('repr.def.ref', 'A ref inside an instance through an exposed step leaves it', where);
          else if (!p.subtree && p.segments.every((s) => typeof s === 'string'))
            this.ref(v.text, p.segments as Address, where);
          return;
        }
        if (!holder) return; // no base: validation's
        if (p.up > holder.length) {
          this.say('repr.def.ref', 'A relative ref inside an instance leaves it', where);
          return;
        }
        if (p.subtree || p.segments.some((s) => typeof s !== 'string')) return;
        const target = [...holder.slice(0, holder.length - p.up), ...(p.segments as Address)];
        if (!resolveAddress(inst, target)) this.say('repr.def.ref', 'A ref inside an instance names no node', where);
        return;
      }
      if (isAtomObject(v)) return;
      if (Array.isArray(v)) for (const x of v) value(x, holder);
      else if (isNode(v)) node(v, undefined);
      else for (const x of Object.values(v as ValueRecord)) value(x, holder);
    };
    const node = (n: Node, at: Address | undefined) => {
      // a nested instance's nodes were judged when it was built (its refs leave it, or stay in this one too)
      if (n.kind === this.d.def || this.judged.has(n)) return;
      this.judged.add(n);
      for (const r of [n.params, n.custom]) if (r) for (const x of Object.values(r)) value(x, at);
      for (const x of n.args ?? []) value(x, at);
      for (const c of n.children ?? []) node(c, at && c.id !== undefined ? [...at, c.id] : undefined);
    };
    node(inst, []);
  }

  /**
   * An instance at a use's place: its root carrying the use's id, its params the root's overlaid by the use's own (other
   * than the definition keys), its remarks the root's then the use's; the ops its overrides applied at the root are
   * replayed over them (the use's own params before its overrides). Below the root, shared.
   */
  private rootAt(e: Entry, use: Node): Node {
    const k = this.d.keys;
    let ownParams: Record<string, Value> | undefined;
    for (const key of Object.keys(use.params ?? {})) {
      if (key === k.def || key === k.with || key === k.set || use.params![key] === undefined) continue;
      (ownParams ??= {})[key] = use.params![key];
    }
    const remarks = use.remarks?.length ? use.remarks : undefined;
    let n = e.node;
    if (ownParams || remarks) {
      if (!e.rootOps.length) {
        const m: { -readonly [K in keyof Node]: Node[K] } = { ...n };
        if (ownParams) m.params = { ...(n.params ?? {}), ...ownParams };
        if (remarks) m.remarks = [...(n.remarks ?? []), ...remarks];
        n = m;
      } else {
        const start: { -readonly [K in keyof Node]: Node[K] } = { kind: n.kind };
        const params = ownParams ? { ...(e.pre.params ?? {}), ...ownParams } : e.pre.params;
        if (params) start.params = params;
        if (e.pre.custom) start.custom = e.pre.custom;
        const rs = [...(e.pre.remarks ?? []), ...(remarks ?? [])];
        if (rs.length) start.remarks = rs;
        const work = new OverrideWork(this.language, start, this.options.languages, heightOf);
        e.rootOps.forEach((op, i) => work.apply(op, i, [], undefined));
        const { children: _, ...replayed } = work.finalize();
        n = { ...replayed, ...(n.children ? { children: n.children } : {}) };
      }
    }
    if (n.id !== use.id) {
      const { id: _, ...rest } = n;
      n = use.id === undefined ? rest : { ...rest, id: use.id };
    }
    this.exposesAt.set(n, e.exposes);
    return n;
  }

  /**
   * A def's expanded hash (_spec/definitions.md "Expansion", The expanded hash): its revision as written (a resolver's
   * hash, namespaced apart), then the expanded hashes of the defs its uses name, in the order written.
   */
  private defHash(def: Node, address: Address): string {
    const known = this.defHashes.get(def);
    if (known !== undefined) return known;
    if (this.hashing.has(def)) return 'C';
    this.hashing.add(def);
    try {
      const inTree = resolveAddress(this.root, address) === def;
      const parts = [inTree ? `T${revisionOf(def)}` : `R${this.lookup?.(address)?.hash ?? ''}`];
      for (const u of usesIn(this.d, def.children ?? [])) parts.push(this.useHash(u));
      const h = this.combine(parts);
      this.defHashes.set(def, h);
      return h;
    } finally {
      this.hashing.delete(def);
    }
  }

  private useHash(u: Node): string {
    const f = this.sk.defOf(u, undefined, true);
    return 'def' in f ? this.defHash(f.def, f.address) : 'U';
  }

  /** A value's key: its revision, then the expanded hashes of the defs its uses name (an edit of one moves it). */
  private valueKey(v: Node, revision = revisionOf(v)): string {
    const parts = [revision];
    for (const u of usesIn(this.d, v)) parts.push(this.useHash(u));
    return parts.length === 1 ? parts[0] : this.combine(parts);
  }

  /** The arguments' key: their revision read once a record object (a relative ref made absolute is a new one). */
  private argsKey(args: ValueRecord): string {
    let r = ArgsRevisions.get(args);
    const wrapped: Node = { kind: 'with', params: args };
    if (r === undefined) ArgsRevisions.set(args, (r = revisionOf(wrapped)));
    return this.valueKey(wrapped, r);
  }

  private combine(parts: readonly string[]): string {
    return hashNode({ kind: 'key', params: { p: parts } });
  }
}

/** A node without one param (the instance drops a body root's `exposes`). */
function withoutKey(n: Node, key: string): Node {
  if (!n.params || own(n.params, key) === undefined) return n;
  const { [key]: _, ...params } = n.params;
  const { params: __, ...rest } = n;
  return Object.keys(params).length ? { ...rest, params } : rest;
}

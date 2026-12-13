/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

// Expansion (_spec/definitions.md "Expansion"): the derived tree, every use outside a def body replaced by its
// instance. Holes are filled top-down, instances built bottom-up and their uses' overrides applied inner to outer, so
// an outer override wins over an inner one and an override over its def. An instance is built once a key (its def's
// expanded hash, its arguments' and its overrides') and shared below its root by every use with that key; the instance
// skeleton (the one validation and the ref index read) finds cycles and nesting before an instance is built, and says
// where an override's address leads, op by op, as the patch work applies the op. Placed values are summed over distinct
// objects and values read once an object (a def's and a `set`'s written text aside: hashed by revision, each counted
// first, _spec/definitions.md "Expansion", Bounded), so what a caller would walk is bounded without walking it.

import { OverrideWork } from '../patch/override.js';
import {
  bodyOf,
  DefaultMaxNodes,
  type DefinitionsSpec,
  type DefResolver,
  maxNestingOf,
  maxNodesOf,
  nameOf,
  parametersOf,
  type RecordReading,
  recordAt,
  recordReading,
  type ResolvedDef,
} from '../schema/definitions.js';
import type { Language } from '../schema/index.js';
import { normalizeShared } from '../schema/normalize.js';
import { paramsNodes, placedNodes, slotsNodes, valueNodes } from '../schema/placed.js';
import { readIdOps } from '../schema/ops.js';
import {
  type DefLookup,
  type OverrideTarget,
  type SkeletonNode,
  type SkeletonProblem,
  Skeletons,
} from '../schema/skeleton.js';
import {
  type Address,
  hashNode,
  type Issue,
  type IssuePlace,
  isAddressAtom,
  isColumn,
  isNode,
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
import { absoluteArgs, type Filling, fillHoles, heightOf, usesIn, valueHash, withoutKey } from './values.js';

export interface ExpandOptions {
  /** The bound on nested uses; default the language's (`DefinitionsSpec.maxNesting`), else 32. */
  readonly maxNesting?: number;
  /**
   * The bound on placed values (each node, list item and record field, at every place); default the language's
   * (`DefinitionsSpec.maxNodes`), else 10^7.
   */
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
  /** The placed values of the derived tree (past the bound, the count that passed it). */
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
  /** The lists and records placed in it, by place kind and issue address. */
  slotted?: Map<string, WeakMap<object, Value>>;
}

/** What the refs inside a node say about it (`Expander.refVerdict`). */
interface RefVerdict {
  /** The relative refs leaving it, by levels above it and steps down (none: a pattern, only whether it leaves). */
  readonly escapes: Map<string, { readonly up: number; readonly steps: Address | undefined }>;
  noNode: boolean;
  exposed: boolean;
  readonly absolute: Map<string, Address>;
}

/** Why a use's def cannot be read (the skeleton's lookup), said as `repr.def.unresolved`. */
const Unread: Record<Exclude<DefLookup, { def: Node }>['problem'], string> = {
  unresolved: "The use's definition is found nowhere",
  outward: 'A use inside a body names its definition by a relative address',
  relative: "A use's relative definition address has no holder (the use has no address)",
  spelling: "The use's definition is not an address",
  form: "The use's definition is not a plain address of one node",
};

/** An address as a memo key (ids joined by a separator no id holds). */
const printAddressKey = (a: Address) => `/${a.join('\u0000')}`;

/**
 * The derived tree of a written one (_spec/definitions.md "Expansion"): every use outside a def body replaced by its
 * instance, def nodes kept as written. Past `maxNesting` or `maxNodes`, deeper than `MaxDepth` or on a cycle of
 * definitions: the issue and no tree, never a truncation.
 */
export function expand(language: Language, root: Node, options: ExpandOptions = {}): Expansion {
  if (!language.definitions) return asWritten(root, options.maxNodes ?? DefaultMaxNodes);
  return new Expander(language, language.definitions, root, options).run();
}

/**
 * A language with no definitions: its derived tree is the written one, its placed values bounded as any
 * (_spec/definitions.md "Expansion", Bounded); its depth is its reader's.
 */
function asWritten(root: Node, maxNodes: number): Expansion {
  const nodes = placedNodes(root);
  if (nodes <= maxNodes) return { root, issues: [], nodes, exposed: new Map() };
  const message = `The derived tree places ${nodes} values (nodes, list items, record fields), past ${maxNodes}`;
  return { issues: [issueOf(DefIssues, 'repr.def.nodes', message, { address: '/' })], nodes, exposed: new Map() };
}

class Expander {
  private readonly maxNesting: number;
  private readonly maxNodes: number;
  /** How the placed values read a record-kind node at a key of definitions (none without a record kind). */
  private readonly reading: RecordReading | undefined;
  private readonly sk: Skeletons;
  private readonly instances: Instances;
  private readonly lookup: ((a: Address) => ResolvedDef | undefined) | undefined;
  private readonly defHashes = new Map<Node, string>();
  private readonly hashing = new Set<Node>();
  private readonly issues = new Map<string, { issue: Issue; count: number; places: IssuePlace[] }>();
  /** The placed instance roots and their skeletons (the names they and their nested instances expose). */
  private readonly skeletonAt = new WeakMap<Node, SkeletonNode>();
  /** The absolute refs inside instances, by text, and a place one sits. */
  private readonly refs = new Map<string, { readonly address: Address; readonly where?: Address }>();
  /** Outside refs through an exposed step: their resolved text, the ids before the step and its name. */
  private readonly exposedRefs: { readonly text: string; readonly prefix: Address; readonly name: string }[] = [];
  private readonly frames: Frame[] = [];
  /** The values whose outside refs were read with no holder (a node in a value: its refs need none). */
  private readonly refsRead = new WeakSet<object>();
  /** The ref verdicts of node objects, with an address and without. */
  private readonly verdicts = new WeakMap<object, RefVerdict>();
  private readonly verdictsUnaddressed = new WeakMap<object, RefVerdict>();
  /** The lists and records whose uses are placed outside any instance, by object. */
  private readonly slotted = new Map<string, WeakMap<object, Value>>();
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
    this.reading = recordReading(language);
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
      const nodes = placedNodes(derived, this.reading);
      if (nodes > this.maxNodes)
        throw new Stop(
          'repr.def.nodes',
          `The derived tree places ${nodes} values (nodes, list items, record fields), past ${this.maxNodes}`,
          [],
          nodes,
        );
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
   * slots. `at` is its address (none inside an instance, in a value, or under a node with no id), `where` the address
   * its issues are said at (its nearest addressed ancestor's when it has none); def nodes are kept as written. `read`:
   * its outside refs are read here (a child of a node read so, not a node in a value: its holder's walk reads those).
   */
  private place(n: Node, at: Address | undefined, inBody: boolean, where: Address | undefined, read = false): Node {
    if (n.kind === this.d.def) return n;
    const reads = !inBody && (at !== undefined || read);
    if (reads) this.outsideRefs(n, at);
    const here = at ?? where;
    if (n.kind === this.d.use) return this.instanceAt(n, at, inBody, here);
    const params = n.params && (this.slots(n.params, inBody, here) as ValueRecord);
    let children = n.children;
    if (children) {
      // a child with no address is placed once an object, as a node in a value is; a loop, not a callback: a tower of
      // uses nests this frame MaxDepth deep
      let memo: WeakMap<object, Value> | undefined;
      let out: Node[] | undefined;
      for (let i = 0; i < children.length; i++) {
        const c = children[i];
        let p: Node;
        if (at && c.id !== undefined) p = this.place(c, [...at, c.id], inBody, here);
        else {
          memo ??= this.slotMemo(inBody, here, reads);
          p = (memo.get(c) as Node | undefined) ?? this.place(c, undefined, inBody, here, reads);
          memo.set(c, p);
        }
        if (p !== c) out ??= children.slice(0, i);
        out?.push(p);
      }
      if (out) children = out;
    }
    if (params === n.params && children === n.children) return n;
    return { ...n, ...(params ? { params } : {}), ...(children ? { children } : {}) };
  }

  /**
   * A value with the uses in it placed: a node in a slot has no address. A node, list or record is read once an object
   * in a call (an argument landing in a hole twice is one object at two places).
   */
  private slots(v: Value, inBody: boolean, where: Address | undefined): Value {
    if (v === null || typeof v !== 'object' || isAtomObject(v) || isColumn(v)) return v;
    const memo = this.slotMemo(inBody, where, false);
    const known = memo.get(v);
    if (known !== undefined) return known;
    let result: Value;
    if (isNode(v)) result = this.place(v, undefined, inBody, where);
    else if (Array.isArray(v)) {
      const out = v.map((x) => this.slots(x, inBody, where));
      result = out.some((x, i) => x !== v[i]) ? out : v;
    } else {
      const r = v as ValueRecord;
      let out: Record<string, Value> | undefined;
      for (const k of Object.keys(r)) {
        if (r[k] === undefined) continue;
        const x = this.slots(r[k], inBody, where);
        if (x !== r[k]) (out ??= { ...r })[k] = x;
      }
      result = out ?? r;
    }
    memo.set(v, result);
    return result;
  }

  /** The placed nodes, lists and records of a frame, a place kind, an issue address and a reading (what placing says). */
  private slotMemo(inBody: boolean, where: Address | undefined, read: boolean): WeakMap<object, Value> {
    const f = this.frames[this.frames.length - 1];
    const by = f ? (f.slotted ??= new Map()) : this.slotted;
    const k = `${inBody ? 1 : 0}${read ? 1 : 0}${where ? printAddressKey(where) : ''}`;
    let m = by.get(k);
    if (!m) by.set(k, (m = new WeakMap()));
    return m;
  }

  /**
   * The outside refs through an exposed step in a written node's params (a use's arguments too, not its overrides),
   * each value read once an object: a relative one resolved against `at`, none when the node has no address.
   */
  private outsideRefs(n: Node, at: Address | undefined) {
    if (!n.params) return;
    const isUse = n.kind === this.d.use;
    // by object: under a holder once a call; with none (a node in a value, or no address) once an expansion
    const seen = new Set<object>();
    const walk = (v: Value | undefined, holder: Address | undefined) => {
      if (v === null || v === undefined || typeof v !== 'object' || isColumn(v)) return;
      if (!isAtomObject(v)) {
        if (holder ? seen.has(v) : this.refsRead.has(v)) return;
        if (holder) seen.add(v);
        else this.refsRead.add(v);
      }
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
      walk(isUse && k === this.d.keys.with ? (recordAt(this.language, n, k) ?? n.params[k]) : n.params[k], at);
    }
  }

  /** What an exposed step names in the derived tree: a placed instance at the ids before it (none for a use in a slot). */
  private exposedTable(derived: Node): Map<string, Address> {
    const out = new Map<string, Address>();
    for (const r of this.exposedRefs) {
      // down the derived tree with the skeleton of the instance it is in: an override's clone of a nested instance's
      // root is no registered object, but its skeleton node carries the names (and follows the override's moves)
      let n: Node | undefined = derived;
      let sk: SkeletonNode | undefined = this.skeletonAt.get(derived);
      for (const id of r.prefix) {
        n = n.children?.find((c) => c.id === id);
        if (!n) break;
        sk = this.skeletonAt.get(n) ?? sk?.children.find((c) => c.id === id);
      }
      // a use held in a slot gets no entry: its instance has no address, and its names' paths read from its holder
      // could name the holder's own nodes
      const ex = n && sk?.instance?.exposes;
      if (!ex) continue;
      const path = ex.get(r.name);
      if (!path) continue;
      const full = [...r.prefix, ...path];
      if (resolveAddress(derived, full)) out.set(r.text, full);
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
        throw new Stop(
          'repr.def.nodes',
          `An instance places more than ${this.maxNodes} values (nodes, list items, record fields)`,
          where,
        );
    }
  }

  /** A use's instance at its place (a use whose def is found nowhere kept as written). */
  private instanceAt(use: Node, holder: Address | undefined, inBody: boolean, where: Address | undefined): Node {
    const found = this.sk.defOf(use, holder, inBody);
    if (!('def' in found)) {
      this.say('repr.def.unresolved', `${Unread[found.problem]}: kept as written`, where);
      return use;
    }
    this.level++;
    try {
      if (this.level > this.maxNesting) throw new Stop('repr.def.nesting', `Uses nest past ${this.maxNesting}`, where);
      // the arguments read by the one reader: a node of the record kind as its params' record, so uses writing either
      // spelling share a key (_spec/definitions.md "Expansion", Shared)
      const w = recordAt(this.language, use, this.d.keys.with);
      // the arguments' values counted before they are made absolute or keyed (absolute, they place the same values): a
      // refusal never hashes what it refuses
      const argNodes = w ? slotsNodes(w, this.reading) : 0;
      if (argNodes > this.maxNodes)
        throw new Stop(
          'repr.def.nodes',
          `A use's arguments place more than ${this.maxNodes} values (nodes, list items, record fields)`,
          where,
          argNodes,
        );
      const args = w ? absoluteArgs(w, inBody ? undefined : holder) : {};
      const s = use.params ? own(use.params, this.d.keys.set) : undefined;
      const set = isNode(s) ? s : undefined;
      // its overrides' values too: keyed by revision and read by the patch work at every place, so never past the cap
      const setNodes = set ? placedNodes(set, this.reading) : 0;
      if (setNodes > this.maxNodes)
        throw new Stop(
          'repr.def.nodes',
          `A use's overrides place more than ${this.maxNodes} values (nodes, list items, record fields)`,
          where,
          setNodes,
        );
      // a map key, never stored: the three parts side by side
      const key = `${this.defHash(found.def, found.address, where)} ${this.argsKey(args, where)} ${set ? this.valueKey(set, where) : ''}`;
      // a hit was built with no cycle and the same defs (its key holds their expanded hashes): only the call's bounds
      let e = this.instances.get(key);
      if (e) {
        if (this.level - 1 + e.nesting > this.maxNesting)
          throw new Stop('repr.def.nesting', `Uses nest past ${this.maxNesting}`, where);
        if (e.placed > this.maxNodes)
          throw new Stop(
            'repr.def.nodes',
            `An instance places more than ${this.maxNodes} values (nodes, list items, record fields)`,
            where,
            e.placed,
          );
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
      const params = parametersOf(this.language, def);
      // a name the def does not declare is kept as written, whatever the arguments hold
      const fill = (name: string): Filling => {
        if (!params.has(name)) return undefined;
        const a = own(args, name);
        if (a !== undefined) return { value: a };
        const p = params.get(name);
        return p?.default !== undefined ? { value: p.default } : 'drop';
      };
      const body = bodyOf(def)!;
      let filled = fillHoles(this.d, body, fill);
      if (filled !== body) filled = normalizeShared(this.language, filled, { languages: this.options.languages });
      // a chain: the body root is a use, its instance placed here (an inner level)
      let inst = withoutKey(this.place(filled, undefined, true, where), this.d.keys.exposes);
      const pre = { params: inst.params, custom: inst.custom, remarks: inst.remarks };
      let skeleton = bare;
      const rootOps: Node[] = [];
      if (set) ({ inst, skeleton } = this.override(inst, set, bare, where, rootOps));
      const placed = placedNodes(inst, this.reading);
      if (placed > this.maxNodes)
        throw new Stop(
          'repr.def.nodes',
          `An instance places more than ${this.maxNodes} values (nodes, list items, record fields)`,
          where,
          placed,
        );
      if (heightOf(inst) > MaxDepth)
        throw new Stop('repr.def.depth', `An instance is deeper than ${MaxDepth} levels`, where);
      this.judge(inst, where);
      return {
        node: inst,
        pre,
        rootOps,
        skeleton,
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
   * is gone skipped (`repr.def.set`), the rest applied by the patch work in its skip mode; a node an op inserts with
   * its uses placed first. The ops at the root are kept, to replay over a use's own params.
   */
  private override(
    inst: Node,
    set: Node,
    bare: SkeletonNode,
    where: Address | undefined,
    rootOps: Node[],
  ): { inst: Node; skeleton: SkeletonNode } {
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
      if (typeof next === 'string') this.problem(next, where);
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
              normalizeShared(this.language, embedded, { languages: this.options.languages }),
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
    return { inst: work.finalize(), skeleton: state };
  }

  /**
   * The refs inside an instance (_spec/definitions.md "Expansion", Severities): a relative one that leaves it, or names
   * no node of it, is `repr.def.ref`; an absolute one is judged in the derived tree at the end. Kept as written. Each
   * instance is judged whole, by the verdicts of its distinct node objects (`refVerdict`): a node shared with another
   * instance, or with the instance before its overrides, is read once, and its refs judged against this instance.
   */
  private judge(inst: Node, where: Address | undefined) {
    const v = this.refVerdict(inst, true);
    if (v.exposed) this.say('repr.def.ref', 'A ref inside an instance through an exposed step leaves it', where);
    if (v.escapes.size) this.say('repr.def.ref', 'A relative ref inside an instance leaves it', where);
    if (v.noNode) this.say('repr.def.ref', 'A ref inside an instance names no node', where);
    for (const [t, a] of v.absolute) this.ref(t, a, where);
  }

  /**
   * A node's ref verdict, by object and whether it has an address (a node in a slot, or under one with no id, has none:
   * its relative refs are validation's): the relative refs that leave it (levels above it, then the steps down),
   * whether one that stays in it names no node, whether one goes through an exposed step, and its absolute refs. A def
   * node's refs are its own. Context-free: what a ref inside a node names in it depends on that node object only.
   */
  private refVerdict(n: Node, addressed: boolean): RefVerdict {
    const memo = addressed ? this.verdicts : this.verdictsUnaddressed;
    const known = memo.get(n);
    if (known) return known;
    const out: RefVerdict = { escapes: new Map(), noNode: false, exposed: false, absolute: new Map() };
    if (n.kind === this.d.def) {
      memo.set(n, out);
      return out;
    }
    const merge = (c: RefVerdict, lift: boolean | 'here') => {
      out.noNode ||= c.noNode;
      out.exposed ||= c.exposed;
      for (const [t, a] of c.absolute) out.absolute.set(t, a);
      if (!lift) return;
      // a child's escapes are a level lower than this node's; a value's are this node's own
      const by = lift === 'here' ? 0 : 1;
      for (const [k, e] of c.escapes) {
        const up = e.up - by;
        if (up > 0) out.escapes.set(`${up}${k.slice(k.indexOf(' '))}`, { up, steps: e.steps });
        else if (e.steps && !resolveAddress(n, e.steps)) out.noNode = true;
      }
    };
    const value = (v: Value | undefined) => {
      if (v === null || v === undefined || typeof v !== 'object' || isColumn(v) || isAtomObject(v)) {
        if (isAddressAtom(v)) merge(this.valueVerdict(v, addressed), 'here');
        return;
      }
      merge(this.valueVerdict(v, addressed), isNode(v) ? false : 'here');
    };
    for (const r of [n.params, n.custom]) if (r) for (const x of Object.values(r)) value(x);
    for (const x of n.args ?? []) value(x);
    for (const c of n.children ?? []) {
      const a = addressed && c.id !== undefined;
      merge(this.refVerdict(c, a), a);
    }
    memo.set(n, out);
    return out;
  }

  /**
   * The verdict of a value a node holds, its relative refs' levels counted from that node (0: below it), by object and
   * whether the node has an address: a list or record held at many places is read once.
   */
  private valueVerdict(v: Value, addressed: boolean): RefVerdict {
    // a node in a value has no address: its own verdict, without its escapes (none, unaddressed)
    if (isNode(v)) return this.refVerdict(v, false);
    const obj = v as object;
    const memo = addressed ? this.verdicts : this.verdictsUnaddressed;
    const known = memo.get(obj);
    if (known) return known;
    const out: RefVerdict = { escapes: new Map(), noNode: false, exposed: false, absolute: new Map() };
    const add = (c: RefVerdict) => {
      out.noNode ||= c.noNode;
      out.exposed ||= c.exposed;
      for (const [t, a] of c.absolute) out.absolute.set(t, a);
      for (const [k, e] of c.escapes) out.escapes.set(k, e);
    };
    if (isAddressAtom(v)) {
      const p = v.pattern;
      if (p.up === undefined) {
        if (p.segments.some((s) => typeof s !== 'string' && s.kind === this.d.exposed)) out.exposed = true;
        else if (!p.subtree && p.segments.every((s) => typeof s === 'string'))
          out.absolute.set(v.text, p.segments as Address);
      } else if (addressed) {
        // a relative ref with no base is validation's
        const steps = p.subtree || p.segments.some((s) => typeof s !== 'string') ? undefined : (p.segments as Address);
        out.escapes.set(`${p.up} ${steps ? steps.join('\u0000') : '*'}`, { up: p.up, steps });
      }
    } else if (v !== null && typeof v === 'object' && !isAtomObject(v) && !isColumn(v))
      for (const x of Array.isArray(v) ? v : Object.values(v as ValueRecord))
        if (x !== undefined && x !== null && typeof x === 'object') add(this.valueVerdict(x, addressed));
    memo.set(obj, out);
    return out;
  }

  /**
   * An instance at a use's place: its root carrying the use's id, its params the root's overlaid by the use's own
   * (other than the definition keys), its custom data the root's overlaid by the use's (the use's winning on a key both
   * hold), its remarks the root's then the use's; the ops its overrides applied at the root are replayed over them (the
   * use's own params before its overrides). Below the root, shared.
   */
  private rootAt(e: Entry, use: Node): Node {
    const k = this.d.keys;
    let ownParams: Record<string, Value> | undefined;
    for (const key of Object.keys(use.params ?? {})) {
      if (key === k.def || key === k.with || key === k.set || use.params![key] === undefined) continue;
      (ownParams ??= {})[key] = use.params![key];
    }
    const remarks = use.remarks?.length ? use.remarks : undefined;
    const ownCustom = use.custom && Object.keys(use.custom).length ? use.custom : undefined;
    let n = e.node;
    if (ownParams || remarks || ownCustom) {
      if (!e.rootOps.length) {
        const m: { -readonly [K in keyof Node]: Node[K] } = { ...n };
        if (ownParams) m.params = { ...(n.params ?? {}), ...ownParams };
        if (ownCustom) m.custom = { ...(n.custom ?? {}), ...ownCustom };
        if (remarks) m.remarks = [...(n.remarks ?? []), ...remarks];
        n = m;
      } else {
        const start: { -readonly [K in keyof Node]: Node[K] } = { kind: n.kind };
        const params = ownParams ? { ...(e.pre.params ?? {}), ...ownParams } : e.pre.params;
        if (params) start.params = params;
        const custom = ownCustom ? { ...(e.pre.custom ?? {}), ...ownCustom } : e.pre.custom;
        if (custom) start.custom = custom;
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
    this.skeletonAt.set(n, e.skeleton);
    return n;
  }

  /**
   * A def's expanded hash (_spec/definitions.md "Expansion", The expanded hash): its revision as written (a resolver's
   * hash, namespaced apart), then the expanded hashes of the defs its uses name, in the order written. A def of the
   * tree is counted before its revision is read (_spec/definitions.md "Expansion", Bounded: Read once an object): its
   * revision reads it at every place, and the derived tree keeps it as written, so one past the bound is refused.
   */
  private defHash(def: Node, address: Address, where: Address | undefined): string {
    const known = this.defHashes.get(def);
    if (known !== undefined) return known;
    if (this.hashing.has(def)) return 'C';
    this.hashing.add(def);
    try {
      const inTree = resolveAddress(this.root, address) === def;
      if (inTree) this.countDef(def, where);
      const parts = [inTree ? `T${revisionOf(def)}` : `R${this.lookup?.(address)?.hash ?? ''}`];
      // the uses its body and its parameters' defaults name: a default is placed where its hole is
      for (const u of usesIn(this.d, def.children ?? [])) parts.push(this.useHash(u, where));
      for (const u of usesIn(this.d, def.params ?? {})) parts.push(this.useHash(u, where));
      const h = this.combine(parts);
      this.defHashes.set(def, h);
      return h;
    } finally {
      this.hashing.delete(def);
    }
  }

  /**
   * A def of the tree counted before its revision is read (_spec/definitions.md "Expansion", Bounded: Read once an
   * object): its body as its instance counts it (the body root's `exposes` not), and its own values (its parameters,
   * their defaults among them) apart, each against the bound.
   */
  private countDef(def: Node, where: Address | undefined) {
    const exposes = this.d.keys.exposes;
    let body = 0;
    for (const c of def.children ?? []) {
      const x = c.params ? own(c.params, exposes) : undefined;
      body += placedNodes(c, this.reading) - (x === undefined ? 0 : valueNodes(x, this.reading));
    }
    const values =
      (def.params ? paramsNodes(def, this.reading) : 0) + (def.custom ? slotsNodes(def.custom, this.reading) : 0);
    for (const [count, what] of [
      [body, "A definition's body places"],
      [values, "A definition's parameters place"],
    ] as const)
      if (count > this.maxNodes)
        throw new Stop(
          'repr.def.nodes',
          `${what} more than ${this.maxNodes} values (nodes, list items, record fields)`,
          where,
          count,
        );
  }

  private useHash(u: Node, where: Address | undefined): string {
    const f = this.sk.defOf(u, undefined, true);
    return 'def' in f ? this.defHash(f.def, f.address, where) : 'U';
  }

  /** A value's key: its revision, then the expanded hashes of the defs its uses name (an edit of one moves it). */
  private valueKey(v: Node, where: Address | undefined): string {
    const parts = [revisionOf(v)];
    for (const u of usesIn(this.d, v)) parts.push(this.useHash(u, where));
    return parts.length === 1 ? parts[0] : this.combine(parts);
  }

  /** The arguments' key: their hash by object (a list held at many places hashed once), then their uses' defs. */
  private argsKey(args: ValueRecord, where: Address | undefined): string {
    const parts = [valueHash(args)];
    for (const u of usesIn(this.d, args)) parts.push(this.useHash(u, where));
    return parts.length === 1 ? parts[0] : this.combine(parts);
  }

  private combine(parts: readonly string[]): string {
    return hashNode({ kind: 'key', params: { p: parts } });
  }
}

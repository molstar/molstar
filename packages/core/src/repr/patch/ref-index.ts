/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

// The ref index (_spec/README.md "Patches", Refs): it answers by address prefix behind `RefIndex`; this one is built
// on plain maps, kept in chunks by node, and `derive` walks only what changed. A revision's index is cached per root,
// language and options, or left pending; an apply's (`LiveRefs`) is derived across its ops.

import { type Language, type ValidateOptions } from '../schema/index.js';
import { type Address, type Node, own, type TreePath } from '../tree/index.js';
import { isUnder } from './paths.js';
import { type Emit, RefPass, type Step } from './ref-pass.js';
import { keyOfSite, parsedRuns, type RefValue, rewriteRef, siteKey } from './refs.js';
import { type Draft, Work, type WorkListener } from './work.js';

/** A ref in a tree: the address of the node that holds it, its step path from the root, and its value. */
export interface RefSite {
  readonly at?: Address;
  readonly path: readonly (string | number)[];
  readonly value: RefValue;
}

export interface RefIndex {
  /** Refs whose id run (or an address nested in their forms) names `prefix` or below. */
  under(prefix: Address): readonly RefSite[];
  /** Refs that name no node. */
  dangling(): readonly RefSite[];
  /** The next revision's index, by node identity and position: what `after` shares with this one is reused. */
  derive(after: Node): RefIndex;
}

/** A ref site with what the pass needs: its parsed runs and, in a stored patch, its step. */
export interface Site extends RefSite {
  /** The leading ids of its address. */
  readonly run: Address;
  /** Every id run in it: its own, then those of addresses nested in its forms. */
  readonly runs: readonly Address[];
  readonly step?: Step;
  /** The node that holds it. */
  readonly node: Node;
  /** The address of that node, or of its nearest ancestor with one. */
  readonly anchor: Address;
  /** The child positions from the anchor down to the node (empty when the node has an address). */
  readonly tail: readonly number[];
  /** Where in the node: `['params', key, ...]`. */
  readonly rel: TreePath;
}

/**
 * The sites of a subtree, kept by the node object that holds them: its own, then a chunk for each child that has any.
 * An unchanged node at an unchanged position is the same chunk in the next revision, so a derived index shares what
 * the ops left alone and builds the nodes on the paths they changed. A chunk is absent for a subtree without sites
 * (valid at any position).
 */
interface Chunk {
  readonly node: Node;
  readonly path: readonly (string | number)[];
  readonly at: Address | undefined;
  readonly anchor: Address;
  readonly tail: readonly number[];
  readonly own: readonly Site[];
  readonly kids: readonly (Chunk | undefined)[] | undefined;
}

/** The chunks a language and options have built, by node object, across revisions. */
interface Family {
  readonly chunks: WeakMap<Node, Chunk>;
  readonly empty: WeakSet<Node>;
}

const newFamily = (): Family => ({ chunks: new WeakMap(), empty: new WeakSet() });

const sameRun = (a: readonly (string | number)[] | undefined, b: readonly (string | number)[] | undefined) => {
  if (a === b) return true;
  if (!a || !b || a.length !== b.length) return false;
  for (let i = 0; i < a.length; i++) if (a[i] !== b[i]) return false;
  return true;
};
const samePos = (
  c: Chunk,
  path: readonly (string | number)[],
  at: Address | undefined,
  anchor: Address,
  tail: readonly number[],
) => sameRun(c.path, path) && sameRun(c.at, at) && sameRun(c.anchor, anchor) && sameRun(c.tail, tail);

/**
 * Builds the chunk tree of a root, reusing the family's chunks, and `prev` (the old root's) for the unchanged
 * children of a path copy.
 */
function buildChunks(pass: RefPass, family: Family, prev?: Chunk): Chunk | undefined {
  const go = (
    n: Node,
    path: readonly (string | number)[],
    at: Address | undefined,
    anchor: Address,
    tail: readonly number[],
    old: Chunk | undefined,
  ): Chunk | undefined => {
    const known = family.chunks.get(n);
    if (known && samePos(known, path, at, anchor, tail)) return known;
    if (family.empty.has(n)) return undefined;
    const own: Site[] = [];
    pass.walkNode(n, (rel, value, step) => {
      const runs = parsedRuns(value);
      if (!runs) return;
      const site: { -readonly [K in keyof Site]: Site[K] } = {
        path: [...path, ...rel],
        value,
        run: runs[0],
        runs,
        node: n,
        anchor,
        tail,
        rel,
      };
      if (at) site.at = at;
      if (step) site.step = step;
      own.push(site);
    });
    const children = n.children;
    let kids: (Chunk | undefined)[] | undefined;
    let any = false;
    if (children) {
      kids = new Array(children.length);
      // at the old node's position, its unchanged children are its old chunks, with no position to compare
      const samePlace = !!old && samePos(old, path, at, anchor, tail);
      const oldKids = old?.node.children;
      for (let i = 0; i < children.length; i++) {
        const c = children[i];
        let oc = old?.kids?.[i];
        if (samePlace && oldKids?.[i] === c) {
          kids[i] = oc;
        } else {
          const cAt = at && c.id !== undefined ? [...at, c.id] : undefined;
          if (oc && oc.node.id !== c.id) oc = undefined;
          kids[i] = go(c, [...path, 'children', i], cAt, cAt ?? anchor, cAt ? [] : [...tail, i], oc);
        }
        if (kids[i]) any = true;
      }
    }
    if (!own.length && !any) {
      family.empty.add(n);
      return undefined;
    }
    const chunk: Chunk = { node: n, path, at, anchor, tail, own, kids: any ? kids : undefined };
    family.chunks.set(n, chunk);
    return chunk;
  };
  return go(pass.root, [], [], [], [], prev);
}

function flatten(c: Chunk | undefined, out: Site[]) {
  if (!c) return;
  for (const s of c.own) out.push(s);
  if (c.kids) for (const k of c.kids) flatten(k, out);
}

class MapRefIndex implements RefIndex {
  private allSites?: Site[];
  private byFirst?: Map<string, Site[]>;
  private danglingSites?: Site[];

  constructor(
    readonly pass: RefPass,
    private readonly family: Family,
    private readonly chunk: Chunk | undefined,
    /** The options as the cache is keyed by them (the pass defaults them). */
    private readonly key: ValidateOptions | undefined,
  ) {}

  /** Every site, depth first. */
  get all(): readonly Site[] {
    if (!this.allSites) flatten(this.chunk, (this.allSites = []));
    return this.allSites;
  }

  /** The sites by the first id of each of their runs, built on the first query with a prefix. */
  private get first(): Map<string, Site[]> {
    if (!this.byFirst) {
      const by = (this.byFirst = new Map<string, Site[]>());
      for (const s of this.all) {
        for (const r of s.runs) {
          const f = r.length ? r[0] : '';
          let list = by.get(f);
          if (!list) by.set(f, (list = []));
          if (list[list.length - 1] !== s) list.push(s); // once a site, however many of its runs start so
        }
      }
    }
    return this.byFirst;
  }

  under(prefix: Address): readonly Site[] {
    if (!prefix.length) return this.all;
    return (this.first.get(prefix[0]) ?? []).filter((s) => s.runs.some((r) => isUnder(r, prefix)));
  }

  dangling(): readonly Site[] {
    return (this.danglingSites ??= this.all.filter((s) => !this.pass.names(s.run, s.step)));
  }

  /**
   * The next revision's index, from this one, by node identity and position: a node `after` shares with this index's
   * root, at the position it was, is this index's chunk, and the nodes on the paths that differ are walked again. It
   * may skip revisions. Cached on `after` like a built one.
   */
  derive(after: Node): RefIndex {
    const { language } = this.pass;
    const options = this.key;
    const had = entryOf(after, language, options);
    if (had instanceof MapRefIndex) return had;
    const pass = new RefPass(after, language, options);
    return store(
      after,
      language,
      options,
      new MapRefIndex(pass, this.family, buildChunks(pass, this.family, this.chunk), options),
    );
  }
}

/**
 * A derive not done yet, cached on the new root: the nearest index that exists (never another pending one, so a run of
 * applies leaves each pointing at the same one). It keeps that index alive: its root, its chunk tree and the caches it
 * made, one revision however long the run, until the next apply needs the new root's index and forces it.
 */
class Pending {
  constructor(readonly from: MapRefIndex) {}
}

type Entry = MapRefIndex | Pending;

/** The first ids of a ref's runs: what the overlay keys it by (`''` for a run naming the root). */
function firsts(runs: readonly Address[]): Set<string> {
  const out = new Set<string>();
  for (const r of runs) out.add(r.length ? r[0] : '');
  return out;
}

const Indices = new WeakMap<Node, WeakMap<object, Map<ValidateOptions | undefined, Entry>>>();

/** The caches' key for no language: an index of the address atoms alone. */
const NoLanguage = {};
const languageKey = (language: Language | undefined): object => language ?? NoLanguage;

/** The chunks of a language, by the options object callers pass (held weakly), and the ones for none. */
const Families = new WeakMap<object, { none?: Family; by: WeakMap<object, Family> }>();

function familyOf(language: Language | undefined, options: ValidateOptions | undefined): Family {
  let slot = Families.get(languageKey(language));
  if (!slot) Families.set(languageKey(language), (slot = { by: new WeakMap() }));
  if (!options) return (slot.none ??= newFamily());
  let family = slot.by.get(options);
  if (!family) slot.by.set(options, (family = newFamily()));
  return family;
}

function entryOf(root: Node, language: Language | undefined, options: ValidateOptions | undefined): Entry | undefined {
  return Indices.get(root)?.get(languageKey(language))?.get(options);
}

function put(root: Node, language: Language | undefined, options: ValidateOptions | undefined, entry: Entry) {
  let byLanguage = Indices.get(root);
  if (!byLanguage) Indices.set(root, (byLanguage = new WeakMap()));
  let byOptions = byLanguage.get(languageKey(language));
  if (!byOptions) byLanguage.set(languageKey(language), (byOptions = new Map()));
  byOptions.set(options, entry);
}

function store(root: Node, language: Language | undefined, options: ValidateOptions | undefined, index: MapRefIndex) {
  put(root, language, options, index);
  return index;
}

/**
 * Leaves the new root's index to be derived from the old root's when it is next read, if the old root has one (built,
 * derived or pending): nothing is walked now. The cache hits only for the same `options` object the caller passes.
 */
export function deferDerive(root: Node, after: Node, language: Language | undefined, options?: ValidateOptions) {
  const old = entryOf(root, language, options);
  if (!old || entryOf(after, language, options)) return;
  put(after, language, options, new Pending(old instanceof Pending ? old.from : old));
}

/** Whether the root has an index, derived later or not. */
export function hasIndex(root: Node, language: Language | undefined, options?: ValidateOptions): boolean {
  return !!entryOf(root, language, options);
}

/** The ref index of a root if it has one (a pending derive is done now). */
export function peekIndex(root: Node, language: Language | undefined, options?: ValidateOptions): RefIndex | undefined {
  return hasIndex(root, language, options) ? mapIndexOf(root, language, options) : undefined;
}

/** The ref index of a revision, cached per root, language and options. */
export function refIndexOf(root: Node, language: Language | undefined, options?: ValidateOptions): RefIndex {
  return mapIndexOf(root, language, options);
}

/** An index built from scratch, sharing nothing and cached nowhere: what a derived one must equal. */
export function freshRefIndex(root: Node, language: Language | undefined, options?: ValidateOptions): RefIndex {
  const pass = new RefPass(root, language, options);
  const family = newFamily();
  return new MapRefIndex(pass, family, buildChunks(pass, family), options);
}

function mapIndexOf(root: Node, language: Language | undefined, options?: ValidateOptions): MapRefIndex {
  const had = entryOf(root, language, options);
  if (had instanceof MapRefIndex) return had;
  if (had) return had.from.derive(root) as MapRefIndex;
  const family = familyOf(language, options);
  const pass = new RefPass(root, language, options);
  return store(root, language, options, new MapRefIndex(pass, family, buildChunks(pass, family), options));
}

/** A ref of the draft: the draft that holds it, where in it, and what it says now. */
export interface LiveSite {
  readonly holder: Draft;
  readonly rel: TreePath;
  readonly value: RefValue;
  readonly run: Address;
  readonly runs: readonly Address[];
  readonly step?: Step;
}

/**
 * The ref index of an apply, derived across its ops (_spec/README.md "Patches", Refs): the old root's index (built
 * once, cached per revision) for what the ops left alone, and an overlay for each key an op wrote or a rewrite changed
 * and each node an op made, kept by the draft that holds it. A base site counts while its node is where the moves so
 * far put it, still the old root's, and its key untouched.
 */
export class LiveRefs implements WorkListener {
  private baseIndex?: MapRefIndex;
  private readonly superseded = new WeakMap<Node, Set<string>>();
  private readonly overlay = new Map<Draft, Map<string, LiveSite[]>>();
  private readonly byFirst = new Map<string, Set<LiveSite>>();
  private overlayPass?: RefPass;
  /** How many refs the moves rewrote. */
  rewritten = 0;

  constructor(
    readonly work: Work,
    readonly language: Language | undefined,
    readonly options: ValidateOptions | undefined,
  ) {}

  /** The old root's pass: names in the old root. */
  get oldPass(): RefPass {
    // names alone need no index: an apply that changes no address builds none
    return this.baseIndex?.pass ?? (this.namesPass ??= new RefPass(this.work.old, this.language, this.options));
  }

  private namesPass?: RefPass;

  /** A ref's id run, or undefined when it is no address. */
  runOf(value: RefValue): Address | undefined {
    return parsedRuns(value)?.[0];
  }

  private get base(): MapRefIndex {
    return (this.baseIndex ??= mapIndexOf(this.work.old, this.language, this.options));
  }

  /** A pass for walking new values: typing reads the language alone, never the spec. */
  private get pass(): RefPass {
    return (this.overlayPass ??= new RefPass(() => this.work.finalize(), this.language, this.options));
  }

  /** A key of a draft changed (a site key): its sites derived again. */
  key(d: Draft, key: string) {
    if (d.origin && !d.made)
      (this.superseded.get(d.origin) ?? this.superseded.set(d.origin, new Set()).get(d.origin)!).add(key);
    this.drop(d, key);
    const k = keyOfSite(key);
    const emit: Emit = (rel, value, step) => this.add(d, rel, value, step);
    if (k.where === 'args') {
      const v = d.args?.[Number(k.key)];
      if (v !== undefined) this.pass.walkArg(d.kind, Number(k.key), v, emit);
      return;
    }
    const record = d[k.where];
    const v = record ? own(record, k.key) : undefined;
    if (v !== undefined) this.pass.walkKey(d.kind, k.key, v, emit, k.where);
  }

  made(d: Draft) {
    this.pass.walkSubtree(d.base, (tail, rel, value, step) => {
      const holder = this.work.below(d, tail);
      if (holder) this.add(holder, rel, value, step);
    });
  }

  private add(holder: Draft, rel: TreePath, value: RefValue, step?: Step) {
    const runs = parsedRuns(value);
    if (!runs) return;
    const site: LiveSite = { holder, rel, value, run: runs[0], runs, ...(step ? { step } : {}) };
    const key = siteKey(rel);
    let byKey = this.overlay.get(holder);
    if (!byKey) this.overlay.set(holder, (byKey = new Map()));
    let list = byKey.get(key);
    if (!list) byKey.set(key, (list = []));
    list.push(site);
    for (const f of firsts(runs)) {
      let set = this.byFirst.get(f);
      if (!set) this.byFirst.set(f, (set = new Set()));
      set.add(site);
    }
  }

  private drop(holder: Draft, key: string) {
    const list = this.overlay.get(holder)?.get(key);
    if (!list) return;
    for (const s of list) for (const f of firsts(s.runs)) this.byFirst.get(f)?.delete(s);
    this.overlay.get(holder)!.delete(key);
  }

  /** The draft a base site's node is now, or undefined (removed, made over, or its key changed). */
  private locate(s: Site): Draft | undefined {
    if (this.superseded.get(s.node)?.has(siteKey(s.rel))) return undefined;
    let anchor = s.anchor;
    for (const m of this.work.moves) if (isUnder(anchor, m.from)) anchor = [...m.to, ...anchor.slice(m.from.length)];
    const at = this.work.find(anchor);
    const d = at && this.work.below(at, s.tail);
    return d && !d.made && d.origin === s.node && this.work.attached(d) ? d : undefined;
  }

  /** The live sites whose id run (or an address nested in their forms) names `prefix` or below. */
  under(prefix: Address, withBase = true, withOverlay = true): LiveSite[] {
    const out: LiveSite[] = [];
    if (withBase) {
      for (const s of this.base.under(prefix)) {
        const holder = this.locate(s);
        if (holder)
          out.push({
            holder,
            rel: s.rel,
            value: s.value,
            run: s.run,
            runs: s.runs,
            ...(s.step ? { step: s.step } : {}),
          });
      }
    }
    if (!withOverlay) return out;
    const candidates = prefix.length
      ? this.byFirst.get(prefix[0])
      : new Set([...this.byFirst.values()].flatMap((x) => [...x]));
    for (const s of candidates ?? []) {
      if (s.runs.some((r) => isUnder(r, prefix)) && this.work.attached(s.holder)) out.push(s);
    }
    return out;
  }

  /** Whether a ref of the old root names `prefix` or below (by its id run). */
  namedInOld(prefix: Address): boolean {
    return this.base.under(prefix).some((s) => isUnder(s.run, prefix));
  }

  /** Every live site of the overlay: what the ops wrote, made or rewrote. */
  written(): LiveSite[] {
    const out: LiveSite[] = [];
    for (const [holder, byKey] of this.overlay)
      if (this.work.attached(holder)) for (const list of byKey.values()) out.push(...list);
    return out;
  }

  /** `from` moved to `to`: every live ref under it rewritten (a string as a string, an atom as an atom), its key's sites derived again. */
  move(from: Address, to: Address) {
    const keys = new Map<Draft, Set<string>>();
    for (const s of this.under(from)) {
      const next = rewriteRef(s.value, from, to);
      if (next === s.value || !this.work.rewrite(s.holder, s.rel, next)) continue;
      this.rewritten++;
      let set = keys.get(s.holder);
      if (!set) keys.set(s.holder, (set = new Set()));
      set.add(siteKey(s.rel));
    }
    for (const [d, set] of keys) for (const k of set) this.key(d, k);
  }
}

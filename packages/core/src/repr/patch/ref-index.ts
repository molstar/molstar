/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

// The ref index (_spec/patches.md "Patches", Refs are indexed): it answers by address prefix behind `RefIndex`; this
// one is built on plain maps, kept in chunks by node, and `derive` walks only what changed. A revision's index is
// cached per root, language and options, or left pending; an apply's (`LiveRefs`) is derived across its ops. A relative
// ref's runs are resolved against its holder (_spec/patches.md "Patches", Refs follow a move or a rename): in a
// revision's index at the holder's address there; in an apply's, at the holder's address now, so they are kept apart,
// by the first ids of their runs now: the revision's index's own until a move, then indexed again after each move (one
// walk of them, as a move's rewrite is), so a query by prefix reads the refs under it, never all of them.

import { type Language, type ValidateOptions } from '../schema/index.js';
import { type Address, type AddressPattern, type Node, own, type TreePath } from '../tree/index.js';
import { isUnder } from './paths.js';
import { type Emit, RefPass, type Step } from './ref-pass.js';
import {
  heldRecords,
  type RecordPlace,
  holderOf,
  keyOfSite,
  moved,
  movedBack,
  parsedRuns,
  type RefValue,
  relativeOf,
  relativeRuns,
  rewriteRef,
  runsOrPattern,
  rewriteRefAt,
  runsAt,
  siteKey,
} from './refs.js';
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
  /** A relative ref: its runs are its holder's address there, resolved. */
  readonly relative?: true;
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
  /** How many relative refs the subtree holds: a walk for them skips the chunks with none. */
  readonly relatives: number;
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
  const records = heldRecords(pass.language);
  const place = records && { records, root: pass.root };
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
    let relatives = 0;
    pass.walkNode(
      n,
      (rel, value, step) => {
        const r = runsOrPattern(value);
        if (!r) return;
        const relative = !Array.isArray(r);
        const runs = relative
          ? relativeRuns(value, r as AddressPattern, step ? step.holder : holderOf(n, at, rel, place))
          : (r as readonly Address[]);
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
        if (relative) {
          site.relative = true;
          relatives++;
        }
        own.push(site);
      },
      at,
    );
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
    if (kids) for (const k of kids) if (k) relatives += k.relatives;
    const chunk: Chunk = { node: n, path, at, anchor, tail, own, kids: any ? kids : undefined, relatives };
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

  private relativeSites?: Site[];
  /** The relative refs: an apply reads them from where their holders are now. */
  get relatives(): readonly Site[] {
    if (!this.relativeSites) {
      const out: Site[] = (this.relativeSites = []);
      const go = (c: Chunk | undefined) => {
        if (!c?.relatives) return;
        for (const s of c.own) if (s.relative) out.push(s);
        if (c.kids) for (const k of c.kids) go(k);
      };
      go(this.chunk);
    }
    return this.relativeSites;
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

function addTo<T>(by: Map<string, Set<T>>, key: string, value: T) {
  let set = by.get(key);
  if (!set) by.set(key, (set = new Set()));
  set.add(value);
}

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
  /** A relative ref: `run` and `runs` resolved from where its holder is now. */
  readonly relative?: true;
  /** A relative ref of the old root: its run there. */
  readonly was?: Address;
}

/**
 * The ref index of an apply, derived across its ops (_spec/patches.md "Patches", Refs are indexed): the old root's
 * index (built once, cached per revision) for what the ops left alone, and an overlay for each key an op wrote or a
 * rewrite changed and each node an op made, kept by the draft that holds it. A base site counts while its node is where
 * the moves so far put it, still the old root's, and its key untouched.
 */
export class LiveRefs implements WorkListener {
  private baseIndex?: MapRefIndex;
  /** The keys of the old root's drafts an op or a rewrite changed: their base sites no longer count. */
  private readonly superseded = new WeakMap<Draft, Set<string>>();
  private readonly overlay = new Map<Draft, Map<string, LiveSite[]>>();
  private readonly byFirst = new Map<string, Set<LiveSite>>();
  /** The overlay's relative refs, apart: their runs move with their holders. */
  private readonly relatives = new Set<LiveSite>();
  /**
   * The relative refs by the first ids of their runs now, the old root's and the overlay's: built on the first query
   * after a move (a move puts their holders elsewhere, and so their runs), kept by the overlay's changes until the
   * next. Before any move the old root's are its index's own (their runs there are their runs now).
   */
  private relativesNow?: {
    readonly moves: number;
    readonly base?: Map<string, { readonly site: Site; readonly live: LiveSite }[]>;
    readonly overlay: Map<string, Set<LiveSite>>;
  };
  private overlayPass?: RefPass;
  /** How many refs the moves rewrote. */
  rewritten = 0;
  /**
   * The language's record kind, where its nodes are read as records (their refs their holder's): a node's holder read
   * in the old root, a draft by its own kind and parent.
   */
  private readonly records: RecordPlace | undefined;

  constructor(
    readonly work: Work,
    readonly language: Language | undefined,
    readonly options: ValidateOptions | undefined,
  ) {
    const records = heldRecords(language);
    this.records = records && { records, root: work.old };
  }

  /** The old root's pass: names in the old root. */
  get oldPass(): RefPass {
    // names alone need no index: an apply that changes no address builds none
    return this.baseIndex?.pass ?? (this.namesPass ??= new RefPass(this.work.old, this.language, this.options));
  }

  private namesPass?: RefPass;

  /**
   * A ref's id run where `node` at `at` holds it at `rel` (a relative one from its holder: a stored patch's from the
   * node its op writes), or undefined when it is no address.
   */
  runOf(
    value: RefValue,
    node?: Parameters<typeof holderOf>[0],
    at?: Address,
    rel: TreePath = [],
    step?: Step,
  ): Address | undefined {
    if (!relativeOf(value)) return parsedRuns(value)?.[0];
    return runsAt(value, step ? step.holder : holderOf(node, at, rel, this.records))?.[0];
  }

  /** A live site's run in the old root: a relative ref's from its holder's old address. */
  runBefore(s: LiveSite): Address {
    if (!s.relative) return s.run;
    if (s.was) return s.was;
    if (s.step) {
      // the op's holder in a stored patch follows the moves as its `at` does: back through them, the old one
      const h = s.step.holder;
      return runsAt(s.value, h && movedBack(h, this.work.moves))![0];
    }
    return this.runOf(s.value, s.holder.origin, s.holder.made ? undefined : s.holder.oldAddress, s.rel)!;
  }

  /** A live site: a relative one's runs read from where its holder is now. */
  private site(holder: Draft, rel: TreePath, value: RefValue, step?: Step, was?: Address): LiveSite | undefined {
    if (!relativeOf(value)) {
      const runs = parsedRuns(value);
      return runs && { holder, rel, value, run: runs[0], runs, ...(step ? { step } : {}) };
    }
    const work = this.work;
    const runs = () => runsAt(value, step ? step.holder : holderOf(holder, work.addressOf(holder), rel, this.records))!;
    return {
      holder,
      rel,
      value,
      relative: true,
      ...(step ? { step } : {}),
      ...(was ? { was } : {}),
      get runs() {
        return runs();
      },
      get run() {
        return runs()[0];
      },
    };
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
    if (d.origin && !d.made) (this.superseded.get(d) ?? this.superseded.set(d, new Set()).get(d)!).add(key);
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
    if (v !== undefined) this.pass.walkKey(d.kind, k.key, v, emit, k.where, this.work.addressOf(d));
  }

  made(d: Draft) {
    this.pass.walkSubtree(
      d.base,
      (tail, rel, value, step) => {
        const holder = this.work.below(d, tail);
        if (holder) this.add(holder, rel, value, step);
      },
      this.work.addressOf(d),
    );
  }

  private add(holder: Draft, rel: TreePath, value: RefValue, step?: Step) {
    const site = this.site(holder, rel, value, step);
    if (!site) return;
    const key = siteKey(rel);
    let byKey = this.overlay.get(holder);
    if (!byKey) this.overlay.set(holder, (byKey = new Map()));
    let list = byKey.get(key);
    if (!list) byKey.set(key, (list = []));
    list.push(site);
    if (site.relative) {
      this.relatives.add(site);
      const now = this.current();
      if (now) for (const f of firsts(site.runs)) addTo(now.overlay, f, site);
      return;
    }
    for (const f of firsts(site.runs)) {
      let set = this.byFirst.get(f);
      if (!set) this.byFirst.set(f, (set = new Set()));
      set.add(site);
    }
  }

  private drop(holder: Draft, key: string) {
    const list = this.overlay.get(holder)?.get(key);
    if (!list) return;
    const now = this.current();
    for (const s of list) {
      if (s.relative) {
        this.relatives.delete(s);
        if (now) for (const f of firsts(s.runs)) now.overlay.get(f)?.delete(s);
      } else for (const f of firsts(s.runs)) this.byFirst.get(f)?.delete(s);
    }
    this.overlay.get(holder)!.delete(key);
  }

  /**
   * The draft a base site's node is now, or undefined (removed, made over, or its key changed): its anchor followed
   * through the moves, then the child indices below it by lineage (an index op may have moved a child with no id).
   */
  private locate(s: Site): Draft | undefined {
    let anchor = s.anchor;
    for (const m of this.work.moves) if (isUnder(anchor, m.from)) anchor = [...m.to, ...anchor.slice(m.from.length)];
    const at = this.work.find(anchor);
    const d = at && (s.tail.length ? this.work.belowFirst(at, s.tail) : at);
    if (!d || d.made || d.origin !== s.node || !this.work.attached(d)) return undefined;
    return this.superseded.get(d)?.has(siteKey(s.rel)) ? undefined : d;
  }

  /** The live sites whose id run (or an address nested in their forms) names `prefix` or below. */
  under(prefix: Address, withBase = true, withOverlay = true): LiveSite[] {
    const out: LiveSite[] = [];
    const named = (s: LiveSite) => s.runs.some((r) => isUnder(r, prefix));
    if (withBase) {
      for (const s of this.base.under(prefix)) {
        if (s.relative) continue;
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
      if (!prefix.length) for (const s of this.baseRelatives()) out.push(s);
      else this.baseRelativesUnder(prefix, named, out);
    }
    if (!withOverlay) return out;
    const candidates = prefix.length
      ? this.byFirst.get(prefix[0])
      : new Set([...this.byFirst.values()].flatMap((x) => [...x]));
    for (const s of candidates ?? []) {
      if (named(s) && this.work.attached(s.holder)) out.push(s);
    }
    const relatives = prefix.length ? this.relativesByFirst().overlay.get(prefix[0]) : this.relatives;
    for (const s of relatives ?? []) if (this.work.attached(s.holder) && named(s)) out.push(s);
    return out;
  }

  /** The relative refs' index now, if built since the last move. */
  private current() {
    const now = this.relativesNow;
    return now && now.moves === this.work.moves.length ? now : undefined;
  }

  /** The relative refs' index now: built again after a move, one walk of them. */
  private relativesByFirst() {
    const had = this.current();
    if (had) return had;
    const overlay = new Map<string, Set<LiveSite>>();
    for (const s of this.relatives) for (const f of firsts(s.runs)) addTo(overlay, f, s);
    let base: Map<string, { site: Site; live: LiveSite }[]> | undefined;
    if (this.work.moves.length) {
      base = new Map();
      for (const site of this.base.relatives) {
        const holder = this.locate(site);
        const live = holder && this.site(holder, site.rel, site.value, site.step, site.run);
        if (!live) continue;
        for (const f of firsts(live.runs)) {
          let list = base.get(f);
          if (!list) base.set(f, (list = []));
          list.push({ site, live });
        }
      }
    }
    return (this.relativesNow = { moves: this.work.moves.length, ...(base ? { base } : {}), overlay });
  }

  /** The old root's relative refs that name `prefix` or below now: by the first id of their runs. */
  private baseRelativesUnder(prefix: Address, named: (s: LiveSite) => boolean, out: LiveSite[]) {
    const { base } = this.relativesByFirst();
    if (!base) {
      // no move yet: their runs are the old root's, in its index
      for (const s of this.base.under(prefix)) {
        if (!s.relative) continue;
        const holder = this.locate(s);
        const live = holder && this.site(holder, s.rel, s.value, s.step, s.run);
        if (live) out.push(live);
      }
      return;
    }
    for (const { site, live } of base.get(prefix[0]) ?? [])
      if (this.locate(site) === live.holder && named(live)) out.push(live);
  }

  /** The old root's relative refs that stand where the moves put their holders, read from there. */
  private baseRelatives(): LiveSite[] {
    const out: LiveSite[] = [];
    for (const s of this.base.relatives) {
      const holder = this.locate(s);
      const live = holder && this.site(holder, s.rel, s.value, s.step, s.run);
      if (live) out.push(live);
    }
    return out;
  }

  /** Every relative ref in the draft now: the old root's where they stand, and the overlay's. */
  allRelatives(): LiveSite[] {
    const out = this.baseRelatives();
    for (const s of this.relatives) if (this.work.attached(s.holder)) out.push(s);
    return out;
  }

  /** Whether a ref of the old root names `prefix` or below (by its id run). */
  namedInOld(prefix: Address): boolean {
    return this.base.under(prefix).some((s) => isUnder(s.run, prefix));
  }

  /** The overlay's sites of one key of a draft (a site key, refs.ts `siteKey`): what an op wrote or a rewrite changed. */
  overlayOf(holder: Draft, key: string): readonly LiveSite[] {
    return this.overlay.get(holder)?.get(key) ?? [];
  }

  /** Every live site of the overlay: what the ops wrote, made or rewrote. */
  written(): LiveSite[] {
    const out: LiveSite[] = [];
    for (const [holder, byKey] of this.overlay)
      if (this.work.attached(holder)) for (const list of byKey.values()) out.push(...list);
    return out;
  }

  /**
   * A ref rewritten where no move's prefix reaches it (def-refs.ts: a ref through a use, an override's address, after a
   * rename inside a body): written into its draft, counted, and its key's sites derived again.
   */
  rewriteSite(holder: Draft, rel: TreePath, value: RefValue | string) {
    if (!this.work.rewrite(holder, rel, value)) return;
    this.rewritten++;
    this.key(holder, siteKey(rel));
  }

  /**
   * `from` moved to `to`: every live ref under it rewritten (a string as a string, an atom as an atom), and every
   * relative ref whose holder or target moved apart (from its holder's address before the move to after it), its key's
   * sites derived again.
   */
  move(from: Address, to: Address) {
    const keys = new Map<Draft, Set<string>>();
    const rewrite = (s: LiveSite, next: RefValue) => {
      if (next === s.value || !this.work.rewrite(s.holder, s.rel, next)) return;
      this.rewritten++;
      let set = keys.get(s.holder);
      if (!set) keys.set(s.holder, (set = new Set()));
      set.add(siteKey(s.rel));
    };
    const relatives = this.allRelatives();
    for (const s of this.under(from)) if (!s.relative) rewrite(s, rewriteRef(s.value, from, to));
    for (const s of relatives) {
      // the work has moved: a holder under `to` was under `from`; a stored patch's op holder moves as its `at` does
      const after = s.step
        ? s.step.holder && moved(s.step.holder, from, to)
        : holderOf(s.holder, this.work.addressOf(s.holder), s.rel, this.records);
      const before = s.step ? s.step.holder : after && moved(after, to, from);
      rewrite(s, rewriteRefAt(s.value, before, after, from, to));
    }
    for (const [d, set] of keys) for (const k of set) this.key(d, k);
  }
}

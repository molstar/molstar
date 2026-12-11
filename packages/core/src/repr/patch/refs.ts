/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

// A ref's value (_spec/patches.md "Patches", Refs follow a move or a rename): what a ref names is the node at its id
// run, the leading ids of its address. Here are its text, the site key that places it in its node, its runs parsed
// once, and its rewrite when an address prefix moves. A relative ref's runs are its holder's to give (_spec/README.md
// "Addresses", Relative addresses): resolved against the address of the node whose value holds it, and rewritten when
// its holder or its target moves apart. Finding refs in a tree is ref-pass.ts; the ref index is ref-index.ts.

import {
  type Address,
  type AddressAtom,
  type AddressPattern,
  address,
  isNode,
  type Node,
  parseAddress,
  printAddress,
  printPattern,
  resolveAddress,
  resolveRelative,
  type Segment,
  type TreePath,
  type Value,
} from '../tree/index.js';
import { addressAtomOf } from '../tree/address.js';
import type { Language } from '../schema/language.js';
import type { Where } from './patch.js';
import { isUnder, sameAddress } from './paths.js';
import { siteKeyOf } from './work.js';

/** A ref's value: an address atom (a ref anywhere), or an address string in a slot a language types `ref`. */
export type RefValue = string | AddressAtom;

/** A ref's text: the string, or the atom's canonical printing. */
export const refText = (v: RefValue): string => (typeof v === 'string' ? v : v.text);

/**
 * Where in its node a ref is, as one key: a param's own key, custom data's and a data form's args' marked apart (`rel`
 * is `['params', key, …]`, `['custom', key, …]` or `['args', i, …]`). What an op sets or unsets, and what a rewrite
 * writes, is one such key.
 */
export function siteKey(rel: TreePath): string {
  return siteKeyOf(rel[0] as Where | 'args', rel[1]);
}

/** A site key read back: where it is in its node and its key there (an arg's index for `args`). */
export function keyOfSite(key: string): { readonly where: Where | 'args'; readonly key: string } {
  const i = key.indexOf('\u0000');
  return i < 0 ? { where: 'params', key } : { where: key.slice(0, i) as Where | 'args', key: key.slice(i + 1) };
}

/** The leading ids of an address, then those of the addresses nested in its forms' values. */
function runsOf(pattern: AddressPattern): Address[] {
  const run: string[] = [];
  for (const s of pattern.segments) {
    if (typeof s !== 'string') break;
    run.push(s);
  }
  const out: Address[] = [run];
  const nested = (v: Value | undefined) => {
    if (typeof v === 'string' && v.startsWith('/')) {
      const p = parseAddress(v).pattern;
      if (p) out.push(...runsOf(p));
    } else if (Array.isArray(v)) v.forEach(nested);
    else if (isNode(v)) for (const k of Object.keys(v.params ?? {})) nested(v.params![k]);
  };
  for (const s of pattern.segments)
    if (typeof s !== 'string') for (const k of Object.keys(s.params ?? {})) nested(s.params![k]);
  return out;
}

/**
 * A ref with `from` (an address prefix) moved to `to`: its id run if `from` is a prefix of it, and the addresses
 * nested in its forms the same way (they are part of it, an atom's too). The value unchanged (the same string or atom)
 * when nothing matches, else printed canonically: a string as a string, an atom as an atom.
 */
export function rewriteRef(value: RefValue, from: Address, to: Address): RefValue {
  if (typeof value !== 'string') {
    const text = rewriteText(value.text, from, to);
    return text === value.text ? value : address(text);
  }
  return rewriteText(value, from, to);
}

function rewriteText(value: string, from: Address, to: Address): string {
  if (from.length && !value.includes(from[0])) return value;
  const pattern = parseAddress(value).pattern;
  if (!pattern) return value;
  let segments: Segment[] = [...pattern.segments];
  let changed = false;
  let run = 0;
  while (run < segments.length && typeof segments[run] === 'string') run++;
  if (run >= from.length && isUnder(segments.slice(0, run) as Address, from)) {
    segments = [...to, ...segments.slice(from.length)];
    changed = true;
  }
  // the nested addresses' rewriter only where there are forms (most refs are ids only)
  if (run < segments.length) {
    const nested = nestedRewriter(from, to);
    segments = segments.map((s) => (typeof s === 'string' ? s : nested.form(s)));
    changed ||= nested.changed;
  }
  return changed ? printAddress(segments, pattern.subtree) : value;
}

/** The addresses nested in forms' values, each rewritten as a ref is (they are part of the outer one). */
function nestedRewriter(from: Address, to: Address) {
  const out = { changed: false, form: (f: Node): Node => f };
  const nested = (v: Value | undefined): Value | undefined => {
    if (typeof v === 'string' && v.startsWith('/')) {
      const w = rewriteText(v, from, to);
      if (w !== v) out.changed = true;
      return w;
    }
    if (Array.isArray(v)) {
      const next = v.map(nested) as Value[];
      return next.some((x, i) => x !== v[i]) ? next : v;
    }
    if (isNode(v)) return out.form(v);
    return v;
  };
  out.form = (f: Node): Node => {
    if (!f.params) return f;
    let params: Record<string, Value> | undefined;
    for (const k of Object.keys(f.params)) {
      const w = nested(f.params[k]);
      if (w !== f.params[k]) (params ??= { ...f.params })[k] = w as Value;
    }
    return params ? { ...f, params } : f;
  };
  return out;
}

/** The leading ids of a pattern's segments. */
function idRun(segments: readonly Segment[]): Address {
  let n = 0;
  while (n < segments.length && typeof segments[n] === 'string') n++;
  return segments.slice(0, n) as Address;
}

/** Where an address moved from `from` to `to` is now (itself when it is not under `from`). */
export const moved = (a: Address, from: Address, to: Address): Address =>
  isUnder(a, from) ? [...to, ...a.slice(from.length)] : a;

/** Where an address now was before `moves` (in order), each undone from the last. */
export function movedBack(a: Address, moves: readonly { readonly from: Address; readonly to: Address }[]): Address {
  for (let i = moves.length - 1; i >= 0; i--) a = moved(a, moves[i].to, moves[i].from);
  return a;
}

/**
 * A ref as `rewriteRef` gives it, and a relative one from its holder's address before the move to after it. When
 * exactly one of its holder and its target is under `from` (they move apart), it is the minimal relative address from
 * the holder to where its target is now; when both or neither is, it is unchanged while it names the same node from
 * where its holder is now, else that minimal address. The addresses nested in its forms are rewritten as a ref's. So a
 * move and its reverse give a minimal ref back as it was. A relative ref with no holder before or after is unchanged.
 */
export function rewriteRefAt(
  value: RefValue,
  before: Address | undefined,
  after: Address | undefined,
  from: Address,
  to: Address,
): RefValue {
  const p = relativeOf(value);
  if (!p) return rewriteRef(value, from, to);
  const was = before && resolveRelative(p, before).pattern;
  if (!was || !after) return value;
  const run = idRun(was.segments);
  const apart = isUnder(before, from) !== isUnder(run, from);
  const target = moved(run, from, to);
  const own = idRun(p.segments).length;
  const nested = nestedRewriter(from, to);
  const rest = p.segments.slice(own).map((s) => (typeof s === 'string' ? s : nested.form(s)));
  if (!apart && !nested.changed) {
    const now = resolveRelative(p, after).pattern;
    if (now && sameAddress(idRun(now.segments), target)) return value;
  }
  let common = 0;
  while (common < after.length && common < target.length && after[common] === target[common]) common++;
  const pattern: AddressPattern = {
    segments: [...target.slice(common), ...rest],
    subtree: p.subtree,
    up: after.length - common,
  };
  const text = printPattern(pattern);
  if (text === (typeof value === 'string' ? value : value.text)) return value;
  return typeof value === 'string' ? text : addressAtomOf(pattern);
}

/** A ref's pattern when it is relative (an atom's, or a string's read as one, parsed once a text), else undefined. */
export function relativeOf(value: RefValue): AddressPattern | undefined {
  if (typeof value !== 'string') return value.pattern.up !== undefined ? value.pattern : undefined;
  const r = textRuns(value);
  return r && !Array.isArray(r) ? (r as AddressPattern) : undefined;
}

/** The runs of a ref no holder resolves (content without an address, a step above the root): they name no node. */
export const Unresolved: readonly Address[] = [['\u0000']];

/**
 * A ref's runs from its holder (the address of the node whose value holds it, undefined for content without one): an
 * absolute ref's own; a relative one's resolved against the holder, or `Unresolved`. Undefined when it is no address.
 */
export function runsAt(value: RefValue, holder: Address | undefined): readonly Address[] | undefined {
  const p = relativeOf(value);
  return p ? relativeRuns(value, p, holder) : parsedRuns(value);
}

/**
 * A relative ref's runs from its holder, resolved once per text and the holder's ancestor it starts from (most relative
 * refs of a spec repeat a few texts from a few places).
 */
export function relativeRuns(value: RefValue, p: AddressPattern, holder: Address | undefined): readonly Address[] {
  const up = p.up!;
  if (!holder || up > holder.length) return Unresolved;
  const text = typeof value === 'string' ? value : value.text;
  const base = holder.length - up;
  let key = text;
  for (let i = 0; i < base; i++) key += `\u0000${holder[i]}`;
  let runs = Resolved.get(key);
  if (!runs) {
    const resolved = resolveRelative(p, holder).pattern;
    runs = resolved ? runsOf(resolved) : Unresolved;
    if (Resolved.size > 50_000) Resolved.clear();
    Resolved.set(key, runs);
  }
  return runs;
}

const Resolved = new Map<string, readonly Address[]>();

/** Something with a node's values: a node, or a draft of one. */
export interface Holding {
  readonly params?: Readonly<Record<string, Value>>;
  readonly custom?: Readonly<Record<string, Value>>;
  readonly args?: readonly Value[];
}

/**
 * A language's record kind and the keys of definitions a node of it is read as a record at, by role (_spec/schema.md
 * "Definitions", Record kinds): a def's parameters (and every record position of a parameter's type), a use's
 * arguments, a def's body root's exposed names. There its refs are its holder's, as a record's are; elsewhere it is a
 * node of its kind like any other.
 */
export interface HeldRecords {
  readonly kind: string;
  readonly def: string;
  readonly use: string;
  readonly parameters: string;
  readonly with: string;
  readonly exposes: string;
}

const Held = new WeakMap<Language, HeldRecords | null>();

/** A language's `HeldRecords`, one object a language; undefined when it names no record kind. */
export function heldRecords(language: Language | undefined): HeldRecords | undefined {
  const d = language?.definitions;
  if (d?.recordKind === undefined) return undefined;
  let h = Held.get(language!);
  if (h === undefined) {
    const { parameters, exposes } = d.keys;
    h = { kind: d.recordKind, def: d.def, use: d.use, parameters, with: d.keys.with, exposes };
    Held.set(language!, h);
  }
  return h ?? undefined;
}

/**
 * Where a holder sits, for the record reading (`holderOf`): the language's `HeldRecords`, and the root the holder's
 * address is read in (its kind, when the holder is a bare record of values, and its parent's: a def's body root),
 * or its parent's kind given.
 */
export interface RecordPlace {
  readonly records: HeldRecords;
  readonly root?: Node;
  readonly parent?: string;
}

/** A record-kind node as a record is written: no id, no children, no args. */
const recordNode = (records: HeldRecords, v: unknown): boolean =>
  isNode(v) && v.kind === records.kind && v.id === undefined && v.children === undefined && v.args === undefined;

/**
 * What a key of a holder is read as by its role: `names` a def's parameters (a record from a name to a type),
 * `record` a use's arguments or a body root's exposed names; undefined anywhere else.
 */
function roleOf(place: RecordPlace, node: Holding, at: Address, key: string | number): 'names' | 'record' | undefined {
  const r = place.records;
  if (key !== r.parameters && key !== r.with && key !== r.exposes) return undefined;
  const own = (node as { kind?: unknown }).kind;
  const kind = typeof own === 'string' ? own : place.root && resolveAddress(place.root, at)?.kind;
  if (key === r.parameters && kind === r.def) return 'names';
  if (key === r.with && kind === r.use) return 'record';
  if (key !== r.exposes || !at.length) return undefined;
  const draftParent = (node as { parent?: { kind?: unknown } }).parent;
  const parent =
    place.parent ??
    (draftParent && typeof draftParent.kind === 'string'
      ? draftParent.kind
      : place.root && resolveAddress(place.root, at.slice(0, -1))?.kind);
  return parent === r.def ? 'record' : undefined;
}

/**
 * The address of the node that holds the ref at `rel` (`[where, key, …]`) in `node`, at `at`: `at`, unless the path
 * passes through a node held in a value (a slot's, a data form's), which has no address. With a record kind
 * (`place`), a record-kind node at a key of definitions read by its role is the record it is read as, and so is one
 * at a record position of a parameter's type (the type, `of` and its items, `fields`, `columns`; never in `default`):
 * its refs are its holder's.
 */
export function holderOf(
  node: Holding | undefined,
  at: Address | undefined,
  rel: TreePath,
  place?: RecordPlace,
): Address | undefined {
  if (!at || !node) return undefined;
  if (rel.length <= 2) return at;
  let v: unknown = (node as Record<string, unknown>)[rel[0]];
  // where a record-kind node is a record: `rec` the key's record, `names` a record of types by name, `type` a type,
  // `of` a type or a list of types; `none` elsewhere
  let pos: 'none' | 'rec' | 'names' | 'type' | 'of' = 'none';
  for (let i = 1; i < rel.length; i++) {
    if (i > 1 && isNode(v)) {
      if (pos === 'none' || !recordNode(place!.records, v) || rel[i] !== 'params') return undefined;
      v = v.params;
      continue;
    }
    const step = rel[i];
    if (i === 1) {
      const role = place && rel[0] === 'params' ? roleOf(place, node, at, step) : undefined;
      pos = role === 'names' ? 'names' : role === 'record' ? 'rec' : 'none';
    } else if (pos === 'rec') pos = 'none';
    else if (pos === 'names') pos = 'type';
    else if (pos === 'of' && Array.isArray(v)) pos = 'type';
    else if (pos === 'type' || pos === 'of')
      pos = step === 'of' ? 'of' : step === 'fields' || step === 'columns' ? 'names' : 'none';
    v = typeof v === 'object' && v !== null ? (v as Record<string | number, unknown>)[step] : undefined;
  }
  return at;
}

/**
 * The holder of a ref `tail` (child positions) below `node` at `at`: each child on the way named by its id (`place`
 * as `holderOf`'s, the walk giving each child its parent).
 */
export function holderBelow(
  node: Node,
  at: Address | undefined,
  tail: readonly number[],
  rel: TreePath,
  place?: RecordPlace,
) {
  let n: Node | undefined = node;
  let parent: Node | undefined;
  let a = at;
  for (const i of tail) {
    parent = n;
    n = n?.children?.[i];
    a = a && n?.id !== undefined ? [...a, n.id] : undefined;
  }
  return holderOf(n, a, rel, place && parent ? { ...place, parent: parent.kind } : place);
}

/**
 * A ref text's runs, parsed once per text (most refs of a spec repeat a few texts); a relative one's pattern, frozen
 * (its runs are its holder's to give).
 */
const Parsed = new Map<string, readonly Address[] | AddressPattern | null>();
function textRuns(value: string): readonly Address[] | AddressPattern | null {
  let runs = Parsed.get(value);
  if (runs === undefined) {
    const pattern = parseAddress(value, { relative: true }).pattern;
    runs = !pattern ? null : pattern.up !== undefined ? Object.freeze(pattern) : runsOf(pattern);
    if (Parsed.size > 50_000) Parsed.clear();
    Parsed.set(value, runs);
  }
  return runs;
}

/**
 * A ref's runs when it is absolute, its pattern when relative, null when it is no address: one lookup a site (the
 * ref index's build reads every site so).
 */
export function runsOrPattern(value: RefValue): readonly Address[] | AddressPattern | null {
  if (typeof value === 'string') return textRuns(value);
  return value.pattern.up !== undefined ? value.pattern : (parsedRuns(value) ?? null);
}

/** An atom's runs, read once per atom from its pattern (an atom is always an address). */
const AtomRuns = new WeakMap<AddressAtom, readonly Address[]>();

/** An absolute ref's runs; undefined when it is no address, or relative (its holder resolves it: `runsAt`). */
export function parsedRuns(value: RefValue): readonly Address[] | undefined {
  if (typeof value !== 'string') {
    if (value.pattern.up !== undefined) return undefined;
    let r = AtomRuns.get(value);
    if (!r) AtomRuns.set(value, (r = runsOf(value.pattern)));
    return r;
  }
  const runs = textRuns(value);
  return runs && Array.isArray(runs) ? runs : undefined;
}

/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

// Normalization on read (_spec/schema.md "Normalization"): a codec
// decodes a column as a plain array, and normalizing turns every value of a `column` param (a table's declared columns
// among them) into its declared typed array. Equality, hashing and printing are defined on normalized trees. The read
// pipeline is decode, migrate, then validate and normalize (`validateAndNormalize`). Unchanged subtrees are shared:
// a tree that is already normalized comes back as the same object. Atoms are read by their slot's type: a string in a
// `symbol` slot is a symbol, a symbol in a `string` slot its name and a quantity its printing (`7.1uM`), a quantity
// string in a `number` slot with a unit a quantity (kept as written, never converted), an address string in a `ref`
// slot (not with `in`: that is a bare id) an address atom, a bigint in a `number` slot its nearest number and in a
// `long` integer slot an id's one form. Elsewhere (`any`, `custom`, a data form's untyped args) a value is what the
// text wrote.

import {
  type AddressAtom,
  type Column,
  columnType,
  hasErrors,
  integerId,
  type Issue,
  isColumn,
  isNode,
  isRecord,
  type Node,
  own,
  parseAddress,
  toColumn,
  type Value,
  type ValueRecord,
} from '../tree/index.js';
import { addressAtomOf } from '../tree/address.js';
import { isRelativeWord, quantityText, readQuantity } from '../tree/atoms.js';
import { isAddressAtom, isQuantity, isSym, sym } from '../tree/values.js';
import type { Fields, KindSpec, Language, ParamType } from './language.js';
import { categoryNames, type ValidateOptions } from './checker.js';
import { keyRecord } from './definitions.js';
import { slotLanguage } from './ops.js';
import { unionMember, validate } from './validate.js';

export interface NormalizeOptions {
  /** The languages slots may name, resolved late, as validation's. */
  readonly languages?: (id: string) => Language | undefined;
}

/**
 * Whether values of a type may hold something to normalize: a column, a table, a slot's node, an atom its slot reads
 * by type (a string, a symbol, a number, a long integer), a union's member.
 */
const Needs = new WeakMap<object, boolean>();
function needs(t: ParamType): boolean {
  let n = Needs.get(t);
  if (n !== undefined) return n;
  switch (t.type) {
    case 'column':
    case 'table':
    case 'node':
    case 'string':
    case 'symbol':
      n = true;
      break;
    case 'number':
    case 'ref':
      n = true;
      break;
    case 'integer':
      n = t.long === true;
      break;
    case 'list':
    case 'map':
      n = needs(t.of);
      break;
    case 'record':
      n = Object.values(t.fields).some(needs);
      break;
    case 'union':
      n = t.of.some(needs);
      break;
    default:
      n = false;
  }
  Needs.set(t, n);
  return n;
}

/**
 * The address atom of an address string, or undefined when it is none (validation says why). Atoms are immutable, so
 * one text's atom is shared: most refs of a spec repeat a few texts, and a spec read again normalizes cheaply.
 */
const RefAtoms = new Map<string, AddressAtom | null>();
function refAtom(text: string): AddressAtom | undefined {
  let a = RefAtoms.get(text);
  if (a === undefined) {
    // an address from the root, or a relative one (the word rule): its holder resolves it
    const pattern =
      text.startsWith('/') || isRelativeWord(text) ? parseAddress(text, { relative: true }).pattern : undefined;
    a = pattern ? addressAtomOf(pattern) : null;
    if (RefAtoms.size > 50_000) RefAtoms.clear();
    RefAtoms.set(text, a);
  }
  return a ?? undefined;
}

/**
 * The text of an address atom `.` or `..`, else undefined: under `typed` the words read as address atoms (the word
 * rule), and in a string or symbol slot they are the text they were (a blank insertion code is `.`).
 */
const bareDot = (v: Value): string | undefined =>
  isAddressAtom(v) && (v.text === '.' || v.text === '..') ? v.text : undefined;

/**
 * The tree with every column param as its declared typed array; best effort: a value that does not fit its type is
 * left as it is (validation says why). Kinds the language lacks are left as they are.
 */
export function normalize(language: Language, root: Node, options: NormalizeOptions = {}): Node {
  const resolve = (id: string) => slotLanguage(id, language, options.languages);
  return normalizer(resolve).node(language, root);
}

/**
 * A value normalized against its param type, as `normalize` reads a param of that type (what a patch's `set` writes);
 * slots resolve through `options.languages`. Best effort: a value that does not fit is left as it is.
 */
export function normalizeValue(type: ParamType, value: Value, options: NormalizeOptions = {}): Value {
  return normalizer((id) => slotLanguage(id, undefined, options.languages)).value(type, value);
}

/**
 * `normalize`, each node, list and record read once an object (by its type, a node by its language): a value held at
 * many places costs its distinct objects, and its normalization is shared. Expansion's (_spec/definitions.md
 * "Expansion", Bounded), whose filled bodies hold an argument at every place it lands; the results are `normalize`'s.
 */
export function normalizeShared(language: Language, root: Node, options: NormalizeOptions = {}): Node {
  const resolve = (id: string) => slotLanguage(id, language, options.languages);
  return normalizer(resolve, true).node(language, root);
}

/** A body root's exposed names, read as refs. */
const ExposesType: ParamType = { type: 'map', of: { type: 'ref' } };

/** A memo by two objects. */
type Memo2<K extends object, V> = WeakMap<K, WeakMap<object, V>>;
function memoGet<K extends object, V>(m: Memo2<K, V> | undefined, k: K, o: object): V | undefined {
  return m?.get(k)?.get(o);
}
function memoSet<K extends object, V>(m: Memo2<K, V> | undefined, k: K, o: object, v: V): V {
  if (!m) return v;
  let inner = m.get(k);
  if (!inner) m.set(k, (inner = new WeakMap()));
  inner.set(o, v);
  return v;
}

function normalizer(resolve: (id: string) => Language | undefined, shared = false) {
  const nodes: Memo2<Language, Node> | undefined = shared ? new WeakMap() : undefined;
  const values: Memo2<ParamType, Value> | undefined = shared ? new WeakMap() : undefined;
  function node(lang: Language, n: Node): Node {
    const known = memoGet(nodes, lang, n);
    if (known !== undefined) return known;
    return memoSet(nodes, lang, n, nodeOnce(lang, n));
  }
  function nodeOnce(lang: Language, n: Node): Node {
    // an unknown (extension) kind is kept as it is; its children are still the language's
    const spec: KindSpec | undefined = own(lang.kinds, n.kind);
    const params = spec?.params && n.params ? record(spec.params, n.params) : n.params;
    let args = n.args;
    if (spec?.data && n.args) {
      const specs = spec.data.args;
      const out = n.args.map((v, i) => (specs.length ? value(specs[Math.min(i, specs.length - 1)], v) : v));
      if (out.some((v, i) => v !== n.args![i])) args = out;
    }
    let children = n.children;
    if (n.children) {
      // a def's body root carries its exposed names by their role: relative addresses, refs (definitions.md)
      const body = lang.definitions && n.kind === lang.definitions.def ? lang.definitions.keys.exposes : undefined;
      const out = n.children.map((c) => (body ? exposes(lang, node(lang, c), body) : node(lang, c)));
      if (out.some((c, i) => c !== n.children![i])) children = out;
    }
    if (params === n.params && args === n.args && children === n.children) return n;
    const next: { -readonly [K in keyof Node]: Node[K] } = { ...n };
    if (params) next.params = params;
    if (args) next.args = args;
    if (children) next.children = children;
    return next;
  }

  /**
   * A body root's exposed names: each an address string its atom; read by the one reader, so a node of the record
   * kind has its params normalized and is kept (_spec/schema.md "Definitions", Record kinds).
   */
  function exposes(lang: Language, n: Node, key: string): Node {
    const r = keyRecord(lang, n, key);
    if (r === undefined || r === 'malformed') return n;
    const out = value(ExposesType, r.record);
    if (out === r.record) return n;
    return { ...n, params: { ...n.params, [key]: r.node ? { ...r.node, params: out as ValueRecord } : out } };
  }

  function record(specs: Fields, values: Readonly<Record<string, Value>>): Readonly<Record<string, Value>> {
    let out: Record<string, Value> | undefined;
    for (const key of Object.keys(values)) {
      const spec = own(specs, key);
      const v = values[key];
      if (!spec || v === undefined || !needs(spec)) continue;
      const w = value(spec, v);
      if (w !== v) (out ??= { ...values })[key] = w;
    }
    return out ?? values;
  }

  function value(t: ParamType, v: Value): Value {
    // no type changes a number
    if (typeof v === 'number' || !needs(t)) return v;
    // a list or record by its type, once an object (a node by its language, in `node`)
    if (values && v !== null && typeof v === 'object' && !isNode(v) && (Array.isArray(v) || isRecord(v))) {
      const known = memoGet(values, t, v);
      if (known !== undefined) return known;
      return memoSet(values, t, v, valueOnce(t, v));
    }
    return valueOnce(t, v);
  }

  function valueOnce(t: ParamType, v: Value): Value {
    switch (t.type) {
      case 'string':
        return isSym(v) ? v.name : isQuantity(v) ? quantityText(v.value, v.unit) : (bareDot(v) ?? v);
      case 'symbol':
        return typeof v === 'string' ? sym(v) : bareDot(v) !== undefined ? sym(bareDot(v)!) : v;
      case 'number': {
        // a quantity string (`4.2nm`) in a slot with a unit: the quantity, as written
        // by the unit grammar alone, hook or not (validation reads it the same way)
        if (typeof v === 'string') return (t.unit !== undefined && readQuantity(v)) || v;
        // a measured value: a bigint is its nearest number
        return typeof v === 'bigint' ? Number(v) : v;
      }
      case 'integer':
        // an id in its one form
        return typeof v === 'bigint' ? (integerId(v) ?? v) : v;
      case 'ref':
        // a bare id read as a symbol (`typed`) is its name; an address string in a plain ref is its atom
        if (t.in !== undefined) return isSym(v) ? v.name : v;
        return typeof v === 'string' ? (refAtom(v) ?? v) : v;
      case 'column':
        return toColumn(t.of, Array.isArray(v) ? categoryNames(t, v) : v, t.missing) ?? v;
      case 'table':
        return isRecord(v) ? record(t.columns, v) : v;
      case 'record':
        return isRecord(v) ? record(t.fields, v) : v;
      case 'list': {
        if (!Array.isArray(v)) return v;
        // copied only from the first item that changes: a normalized list costs no allocation
        let out: Value[] | undefined;
        for (let i = 0; i < v.length; i++) {
          const x = value(t.of, v[i]);
          if (x !== v[i]) (out ??= v.slice())[i] = x;
        }
        return out ?? v;
      }
      case 'map': {
        if (!isRecord(v)) return v;
        let out: Record<string, Value> | undefined;
        for (const key of Object.keys(v)) {
          const w = value(t.of, v[key]);
          if (w !== v[key]) (out ??= { ...v })[key] = w;
        }
        return out ?? v;
      }
      case 'union': {
        // a number, a boolean or null is never changed: no member is looked up for it
        if (v === null || typeof v === 'number' || typeof v === 'boolean') return v;
        // the member validation reads it by
        const m = unionMember(t.of, v, { languages: resolve });
        return m ? value(m, v) : v;
      }
      case 'node': {
        const lang = isNode(v) ? resolve(t.language) : undefined;
        return lang && isNode(v) ? node(lang, v) : v;
      }
      default:
        return v;
    }
  }

  return { node, value };
}

/**
 * Validation, then normalization when there is no error (warnings and infos kept): the read pipeline's last step.
 * `node` is absent when the tree is invalid.
 */
export function validateAndNormalize(
  language: Language,
  root: Node,
  options: ValidateOptions = {},
): { readonly node?: Node; readonly issues: readonly Issue[] } {
  const issues = validate(language, root, options);
  if (hasErrors(issues)) return { issues };
  return { node: normalize(language, root, options), issues };
}

/**
 * A value's type at its place, a union read by its member for the value (as validation and normalization read it); any
 * other type as it is; none in an untyped place. What an encoder passes down its walk (_spec/codecs.md "Codecs", Where
 * a column is plain and where tagged).
 */
export function placeType(
  t: ParamType | undefined,
  v: Value,
  languages: (id: string) => Language | undefined,
): ParamType | undefined {
  return t?.type === 'union' ? placeType(unionMember(t.of, v, { languages }), v, languages) : t;
}

/**
 * Whether a value is written plain at a place declaring `t` (_spec/codecs.md "Codecs", Where a column is plain and where
 * tagged), which normalization reads back typed: a column of the declared element type in a column param (a union's
 * column member of its type), an address atom in a plain `ref` (in a union, where the member for its text is a plain
 * ref, not a `string` first). Decided by the place on the encoder's walk, never by the object: one object held at a
 * declared place and at an untyped one is plain at the first and tagged at the second.
 */
export function plainAt(t: ParamType | undefined, v: Value, languages: (id: string) => Language | undefined): boolean {
  if (!t) return false;
  if (isColumn(v)) {
    const of = columnType(v as Column);
    return t.type === 'column'
      ? t.of === of
      : t.type === 'union' && t.of.some((m) => m.type === 'column' && m.of === of);
  }
  if (!isAddressAtom(v)) return false;
  const m = t.type === 'union' ? unionMember(t.of, v.text, { languages }) : t;
  return m?.type === 'ref' && m.in === undefined;
}

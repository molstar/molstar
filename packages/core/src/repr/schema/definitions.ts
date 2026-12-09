/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

// Definitions and uses as a language names them (_spec/schema.md "Definitions"): a definition holds one body root, with
// typed parameters; a use names it by address, with arguments by name and overrides. The kinds, the forms and the keys
// are the language's (`Language.definitions`), so no word of `repr`'s sits in its tree. Here: the description, its
// check (`checkLanguage` reports it), the def a use names, parameters read as data, and whether every value of one
// type fits another (a hole in a typed slot).

import {
  type Address,
  type AddressPattern,
  IdPattern,
  isAddressAtom,
  isNode,
  isRecord,
  isReservedKey,
  isSym,
  KindPattern,
  type Node,
  own,
  parseAddress,
  resolveAddress,
  type TreePath,
  type Value,
  type ValueRecord,
} from '../tree/index.js';
import { isRelativeWord } from '../tree/atoms.js';
import { childById } from '../tree/select.js';
import type { Fields, Language, ParamSpec, ParamType } from './language.js';
import { nameOf, OverrideSuffix } from './ops.js';

export { nameOf };

/** The kinds, forms and keys a language names for definitions (`Language.definitions`). */
export interface DefinitionsSpec {
  /** The kind of a definition. */
  readonly def: string;
  /** The kind of a use. */
  readonly use: string;
  /** The hole: a data-form kind the language declares, `(<param> <name>)`. */
  readonly param: string;
  /** The address step naming an exposed node, `(<exposed> <name>)`: a step only, never a node's kind. */
  readonly exposed: string;
  readonly keys: DefinitionKeys;
  /** The default bound on nested uses (validation's chains, expansion's nesting); else 32. */
  readonly maxNesting?: number;
  /**
   * The default bound on placed values (each node, list item and record field, at every place): validation's per def
   * and use, expansion's over the derived tree; else 10^7.
   */
  readonly maxNodes?: number;
  /**
   * A kind whose node, held at `parameters`, `with` or `exposes`, is read as the record of its params (a language with
   * no bare record writes its records so); absent: those keys hold records only.
   */
  readonly recordKind?: string;
}

/** The keys of definitions and uses, by their role. */
export interface DefinitionKeys {
  /** On a def: a record from a name to a `ParamSpec` as data. */
  readonly parameters: string;
  /** On a def's body root: a record from a name to a relative address from it. */
  readonly exposes: string;
  /** On a use: the def's address. */
  readonly def: string;
  /** On a use: the arguments, by name. */
  readonly with: string;
  /** On a use: the overrides, a slot of the override patch language. */
  readonly set: string;
}

/** A definition a resolver found outside the tree, and its hash (opaque: a cache key, namespaced apart). */
export interface ResolvedDef {
  readonly def: Node;
  readonly hash: string;
}

/** Finds a definition outside the tree by address (a library's): call-stable, one answer an address in one call. */
export type DefResolver = (address: Address) => ResolvedDef | undefined;

/** The default bound on nested uses. */
export const DefaultMaxNesting = 32;
/** The default bound on placed nodes. */
export const DefaultMaxNodes = 10_000_000;

/** A language's bound on nested uses. */
export const maxNestingOf = (d: DefinitionsSpec) => d.maxNesting ?? DefaultMaxNesting;
/** A language's bound on nodes. */
export const maxNodesOf = (d: DefinitionsSpec) => d.maxNodes ?? DefaultMaxNodes;

/**
 * Whether a param type declares a key read as a record: `any` (both spellings), a `map` of `any` (records only), or a
 * `node` slot of the language taking the record kind alone (its nodes only).
 */
const recordSlot = (language: Language, t: ParamType | undefined) =>
  !!t &&
  (t.type === 'any' ||
    (t.type === 'map' && t.of.type === 'any') ||
    (language.definitions?.recordKind !== undefined &&
      t.type === 'node' &&
      t.language === language.id &&
      t.kinds?.length === 1 &&
      t.kinds[0] === language.definitions.recordKind));

/**
 * What is wrong with a language's definitions (`checkLanguage` reports each as `repr.schema.language.definitions`):
 * the def kind declares `parameters` (a record: `any`, a `map` of `any`, or a node slot of the record kind), the use
 * kind `def` (a plain ref), `with` (a record, as `parameters`) and `set` (a `node` slot of `<language id>.override`);
 * the hole kind is a data form with one positional (the name, a string); the exposed step is a word that is no kind of
 * the language; the record kind a kind of it with no id, data or params; no kind, form or key is named twice.
 */
export function definitionsMisfits(language: Language): { readonly message: string; readonly at: string[] }[] {
  const d = language.definitions;
  if (!d) return [];
  const out: { message: string; at: string[] }[] = [];
  const bad = (message: string, ...at: string[]) => out.push({ message, at });
  const forms = [d.def, d.use, d.param, d.exposed, ...(d.recordKind !== undefined ? [d.recordKind] : [])];
  if (new Set(forms).size !== forms.length) bad('A kind or form of definitions is named twice');
  const keys = [d.keys.parameters, d.keys.exposes, d.keys.def, d.keys.with, d.keys.set];
  if (new Set(keys).size !== keys.length) bad('A key of definitions is named twice');
  for (const k of keys)
    if (typeof k !== 'string' || !IdPattern.test(k) || isReservedKey(k)) bad('A key of definitions is not an id', k);
  for (const k of [d.def, d.use, d.param])
    if (!own(language.kinds, k)) bad('A kind of definitions names no kind of the language', k);
  if (!KindPattern.test(d.exposed) || own(language.kinds, d.exposed))
    bad('The exposed step is a word that names no kind of the language', d.exposed);
  for (const [name, v] of [
    ['maxNesting', d.maxNesting],
    ['maxNodes', d.maxNodes],
  ] as const)
    if (v !== undefined && !(Number.isInteger(v) && v > 0)) bad(`${name} is a positive integer`);
  const field = (kind: string, key: string) => own(language.kinds, kind)?.params?.[key];
  if (own(language.kinds, d.def)?.ids === 'forbidden') bad('A def is named by its id: its kind takes one', d.def);
  const records =
    d.recordKind !== undefined ? `any, a map of any, or a node slot of ${d.recordKind}` : 'any or a map of any';
  if (own(language.kinds, d.def) && !recordSlot(language, field(d.def, d.keys.parameters)))
    bad(`A def declares its parameters: ${records}`, d.def, d.keys.parameters);
  if (own(language.kinds, d.use)) {
    const def = field(d.use, d.keys.def);
    if (!def || def.type !== 'ref' || def.in !== undefined)
      bad('A use declares its def: a plain ref', d.use, d.keys.def);
    if (!recordSlot(language, field(d.use, d.keys.with)))
      bad(`A use declares its arguments: ${records}`, d.use, d.keys.with);
    const set = field(d.use, d.keys.set);
    if (!set || set.type !== 'node' || set.language !== `${language.id}${OverrideSuffix}`)
      bad(`A use declares its overrides: a node slot of ${language.id}${OverrideSuffix}`, d.use, d.keys.set);
  }
  const hole = own(language.kinds, d.param)?.data;
  if (own(language.kinds, d.param) && (!hole || hole.args.length !== 1 || hole.rest || hole.args[0].type !== 'string'))
    bad('The hole is a data form with one positional value: its name, a string', d.param);
  if (d.recordKind !== undefined) {
    const r = own(language.kinds, d.recordKind);
    if (!r) bad('The record kind names no kind of the language', d.recordKind);
    else if ((r.ids !== undefined && r.ids !== 'forbidden') || r.data || (r.params && Object.keys(r.params).length))
      bad('The record kind takes no id, no positional values and declares no params', d.recordKind);
  }
  return out;
}

/**
 * An address a use or a ref names, read from its value: an address atom, or an address string (a `with` argument is
 * untyped, so a ref there may be either). Undefined when it is none.
 */
export function addressValue(v: Value | undefined): AddressPattern | undefined {
  if (isAddressAtom(v)) return v.pattern;
  if (typeof v !== 'string' || !(v.startsWith('/') || isRelativeWord(v))) return undefined;
  return parseAddress(v, { relative: true }).pattern;
}

/** The node at a pattern of ids from the root, or undefined (a form, a subtree or a relative pattern names none). */
function exactNode(root: Node, p: AddressPattern): Node | undefined {
  if (p.up !== undefined || p.subtree || p.segments.some((s) => typeof s !== 'string')) return undefined;
  return resolveAddress(root, p.segments as Address);
}

/**
 * The def at an absolute address: the tree's def there (a node of the def kind), else the resolver's. An address the
 * tree holds another kind at is no def, and the resolver is not asked: a tree node names it.
 */
export function findDef(
  d: DefinitionsSpec,
  root: Node | undefined,
  address: AddressPattern,
  resolve: DefResolver | undefined,
): Node | undefined {
  const n = root ? exactNode(root, address) : undefined;
  if (n) return n.kind === d.def ? n : undefined;
  if (!resolve || address.up !== undefined || address.segments.some((s) => typeof s !== 'string')) return undefined;
  const r = resolve(address.segments as Address);
  return r && isNode(r.def) && r.def.kind === d.def ? r.def : undefined;
}

/**
 * The nearest def above the node at `address` (strictly; with `self`, the node itself too): its address and node, or
 * undefined. A node inside a body has one; the body root is the def's child on the way.
 */
export function defAbove(
  d: DefinitionsSpec,
  root: Node,
  address: Address,
  self = false,
): { readonly at: Address; readonly def: Node } | undefined {
  let n: Node | undefined = root;
  let out: { at: Address; def: Node } | undefined;
  const end = self ? address.length : address.length - 1;
  for (let i = 0; i < end && n; i++) {
    n = childById(n, address[i]);
    if (n?.kind === d.def) out = { at: address.slice(0, i + 1), def: n };
  }
  return out;
}

/** A use a node holds: itself, or one in a slot of its params (`rel` from the node to it). */
export interface HeldUse {
  readonly use: Node;
  readonly rel: TreePath;
}

/** The uses a node holds: itself when it is one, else the uses in its params' slots (a node, or one in a list). */
export function heldUses(d: DefinitionsSpec, n: Node | undefined): HeldUse[] {
  if (!n) return [];
  if (n.kind === d.use) return [{ use: n, rel: [] }];
  const out: HeldUse[] = [];
  if (n.params)
    for (const k of Object.keys(n.params)) {
      const v: Value = n.params[k];
      if (isNode(v) && v.kind === d.use) out.push({ use: v, rel: ['params', k] });
      else if (Array.isArray(v))
        v.forEach((x, i) => {
          if (isNode(x) && x.kind === d.use) out.push({ use: x, rel: ['params', k, i] });
        });
    }
  return out;
}

/** A def's body root: its one child, with an id; undefined when it has none, more than one, or an id-less one. */
export function bodyOf(def: Node): Node | undefined {
  const c = def.children;
  return c?.length === 1 && c[0].id !== undefined ? c[0] : undefined;
}

/** Whether a value is a node of the record kind as a record is written: no id, no children, no args. */
export function isRecordNode(d: DefinitionsSpec, v: Value | undefined): v is Node {
  return (
    d.recordKind !== undefined &&
    isNode(v) &&
    v.kind === d.recordKind &&
    v.id === undefined &&
    v.children === undefined &&
    v.args === undefined
  );
}

const NoFields: ValueRecord = Object.freeze({});

/**
 * A key of definitions read as a record (_spec/schema.md "Definitions", Record kinds): a def's `parameters`, a use's
 * `with`, a body root's `exposes`. A record is itself, a node of the record kind its params (`node`: that node);
 * absent, undefined; anything else `'malformed'`: another value, a node of another kind, a record-kind node with an
 * id, children or args, one where the holder's kind declares the key a `map` (records only), or a record where it
 * declares a node slot of the record kind (its nodes only). The one reader every pass reads these keys through.
 */
export function keyRecord(
  language: Language,
  holder: Node,
  key: string,
): { readonly record: ValueRecord; readonly node?: Node } | 'malformed' | undefined {
  const v = holder.params ? own(holder.params, key) : undefined;
  if (v === undefined) return undefined;
  const declared = own(language.kinds, holder.kind)?.params?.[key]?.type;
  if (isRecord(v)) return declared === 'node' ? 'malformed' : { record: v };
  const d = language.definitions;
  if (!d || !isRecordNode(d, v) || declared === 'map') return 'malformed';
  return { record: v.params ?? NoFields, node: v };
}

/** The record a key of definitions holds on a node, read by its role (`keyRecord`), or undefined when it holds none. */
export const recordAt = (language: Language, n: Node, key: string): ValueRecord | undefined => {
  const r = keyRecord(language, n, key);
  return r === undefined || r === 'malformed' ? undefined : r.record;
};

/** How the placed-value counts read the keys of definitions in a language with a record kind (`recordReading`). */
export interface RecordReading {
  readonly language: Language;
  readonly d: DefinitionsSpec;
}

const Readings = new WeakMap<Language, RecordReading>();

/** A language's record reading, one object a language; undefined when it names no record kind (nothing to read). */
export function recordReading(language: Language): RecordReading | undefined {
  const d = language.definitions;
  if (d?.recordKind === undefined) return undefined;
  let r = Readings.get(language);
  if (!r) Readings.set(language, (r = { language, d }));
  return r;
}

/** `asData`'s memos, by what a value is read as: a type, a record of types by name, a plain value. */
interface DataMemo {
  readonly type: WeakMap<object, Value>;
  readonly names: WeakMap<object, Value>;
  readonly plain: WeakMap<object, Value>;
}

type Reading = keyof DataMemo;

/**
 * A parameter's type read as data: every symbol its name (the `typed` dialect reads bare words as symbols), and a node
 * of the record kind its params' record (`asRecord`) at a record position of the type only: the type itself, `of` and
 * its items, `fields` and `columns` (a record of types by name, so a key there is a name, `default` too) and each type
 * in them; anywhere else (a type's `default`, `enum`, another key) a node stays a node, as the counts and ref holders
 * read it.
 */
function asData(v: Value, asRecord: (v: Value) => Value, memo: DataMemo, reading: Reading = 'type'): Value {
  // read once an object: a type held at many places (a doubling) is one object read once
  const m = memo[reading];
  const known = v !== null && typeof v === 'object' ? m.get(v) : undefined;
  if (known !== undefined) return known;
  const w = reading === 'plain' ? v : asRecord(v);
  let out: Value = w;
  if (isSym(w)) out = w.name;
  else if (Array.isArray(w)) out = w.map((x) => asData(x, asRecord, memo, 'plain'));
  else if (isRecord(w)) {
    const r: Record<string, Value> = {};
    for (const k of Object.keys(w)) {
      const x = w[k];
      if (reading === 'plain') r[k] = asData(x, asRecord, memo, 'plain');
      else if (reading === 'names') r[k] = asData(x, asRecord, memo, 'type');
      else if (k === 'default') r[k] = x;
      else if (k === 'of')
        r[k] = Array.isArray(x) ? x.map((y) => asData(y, asRecord, memo, 'type')) : asData(x, asRecord, memo, 'type');
      else r[k] = asData(x, asRecord, memo, k === 'fields' || k === 'columns' ? 'names' : 'plain');
    }
    out = r;
  }
  if (v !== null && typeof v === 'object') m.set(v, out);
  return out;
}

const TypeNames = new Set([
  'string',
  'number',
  'integer',
  'boolean',
  'symbol',
  'quantity',
  'bytes',
  'list',
  'record',
  'map',
  'union',
  'node',
  'ref',
  'column',
  'table',
  'any',
]);

/** Whether a value read as data is a param type's shape, nested ones included (what the type's own check reads). */
const Shapes = new WeakMap<object, boolean>();

/** `typeShape`, once an object (a type held at many places is read once). */
function typeShape(t: Value): boolean {
  if (!isRecord(t)) return false;
  let known = Shapes.get(t);
  if (known === undefined) Shapes.set(t, (known = typeShapeOnce(t)));
  return known;
}

function typeShapeOnce(t: Record<string, Value>): boolean {
  if (typeof t.type !== 'string' || !TypeNames.has(t.type)) return false;
  const list = (x: Value) => Array.isArray(x) && x.every((s) => typeof s === 'string');
  const opt = (k: string, f: (x: Value) => boolean) => t[k] === undefined || f(t[k]);
  const fields = (x: Value) => isRecord(x) && Object.values(x).every(typeShape);
  const num = (x: Value) => typeof x === 'number';
  const str = (x: Value) => typeof x === 'string';
  const common = opt('required', (x) => typeof x === 'boolean') && opt('doc', str);
  if (!common) return false;
  switch (t.type) {
    case 'string':
    case 'symbol':
      return opt('enum', list) && opt('pattern', str);
    case 'number':
    case 'integer':
      return opt('min', num) && opt('max', num) && opt('unit', str) && opt('infinite', (x) => typeof x === 'boolean');
    case 'quantity':
      return opt('unit', str);
    case 'bytes':
      return opt('max-length', num);
    case 'list':
      return typeShape(t.of) && opt('min-length', num) && opt('max-length', num);
    case 'map':
      return typeShape(t.of) && opt('max-keys', num);
    case 'record':
      return fields(t.fields);
    case 'union':
      return Array.isArray(t.of) && t.of.every(typeShape);
    case 'node':
      return str(t.language) && opt('kinds', list);
    case 'ref':
      return opt('kinds', list) && opt('in', str);
    case 'column':
      return (
        str(t.of) && opt('missing', (x) => typeof x === 'boolean') && opt('min-length', num) && opt('max-length', num)
      );
    case 'table':
      return fields(t.columns) && opt('key', str);
    default:
      return true;
  }
}

/** Docs filled where data leaves them out, so a parameter reads as a `ParamSpec`. */
function withDocs(t: Record<string, Value>, memo: WeakMap<object, Record<string, Value>>): Record<string, Value> {
  const known = memo.get(t);
  if (known) return known;
  const out: Record<string, Value> = { ...t, doc: typeof t.doc === 'string' ? t.doc : '' };
  memo.set(t, out);
  const fill = (x: Value) => (isRecord(x) ? withDocs(x as Record<string, Value>, memo) : x);
  if (isRecord(t.of)) out.of = fill(t.of);
  if (Array.isArray(t.of)) out.of = t.of.map(fill);
  for (const k of ['fields', 'columns'])
    if (isRecord(t[k])) {
      const f: Record<string, Value> = {};
      for (const [name, x] of Object.entries(t[k] as Record<string, Value>)) f[name] = fill(x);
      out[k] = f;
    }
  return out;
}

const sameValue = (v: Value) => v;

/**
 * A parameter declared as data, as a `ParamSpec` (its symbols their names, its docs optional), or undefined when its
 * shape is none: a record with a known `type` and that type's fields. With a record kind, a node of it is read as its
 * params' record at every record position (the type, a list's or map's `of`, a record's `fields`, a table's
 * `columns`, a union's members). Whether it is consistent (ranges, patterns, a default of its type) is
 * `checkLanguage`'s, run on it by validation.
 */
export function paramSpecOf(v: Value, d?: DefinitionsSpec): ParamSpec | undefined {
  const asRecord =
    d?.recordKind !== undefined ? (x: Value) => (isRecordNode(d, x) ? (x.params ?? NoFields) : x) : sameValue;
  const data = asData(v, asRecord, { type: new WeakMap(), names: new WeakMap(), plain: new WeakMap() });
  if (!typeShape(data)) return undefined;
  return withDocs(data as Record<string, Value>, new WeakMap()) as unknown as ParamSpec;
}

/** A def's parameters read as data (`keyRecord`): each by name, `undefined` where its shape is none. */
export function parametersOf(language: Language, def: Node): ReadonlyMap<string, ParamSpec | undefined> {
  const out = new Map<string, ParamSpec | undefined>();
  const d = language.definitions!;
  const r = recordAt(language, def, d.keys.parameters);
  if (r) for (const name of Object.keys(r)) if (r[name] !== undefined) out.set(name, paramSpecOf(r[name], d));
  return out;
}

const subset = (a: readonly string[] | undefined, b: readonly string[] | undefined) =>
  b === undefined || (a !== undefined && a.every((x) => b.includes(x)));
const within = (
  lo: number | undefined,
  hi: number | undefined,
  slotLo: number | undefined,
  slotHi: number | undefined,
) =>
  (slotLo === undefined || (lo !== undefined && lo >= slotLo)) &&
  (slotHi === undefined || (hi !== undefined && hi <= slotHi));

/** Whether every text an enum or pattern lets through, the slot's lets through. */
function textFits(
  p: { enum?: readonly string[]; pattern?: string },
  s: { enum?: readonly string[]; pattern?: string },
) {
  if (!subset(p.enum, s.enum)) return false;
  if (s.pattern === undefined || s.pattern === p.pattern) return true;
  if (!p.enum) return false;
  try {
    const re = new RegExp(s.pattern);
    return p.enum.every((e) => re.test(e));
  } catch {
    return false;
  }
}

/**
 * Whether every value of a parameter's type fits a slot's type (_spec/schema.md "Parameters inside a body"): a hole
 * of that parameter written there. Conservative: a slot's constraint the parameter's type does not carry (a range, an
 * enum, a pattern, kinds) does not fit. Atoms read as the slot reads them: a string where a symbol goes, and back.
 */
export function typeFits(p: ParamType, s: ParamType): boolean {
  if (s.type === 'any') return true;
  if (p.type === 'union') return p.of.length > 0 && p.of.every((m) => typeFits(m, s));
  if (s.type === 'union') return s.of.some((m) => typeFits(p, m));
  switch (p.type) {
    case 'any':
      return false;
    case 'string':
    case 'symbol':
      return (s.type === 'string' || s.type === 'symbol') && textFits(p, s);
    case 'number':
    case 'integer':
      if (s.type !== 'number' && s.type !== 'integer') return false;
      if (s.type === 'integer' && p.type !== 'integer') return false;
      if (s.unit !== p.unit) return false;
      return within(p.min, p.max, s.min, s.max) && (!p.infinite || !!s.infinite);
    case 'boolean':
      return s.type === 'boolean';
    case 'quantity':
      if (s.type === 'quantity') return s.unit === undefined || s.unit === p.unit;
      return (
        s.type === 'number' && s.unit !== undefined && s.unit === p.unit && s.min === undefined && s.max === undefined
      );
    case 'bytes':
      return s.type === 'bytes' && within(0, p['max-length'], 0, s['max-length']);
    case 'list':
      return (
        s.type === 'list' &&
        typeFits(p.of, s.of) &&
        within(p['min-length'] ?? 0, p['max-length'], s['min-length'], s['max-length'])
      );
    case 'map':
      return s.type === 'map' && typeFits(p.of, s.of) && within(0, p['max-keys'], 0, s['max-keys']);
    case 'record':
      return s.type === 'record' && fieldsFit(p.fields, s.fields);
    case 'node':
      return s.type === 'node' && s.language === p.language && subset(p.kinds, s.kinds);
    case 'ref':
      return s.type === 'ref' && s.in === p.in && subset(p.kinds, s.kinds);
    case 'column':
      return (
        s.type === 'column' &&
        s.of === p.of &&
        (!p.missing || !!s.missing) &&
        within(p['min-length'] ?? 0, p['max-length'], s['min-length'], s['max-length'])
      );
    case 'table':
      return s.type === 'table' && s.key === p.key && fieldsFit(p.columns, s.columns);
  }
}

/** Every field of `p` is one of `s`'s and fits it; every field `s` requires, `p` requires. */
function fieldsFit(p: Fields, s: Fields): boolean {
  for (const [k, f] of Object.entries(p)) {
    const g = own(s, k);
    if (!g || !typeFits(f, g)) return false;
  }
  for (const [k, g] of Object.entries(s)) if (g.required && !own(p, k)?.required) return false;
  return true;
}

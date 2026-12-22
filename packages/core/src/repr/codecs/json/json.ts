/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

// The JSON encoding of the tree (_spec/codecs.md "Codecs", JSON): the default interchange, readable by any tool. A node
// is `{ kind, id?, params?, custom?, children?, args?, remarks? }` (remarks by position, `type` not `kind`), a list an
// array, a record an object without `kind` (the keys `kind`, `__proto__` and `$…` are reserved); the atoms JSON lacks
// are tagged objects, `{ "$number": "NaN" }` (also `Infinity`, `-Infinity`, `-0`, and a whole number past 2^53 - 1, `1e+20`: its
// digits alone are a bigint, as in text) and `{ "$bigint": "123" }`, and the
// atom objects `{ "$sym": "a" }`, `{ "$q": [7.1, "uM"] }` (the number by the `$number` rule), `{ "$addr": "/a/b" }` and
// `{ "$bytes": "<base-64>" }`; a malformed one is `repr.tree.value.tag` (an address that does not parse, its
// `repr.tree.address.*` issue with the offset into it). A typed column in a declared column param (the encoder is given
// the language) is a plain array: a float column's NaN is `null`, its infinities and -0 tagged as above; a category's
// values are strings and `null` (missing); decoding gives it back plain, and normalization types it. Any other column
// is tagged, `{ "$column": "int32", "values": […] }` (a category:
// `{ "$column": "category", "dict": […], "codes": […] }`), and decodes typed with no language. Parsing is strict (a
// duplicate key is an issue, not last-wins) and reports every issue it finds, each with its path.

import { fromBase64, toBase64 } from '../../../util/base64.js';
import { isWholePastExact } from '../../tree/ids.js';
import { InexactJsonError, parseJsonExact } from './integers.js';
import { type Codec, CodecIssues, type DecodeOptions, type Decoded } from '../../codec/codec.js';
import { readRemarks, remarkToPlain } from '../../codec/remarks.js';
import type { Fields, Language, ParamType } from '../../schema/index.js';
import { placeType, plainAt } from '../../schema/normalize.js';
import { slotLanguage } from '../../schema/ops.js';
import { addressAtomOf } from '../../tree/address.js';
import {
  bytes,
  isAddressAtom,
  isAtomObject,
  isBytes,
  isQuantity,
  quantity,
  sym,
  UnitPattern,
} from '../../tree/values.js';
import {
  assertKeys,
  assertPrintable,
  CategoryColumn,
  type Column,
  type ColumnType,
  ColumnTypes,
  categoryFromCodes,
  columnItem,
  columnType,
  IdHint,
  IdPattern,
  type Issue,
  isColumn,
  isFloatType,
  isNode,
  isReservedKey,
  issueOf,
  KindHint,
  isOperatorKind,
  KindPattern,
  MaxDepth,
  type Node,
  own,
  parseAddress,
  type Remark,
  TreeIssues,
  type TreePath,
  toColumn,
  type Value,
  type ValueRecord,
} from '../../tree/index.js';

const NodeKeys = new Set(['kind', 'id', 'params', 'custom', 'children', 'args', 'remarks']);
const SpecialNumbers: Readonly<Record<string, number>> = {
  NaN: Number.NaN,
  Infinity: Number.POSITIVE_INFINITY,
  '-Infinity': Number.NEGATIVE_INFINITY,
  '-0': -0,
};

/** The number a `$number` tag names: a special one, or a whole number past 2^53 - 1 in its one spelling. */
function specialNumber(text: unknown): number | undefined {
  if (typeof text !== 'string') return undefined;
  if (Object.hasOwn(SpecialNumbers, text)) return SpecialNumbers[text];
  const v = Number(text);
  return isWholePastExact(v) && v.toExponential() === text ? v : undefined;
}

export interface JsonOptions {
  /** Indentation for people; compact by default. */
  readonly indent?: number;
  /**
   * The language whose declared column params are written as plain arrays, and whose declared plain `ref` params hold
   * an address atom as its text (a plain string); every other column and address atom is tagged
   * (`{ "$column": "int32", "values": […] }`, `{ "$addr": "/a" }`). Without one, every column and atom is tagged.
   */
  readonly language?: Language;
  /** The languages its slots name. */
  readonly languages?: (id: string) => Language | undefined;
}

/** The JSON-ready value of a node (for `JSON.stringify`). */
export function toJson(node: Node, options: JsonOptions = {}): unknown {
  const { language, languages } = options;
  // a use's override patch language (`<id>.override`) with no registration, as normalization resolves it
  const resolve = language ? (id: string) => slotLanguage(id, language, languages) : undefined;
  return nodeToJson(node, language, resolve);
}

/** The languages slots name, with a language; none without one (every column and address atom tagged). */
type Resolve = ((id: string) => Language | undefined) | undefined;

/**
 * A node in `lang` when its place says (a child its parent's, a slot's node the slot's language): each value written
 * with the type its place declares, so a column or an address atom is plain or tagged by its place, never by the
 * object (_spec/codecs.md "Codecs", Where a column is plain and where tagged).
 */
function nodeToJson(node: Node, lang: Language | undefined, resolve: Resolve): unknown {
  assertPrintable(node);
  const spec = lang ? own(lang.kinds, node.kind) : undefined;
  const out: Record<string, unknown> = { kind: node.kind };
  if (node.id !== undefined) out.id = node.id;
  if (node.params !== undefined) out.params = recordToJson(node.params, spec?.params, undefined, resolve);
  if (node.custom !== undefined) out.custom = recordToJson(node.custom, undefined, undefined, resolve);
  if (node.children !== undefined) out.children = node.children.map((c) => nodeToJson(c, lang, resolve));
  if (node.args?.length) {
    const types = spec?.data?.args ?? [];
    out.args = node.args.map((v, i) => valueToJson(v, types[Math.min(i, types.length - 1)], resolve));
  }
  // a remark's data has no language: its columns and atoms tagged
  if (node.remarks?.length)
    out.remarks = node.remarks.map((r) => remarkToPlain(r, (d) => recordToJson(d, undefined, undefined, undefined)));
  return out;
}

/** A record whose keys the place declares (`fields`), or whose every value is of one type (`of`), or untyped. */
function recordToJson(
  record: ValueRecord,
  fields: Fields | undefined,
  of: ParamType | undefined,
  resolve: Resolve,
): Record<string, unknown> {
  assertKeys(record);
  const out: Record<string, unknown> = {};
  // an `undefined` value is absent, as in the other printer and the hash
  for (const key of Object.keys(record))
    if (record[key] !== undefined) out[key] = valueToJson(record[key], fields ? own(fields, key) : of, resolve);
  return out;
}

function numberToJson(value: number): unknown {
  if (isWholePastExact(value)) return { $number: value.toExponential() };
  if (Number.isFinite(value) && !Object.is(value, -0)) return value;
  return { $number: Object.is(value, -0) ? '-0' : String(value) };
}

/** A bigint tagged, anything else as it is. */
const bigintToJson = (v: unknown) => (typeof v === 'bigint' ? { $bigint: v.toString() } : v);

/** A column's values: a float column's NaN `null` (_spec/codecs.md "Codecs", JSON), a category's strings and `null`. */
function columnValuesToJson(column: Column): unknown[] {
  if (column instanceof CategoryColumn) {
    const out: (string | null)[] = new Array(column.length);
    for (let i = 0; i < column.length; i++) out[i] = column.get(i);
    return out;
  }
  const out: unknown[] = new Array(column.length);
  if (column instanceof BigUint64Array) {
    for (let i = 0; i < column.length; i++) out[i] = bigintToJson(columnItem(column, i));
    return out;
  }
  if (!isFloatType(columnType(column)!)) {
    for (let i = 0; i < column.length; i++) out[i] = column[i];
    return out;
  }
  for (let i = 0; i < column.length; i++) {
    const v = column[i];
    out[i] = Number.isNaN(v) ? null : numberToJson(v);
  }
  return out;
}

/** A column outside a declared column param, tagged so that it decodes typed with no language. */
function taggedColumn(column: Column): unknown {
  if (column instanceof CategoryColumn)
    return { $column: 'category', dict: column.dict, codes: Array.from(column.codes) };
  return { $column: columnType(column), values: columnValuesToJson(column) };
}

function valueToJson(value: Value, type: ParamType | undefined, resolve: Resolve): unknown {
  if (typeof value === 'number') return numberToJson(value);
  const declared = !!type && !!resolve && plainAt(type, value, resolve);
  if (typeof value === 'bigint') return bigintToJson(value);
  if (value === null || typeof value !== 'object') return value;
  if (isAtomObject(value)) {
    if (isQuantity(value)) return { $q: [numberToJson(value.value), value.unit] };
    // in a declared ref place its text: normalization reads it back as the atom
    if (isAddressAtom(value)) return declared ? value.text : { $addr: value.text };
    if (isBytes(value)) return { $bytes: toBase64(value.data) };
    return { $sym: value.name };
  }
  if (isColumn(value)) return declared ? columnValuesToJson(value) : taggedColumn(value);
  const t = resolve ? placeType(type, value, resolve) : undefined;
  if (Array.isArray(value)) {
    const of = t?.type === 'list' ? t.of : undefined;
    return value.map((v) => valueToJson(v, of, resolve));
  }
  if (isNode(value)) return nodeToJson(value, t?.type === 'node' && resolve ? resolve(t.language) : undefined, resolve);
  const fields = t?.type === 'record' ? t.fields : t?.type === 'table' ? t.columns : undefined;
  return recordToJson(value as ValueRecord, fields, t?.type === 'map' ? t.of : undefined, resolve);
}

/** The tree as JSON text. */
export function printJson(node: Node, options: JsonOptions = {}): string {
  return JSON.stringify(toJson(node, options), null, options.indent);
}

/**
 * A tree from JSON text, strictly: a key given twice in an object is an issue; a byte order mark is skipped; digits past
 * 2^53 - 1 are a bigint, never rounded.
 */
export function parseJson(text: string): Decoded {
  const bom = text.charCodeAt(0) === 0xfeff ? 1 : 0;
  let value: unknown;
  try {
    value = parseJsonExact(bom ? text.slice(1) : text);
  } catch (e) {
    if (e instanceof InexactJsonError)
      return { issues: [issueOf(CodecIssues, 'repr.codec.json.long_integer', e.message)] };
    // nested past the reviver's stack, which is far past the tree's own bound
    if (e instanceof RangeError)
      return {
        issues: [
          issueOf(TreeIssues, 'repr.tree.depth_exceeded', `Nested deeper than ${MaxDepth} levels`, { path: [] }),
        ],
      };
    // the engine's message quotes the text: only its position is kept
    const offset = /position (\d+)/.exec(String(e))?.[1];
    return {
      issues: [
        issueOf(CodecIssues, 'repr.codec.json.syntax', 'Not JSON', {
          offset: offset !== undefined ? +offset + bom : undefined,
        }),
      ],
    };
  }
  // JSON.parse keeps the last of a duplicate key: a second scan finds them (valid JSON only, so it can be simple)
  const duplicates = duplicateKeys(text, bom);
  if (duplicates.length) return { issues: duplicates };
  return fromJson(value);
}

/** Every key given twice in one object of valid JSON text, with its offset and path. */
function duplicateKeys(text: string, start: number): Issue[] {
  const issues: Issue[] = [];
  type Frame = { readonly object: boolean; keys?: Set<string>; key: string | number };
  const stack: Frame[] = [];
  const path = () => stack.map((f) => f.key);
  for (let i = start; i < text.length; i++) {
    const c = text.charCodeAt(i);
    if (c === 0x22 /* " */) {
      const from = i;
      let escaped = false;
      for (i++; text.charCodeAt(i) !== 0x22; i++) {
        if (text.charCodeAt(i) === 0x5c /* \ */) {
          escaped = true;
          i++;
        }
      }
      const top = stack[stack.length - 1];
      if (!top?.object) continue;
      let j = i + 1;
      while (text.charCodeAt(j) <= 0x20) j++;
      if (text.charCodeAt(j) !== 0x3a /* : */) continue;
      const key = escaped ? (JSON.parse(text.slice(from, i + 1)) as string) : text.slice(from + 1, i);
      top.key = key;
      if (top.keys!.has(key))
        issues.push(
          issueOf(CodecIssues, 'repr.codec.json.duplicate_key', 'A key given twice', { offset: from, path: path() }),
        );
      top.keys!.add(key);
    } else if (c === 0x7b /* { */) stack.push({ object: true, keys: new Set(), key: '' });
    else if (c === 0x5b /* [ */) stack.push({ object: false, key: 0 });
    else if (c === 0x7d || c === 0x5d) stack.pop();
    else if (c === 0x2c /* , */) {
      const top = stack[stack.length - 1];
      if (top && !top.object) top.key = (top.key as number) + 1;
    }
  }
  return issues;
}

/** A tree from a JSON value (as `JSON.parse` gives it; a bigint, as `parseJsonExact` does, stays one), strictly. */
export function fromJson(value: unknown): Decoded {
  const issues: Issue[] = [];
  const node = decodeNode(value, [], issues, 1);
  return issues.length ? { issues } : { node, issues };
}

type Code = keyof typeof TreeIssues.codes;
function report(issues: Issue[], code: Code, path: TreePath, message: string, hint?: string) {
  issues.push(issueOf(TreeIssues, code, message, { path, hint }));
}

const isObject = (v: unknown): v is Record<string, unknown> => typeof v === 'object' && v !== null && !Array.isArray(v);

/** Depth counts nodes, lists and records, as the S-expression reader's brackets (MaxDepth). */
function tooDeep(depth: number, path: TreePath, issues: Issue[]) {
  if (depth <= MaxDepth) return false;
  if (!issues.some((i) => i.code === 'repr.tree.depth_exceeded'))
    report(issues, 'repr.tree.depth_exceeded', path, `Nested deeper than ${MaxDepth} levels`);
  return true;
}

function decodeNode(value: unknown, path: TreePath, issues: Issue[], depth: number): Node {
  if (tooDeep(depth, path, issues)) return { kind: '' };
  if (!isObject(value) || typeof value.kind !== 'string') {
    report(issues, 'repr.tree.node.shape', path, 'A node must be an object with a string `kind`');
    return { kind: '' };
  }
  const { kind, id, params, custom, children, args, remarks } = value;
  for (const key of Object.keys(value)) {
    if (!NodeKeys.has(key))
      report(
        issues,
        'repr.tree.node.shape',
        [...path, key],
        'Not a node key',
        'kind, id, params, custom, children, args, remarks',
      );
  }
  const word = KindPattern.test(kind);
  // an operator node is a data form by its kind, with `args` or without: no id, no children (one issue, this one)
  const misfit = !word && isOperatorKind(kind) && (id !== undefined || children !== undefined);
  if (!word && !isOperatorKind(kind)) report(issues, 'repr.tree.node.kind', [...path, 'kind'], 'Not a kind', KindHint);
  else if (misfit)
    report(
      issues,
      'repr.tree.node.shape',
      [...path, id !== undefined ? 'id' : 'children'],
      'An operator node has no id and no children',
      'an operator form holds args and params only',
    );
  const node: {
    kind: string;
    id?: string;
    params?: ValueRecord;
    custom?: ValueRecord;
    children?: Node[];
    args?: Value[];
    remarks?: Remark[];
  } = { kind };
  if (id !== undefined) {
    if (typeof id !== 'string' || !IdPattern.test(id))
      report(issues, 'repr.tree.node.id', [...path, 'id'], 'Not an id', IdHint);
    else node.id = id;
  }
  for (const [key, v] of [
    ['params', params],
    ['custom', custom],
  ] as const) {
    if (v === undefined) continue;
    if (!isObject(v) || Object.hasOwn(v, 'kind'))
      report(
        issues,
        'repr.tree.node.shape',
        [...path, key],
        `\`${key}\` must be a record (an object without \`kind\`)`,
      );
    else node[key] = decodeRecord(v, [...path, key], issues, depth);
  }
  if (children !== undefined) {
    if (!Array.isArray(children))
      report(issues, 'repr.tree.node.shape', [...path, 'children'], '`children` must be a list of nodes');
    else node.children = children.map((c, i) => decodeNode(c, [...path, 'children', i], issues, depth + 1));
  }
  if (args !== undefined) {
    if (!Array.isArray(args) || (!misfit && (node.id !== undefined || node.children !== undefined)))
      report(
        issues,
        'repr.tree.node.shape',
        [...path, 'args'],
        '`args` must be a list of values, on a node without id or children',
      );
    else if (args.length) node.args = args.map((a, i) => decodeValue(a, [...path, 'args', i], issues, depth + 1));
  }
  if (remarks !== undefined) {
    const read = readRemarks(remarks, [...path, 'remarks'], issues, (d, at) => decodeRecord(d, at, issues, depth + 1));
    if (read?.length) node.remarks = read;
  }
  return node;
}

function decodeRecord(value: Record<string, unknown>, path: TreePath, issues: Issue[], depth: number): ValueRecord {
  const out: Record<string, Value> = {};
  for (const key of Object.keys(value)) {
    if (isReservedKey(key))
      report(issues, 'repr.tree.value.reserved_key', [...path, key], 'A reserved key', 'kind, __proto__, $…');
    else out[key] = decodeValue(value[key], [...path, key], issues, depth);
  }
  return out;
}

function decodeValue(value: unknown, path: TreePath, issues: Issue[], depth: number): Value {
  switch (typeof value) {
    case 'string':
    case 'number':
    case 'bigint':
    case 'boolean':
      return value;
  }
  if (value === null) return null;
  if ((Array.isArray(value) || isObject(value)) && tooDeep(depth + 1, path, issues)) return null;
  if (Array.isArray(value)) return value.map((v, i) => decodeValue(v, [...path, i], issues, depth + 1));
  if (isObject(value)) {
    if (Object.hasOwn(value, 'kind')) return decodeNode(value, path, issues, depth + 1);
    const keys = Object.keys(value);
    if (keys.length === 1 && (keys[0] === '$number' || keys[0] === '$bigint'))
      return decodeTag(keys[0], value, path, issues);
    if (keys.length === 1 && Object.hasOwn(AtomTags, keys[0])) return decodeAtom(keys[0], value[keys[0]], path, issues);
    if (Object.hasOwn(value, '$column')) return decodeColumn(value, path, issues);
    return decodeRecord(value, path, issues, depth + 1);
  }
  report(issues, 'repr.tree.value.shape', path, 'Not a value');
  return null;
}

/** The bigint a `$bigint` tag holds. */
const bigintOf = (text: unknown): bigint | undefined =>
  typeof text === 'string' && /^-?(0|[1-9][0-9]*)$/.test(text) ? BigInt(text) : undefined;

function decodeTag(tag: '$number' | '$bigint', value: Record<string, unknown>, path: TreePath, issues: Issue[]): Value {
  const payload = value[tag];
  const special = tag === '$number' ? specialNumber(payload) : undefined;
  if (special !== undefined) return special;
  const big = tag === '$bigint' ? bigintOf(payload) : undefined;
  if (big !== undefined) return big;
  const hint =
    tag === '$number'
      ? 'NaN, Infinity, -Infinity, -0 or a whole number past 2^53 - 1 as 1e+20'
      : 'an integer in decimal, as a string';
  report(issues, 'repr.tree.value.tag', path, 'A malformed tagged atom', hint);
  return null;
}

const AtomTags: Readonly<Record<string, string>> = {
  $sym: 'a name, as a string',
  $q: '[number, unit]',
  $addr: 'an address, as a string',
  $bytes: 'base-64, as a string',
};

/** An atom object, `{ "$sym": "a" }`, `{ "$q": [7.1, "uM"] }`, `{ "$addr": "/a/b" }`, `{ "$bytes": "AQI=" }`. */
function decodeAtom(tag: string, payload: unknown, path: TreePath, issues: Issue[]): Value {
  if (tag === '$sym' && typeof payload === 'string') return sym(payload);
  if (tag === '$q' && Array.isArray(payload) && payload.length === 2) {
    const [v, unit] = payload;
    const value =
      typeof v === 'number' || typeof v === 'bigint'
        ? Number(v)
        : isObject(v) && Object.keys(v).length === 1
          ? specialNumber(v.$number)
          : undefined;
    if (typeof value === 'number' && typeof unit === 'string' && UnitPattern.test(unit)) return quantity(value, unit);
  }
  if (tag === '$addr' && typeof payload === 'string') {
    // relative text too: its holder resolves it
    const { pattern, issues: why } = parseAddress(payload, { relative: true });
    if (pattern) return addressAtomOf(pattern);
    for (const i of why) issues.push({ ...i, path: [...path, tag] });
    return null;
  }
  if (tag === '$bytes' && typeof payload === 'string') {
    const data = fromBase64(payload);
    if (data) return bytes(data);
  }
  report(issues, 'repr.tree.value.tag', path, 'A malformed tagged atom', AtomTags[tag]);
  return null;
}

/**
 * A tagged column, `{ "$column": type, "values": […] }` or `{ "$column": "category", "dict": […], "codes": […] }`,
 * typed here; one that does not read is `repr.tree.value.tag`.
 */
function decodeColumn(value: Record<string, unknown>, path: TreePath, issues: Issue[]): Value {
  const type = value.$column;
  const keys = Object.keys(value).sort().join(',');
  let column: Column | undefined;
  if (type === 'category') {
    const { dict, codes } = value;
    const fits =
      keys === '$column,codes,dict' &&
      Array.isArray(dict) &&
      dict.every((d) => typeof d === 'string') &&
      Array.isArray(codes) &&
      codes.every((c) => Number.isInteger(c) && c >= -1 && c < dict.length);
    if (fits) column = categoryFromCodes(dict as string[], codes as number[]);
  } else if (typeof type === 'string' && ColumnTypes.includes(type as ColumnType) && keys === '$column,values') {
    const values = value.values;
    const numbers = Array.isArray(values)
      ? values.map((v) =>
          isObject(v) && Object.keys(v).length === 1 ? (specialNumber(v.$number) ?? bigintOf(v.$bigint) ?? v) : v,
        )
      : undefined;
    column = toColumn(type as ColumnType, numbers);
  }
  if (column) return column;
  report(issues, 'repr.tree.value.tag', path, 'A malformed tagged column', '{ "$column": type, "values": […] }');
  return null;
}

/** The JSON codec: compact text (`indent` for people); `language` writes its declared columns as plain arrays. */
export function jsonCodec(options: JsonOptions = {}): Codec<string> {
  return {
    id: 'json',
    output: 'text',
    typedColumns: true,
    elides: false,
    encode: (node) => printJson(node, options),
    decode: (text: string, _options?: DecodeOptions) => parseJson(text),
  };
}

export const JsonCodec = jsonCodec();

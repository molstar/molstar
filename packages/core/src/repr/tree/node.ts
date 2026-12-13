/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

// The node (_spec/README.md "The tree"): the one recursive form every language on `repr` is spelled in. A node is a
// `kind`, an optional local `id`, named `params`, extension data in `custom` and ordered `children`. A param value is
// an atom, a list, a record, a node (a slot: how a language embeds another) or a typed column. A *data form* (a query,
// a theme expression) holds positional values in `args` instead of an id and children; which kinds are data forms is
// the language's declaration (schema `KindSpec.data`), passed to the readers that need it.

import { type Column, isColumn } from './column.js';
import { type AddressAtom, AtomBrand, type Bytes, isAtomObject, type Quantity, type Sym } from './values.js';

/**
 * Lossless atoms: float64 numbers including -0, NaN and the infinities, and bigints; and the four atom objects
 * (values.ts): a symbol, a quantity, an address and bytes. A `Uint8Array` is a column, never bytes.
 */
export type Atom = string | number | bigint | boolean | null | Sym | Quantity | AddressAtom | Bytes;

export type Value = Atom | Column | readonly Value[] | ValueRecord | Node;

/** A record: named values, no `kind` (an object with a `kind` is a node), no key starting with `$`. */
export interface ValueRecord {
  readonly [key: string]: Value;
}

export type Params = Readonly<Record<string, Value>>;

export interface Node {
  readonly kind: string;
  /** Local: unique among its siblings (IdPattern); the node's address is the path of ids from the root. */
  readonly id?: string;
  readonly params?: Params;
  /** Extension data: kept, hashed and encoded with the node, never validated against its kind. */
  readonly custom?: Params;
  readonly children?: readonly Node[];
  /** A data form's positional values, in order; a node with `args` has no id and no children. */
  readonly args?: readonly Value[];
  /**
   * Comments and a tool's data (_spec/README.md "The tree", Remarks): kept by every spelling and op, outside the
   * meaning hash (`hashNode`) and inside the remark hash (`hashRemarks`); never validated, never normalized.
   */
  readonly remarks?: readonly Remark[];
}

/** A comment or a tool's data on a node, at an anchor. */
export interface Remark {
  /** A word, as a kind is: `comment` is the text spellings' `;`; any other is a tool's (`editor`, `ext:layout`). */
  readonly type: string;
  /** A comment's text, lines joined by `\n`. */
  readonly text?: string;
  /** A tool's data: any value, kept, never validated (an address atom here is data, never a ref). */
  readonly data?: ValueRecord;
  readonly at: RemarkAnchor;
}

/**
 * Where a remark sits: before the node's own form (`head`), after its last item (`tail`), before a param or a custom
 * key (`{ key, where? }`, params by default) or before a data form's positional value (`{ arg }`). An anchor stays as
 * written: one whose key is unset or whose arg is gone is printed at the tail.
 */
export type RemarkAnchor =
  | 'head'
  | 'tail'
  | { readonly key: string; readonly where?: 'params' | 'custom' }
  | { readonly arg: number };

/** The remark type `comment`: the text spellings' `;` lines. */
export const CommentRemark = 'comment';

/**
 * A kind is a word, optionally in a namespace (`ext:track`, `org.project:track`), so it is a symbol in the S-expression
 * spelling. The namespace, one word or a dotted path of words, is where a kind comes from; the word after its one `:`
 * is what it is (no `.`: `a.b:c.d` would read two ways). Namespaces compare whole: a language's own kinds have none or
 * its id, any other is foreign (`kindNamespace`).
 */
export const KindPattern = /^(?:[a-z][a-z0-9_-]*(?:\.[a-z][a-z0-9_-]*)*:)?[a-z][a-z0-9_-]*$/;
export const KindHint =
  'a lowercase letter, then a-z, 0-9, _ or -; an extension kind after its namespace (such words joined by .) and `:`';

/** The namespace of a kind (`ext` of `ext:track`, `a.b` of `a.b:c`), or undefined. */
export function kindNamespace(kind: string): string | undefined {
  const i = kind.indexOf(':');
  return i < 0 ? undefined : kind.slice(0, i);
}

/**
 * The operator kinds (_spec/README.md "The tree"): comparisons, arithmetic, an arrow and a mark, a closed list (no
 * language adds to it), so every reader and printer knows it with no language. What each means is the language's that
 * reads it. A node whose kind is one is a data form (`args` and params; no id, no children), in a tree as inside an
 * address; an operator has no namespace.
 */
export const OperatorKinds: ReadonlySet<string> = new Set([
  '=',
  '!=',
  '<',
  '<=',
  '>',
  '>=',
  '+',
  '-',
  '*',
  '/',
  '->',
  '?',
]);

/** Whether a kind is an operator (`OperatorKinds`). */
export function isOperatorKind(kind: string): boolean {
  return OperatorKinds.has(kind);
}

/**
 * An id is local: unique among its siblings, and a node's address is the path of ids from the root (address.ts). So an
 * id is one address segment: letters, digits, `_`, `.`, `+`, `-`, opening with a letter, a digit or `_` (no separator,
 * no empty segment, nothing an address would have to quote).
 */
export const IdPattern = /^[\p{L}\p{N}_][\p{L}\p{N}_.+-]*$/u;
export const IdHint = 'a letter, digit or _, then letters, digits, _, ., + or -';

/**
 * Keys no param or record may have: `kind` (an object with a `kind` is a node), `$…` (the encodings' tagged atoms
 * and reserved spellings) and `__proto__` (an object's prototype in JavaScript, never an own key once assigned).
 */
export function isReservedKey(key: string): boolean {
  return key === 'kind' || key === '__proto__' || key.startsWith('$');
}

/** How deep a tree the readers build: nodes, lists and records each count one level (repr.tree.depth_exceeded). */
export const MaxDepth = 512;

/** `record[key]` when `key` is its own (never a prototype's: `toString`, `constructor`). */
export function own<T>(record: Readonly<Record<string, T>>, key: string): T | undefined {
  return Object.hasOwn(record, key) ? record[key] : undefined;
}

/** Printing a tree no reader would give back is a programmer error: this throws. */
export function assertPrintable(node: Node): void {
  if (!KindPattern.test(node.kind) && !isOperatorKind(node.kind))
    throw new Error('A node kind is not a word or an operator');
  if (node.id !== undefined && !IdPattern.test(node.id)) throw new Error('A node id is not an id');
  if (node.params) assertKeys(node.params);
  if (node.custom) assertKeys(node.custom);
  if ((node.args !== undefined || isOperatorKind(node.kind)) && (node.id !== undefined || node.children !== undefined))
    throw new Error('A data form (a node with args, or of an operator kind) has no id and no children');
  if (node.remarks !== undefined) {
    if (!Array.isArray(node.remarks)) throw new Error("A node's remarks are a list");
    for (const r of node.remarks) {
      const why = remarkMisfit(r);
      if (why) throw new Error(`A remark is malformed: ${why}`);
    }
  }
}

/** Why a value is not a remark (its shape: a type word, a string text, a record of data, an anchor), or undefined. */
export function remarkMisfit(r: unknown): string | undefined {
  if (!isPlainObject(r) || 'kind' in r) return 'not an object';
  const { type, text, data, at } = r as Partial<Remark>;
  for (const key of Object.keys(r)) if (!RemarkKeys.has(key)) return `${key} is no remark key`;
  if (typeof type !== 'string' || !KindPattern.test(type)) return 'its type is not a word';
  if (text !== undefined && typeof text !== 'string') return 'its text is not a string';
  if (data !== undefined) {
    if (!isRecord(data)) return 'its data is not a record';
    if (Object.keys(data).some(isReservedKey)) return 'its data has a reserved key';
  }
  return anchorMisfit(at);
}

const RemarkKeys = new Set(['type', 'text', 'data', 'at']);

/** An anchor in its one spelling: its own fields only, `where` only when `custom` (`params` is the default). */
export function anchorOf(at: RemarkAnchor): RemarkAnchor {
  if (typeof at === 'string') return at;
  if ('arg' in at) return { arg: at.arg };
  return at.where === 'custom' ? { key: at.key, where: 'custom' } : { key: at.key };
}

/** Why a value is not a remark's anchor, or undefined. */
export function anchorMisfit(at: unknown): string | undefined {
  if (at === 'head' || at === 'tail') return undefined;
  if (typeof at !== 'object' || at === null || Array.isArray(at)) return 'its anchor is head, tail, {key} or {arg}';
  const keys = Object.keys(at);
  const a = at as { key?: unknown; where?: unknown; arg?: unknown };
  if (keys.length === 1 && keys[0] === 'arg')
    return Number.isInteger(a.arg) && (a.arg as number) >= 0 ? undefined : 'an {arg} anchor is an index';
  const where = a.where;
  if (
    typeof a.key === 'string' &&
    keys.every((k) => k === 'key' || k === 'where') &&
    (where === undefined || where === 'params' || where === 'custom')
  )
    return undefined;
  return 'its anchor is head, tail, {key, where?} or {arg}';
}

export function assertKeys(record: ValueRecord): void {
  for (const key of Object.keys(record)) if (isReservedKey(key)) throw new Error('A param or record key is reserved');
}

/** Whether a value is an object that is neither a list, an atom object nor a column (a node or a record). */
function isPlainObject(value: unknown): value is object {
  // the atom objects first (_spec/README.md "Values"): one of them is never a record
  if (typeof value !== 'object' || value === null || Array.isArray(value) || isAtomObject(value) || isColumn(value))
    return false;
  // an atom object of another copy of values.ts (another bundle, another realm) carries the brand but is none of ours:
  // read as a record it would hash and encode as its fields, so it is refused loudly
  if (AtomBrand in value)
    throw new Error('An atom object of another copy of @molstar/core: trees cross through a codec');
  return true;
}

export function isNode(value: unknown): value is Node {
  return isPlainObject(value) && typeof (value as Node).kind === 'string';
}

export function isRecord(value: unknown): value is ValueRecord {
  return isPlainObject(value) && !('kind' in value);
}

/** Depth-first, parents before children; `visit` returning `false` skips the node's children. */
export function visitTree(root: Node, visit: (node: Node, parent: Node | undefined) => boolean | undefined) {
  const go = (node: Node, parent: Node | undefined) => {
    if (visit(node, parent) === false || !node.children) return;
    for (const child of node.children) go(child, node);
  };
  go(root, undefined);
}

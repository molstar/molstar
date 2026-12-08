/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

// The structural hash and equality (_spec/README.md "Identity"): a node's hash covers its kind, id, params, custom
// data and its children's hashes, over a canonical text (record keys sorted, every atom kind told apart), so it is
// stable across key order and across encodings: hashes are over the tree, never over an encoding. A typed column
// enters as its own hash (its element type and bytes, column.ts), computed once per column. Cached per immutable node,
// so an unchanged subtree costs nothing to hash again (Merkle). The hash is @molstar/core's MurmurHash3 x86 128-bit
// over the text's UTF-8 bytes. The four atom objects (values.ts) have a prefix each. Absent `params`, `custom` and `children` hash as empty ones (absent or empty `args` as
// nothing): `{ kind }` and `{ kind, params: {} }` are the same node. Remarks are outside it: the remark hash, computed
// in the same walk and cached beside it, covers them; a revision is named by both (`revisionOf`).

import { murmurHash3_128, murmurHash3_128_fromBytes } from '../../data/util/hash-functions.js';
import { type Column, columnsEqual, columnType, hashColumn, isColumn } from './column.js';
import { isNode, type Node, type Remark, type RemarkAnchor, type Value, type ValueRecord } from './node.js';
import {
  type AddressAtom,
  type Bytes,
  isAddressAtom,
  isAtomObject,
  isBytes,
  isQuantity,
  isSym,
  type Quantity,
  type Sym,
} from './values.js';

const Seed = 0x6d65736f; // pinned: a stored hash depends on it (the pinned test)
const Cache = new WeakMap<Node, string>();
/** The remark hash of a hashed node that has remarks in its subtree; a node hashed and absent here has none. */
const RemarkCache = new WeakMap<Node, string>();

/**
 * The meaning hash: 32 hex digits; equal for equal trees, whatever the order of record keys; remarks skipped
 * everywhere (a slot's node included), so a tree hashes the same with or without them.
 */
export function hashNode(node: Node): string {
  let hash = Cache.get(node);
  if (hash === undefined) {
    // the walk's state is the module's, saved around the recursion: no allocation a node
    const n = walkN;
    const sub = walkSub;
    walkN = 0;
    walkSub = undefined;
    let found: string[] | undefined;
    try {
      hash = murmurHash3_128(canonicalNode(node), Seed);
      found = walkSub as string[] | undefined; // set by the walk (nodeRef)
    } finally {
      walkN = n;
      walkSub = sub;
    }
    Cache.set(node, hash);
    const remarks = node.remarks?.length ? canonicalRemarks(node.remarks) : '';
    if (remarks || found) RemarkCache.set(node, murmurHash3_128(`${remarks}|${found?.join(',') ?? ''}`, Seed));
  }
  return hash;
}

/**
 * The remark hash (the same function and seed): over the node's remarks (type, text, data, anchor, in order) and the
 * remark hashes of its children and of the nodes in its values, each at its place in the walk; `''` for a subtree
 * with none. Computed in `hashNode`'s walk and cached with it.
 */
export function hashRemarks(node: Node): string {
  hashNode(node);
  return RemarkCache.get(node) ?? '';
}

/**
 * A revision's name: the meaning hash when the tree has no remarks, else `<meaning>+<remarks>`. A patch's `base` and
 * `result` are revisions in this sense, so a remark-only patch is not already applied.
 */
export function revisionOf(root: Node): string {
  const hash = hashNode(root);
  const remarks = RemarkCache.get(root);
  return remarks ? `${hash}+${remarks}` : hash;
}

/**
 * Whether two trees, or two values, are the same revision: equal by meaning (`nodesEqual`, `valuesEqual`) and by
 * their remarks, the nodes' inside the values included. What decides "no change" compares so (a remark-only change is
 * a change).
 */
export function sameRevision(a: Value | undefined, b: Value | undefined): boolean {
  // `Object.is`, as `valuesEqual`: `0` is not `-0`
  if (Object.is(a, b)) return true;
  if (isNode(a) && isNode(b)) return hashNode(a) === hashNode(b) && RemarkCache.get(a) === RemarkCache.get(b);
  return valuesEqual(a, b) && valueRemarks(a) === valueRemarks(b);
}

/** Whether two remark lists are equal (type, text, data and anchor, in order); absent is empty. */
export function remarksEqual(a: readonly Remark[] | undefined, b: readonly Remark[] | undefined): boolean {
  if (a === b) return true;
  if (!a?.length || !b?.length) return !a?.length && !b?.length;
  return canonicalRemarks(a) === canonicalRemarks(b);
}

/** The remark hashes of the nodes in a value, by their place in a walk (records by sorted keys); `''` for none. */
export function valueRemarks(v: Value | undefined): string {
  let n = 0;
  let sub = '';
  const go = (x: Value) => {
    if (typeof x !== 'object' || x === null || isAtomObject(x) || isColumn(x)) return;
    if (Array.isArray(x)) for (const y of x) go(y);
    else if (isNode(x)) {
      n++;
      const remarks = hashRemarks(x);
      if (remarks) sub += `${n}:${remarks},`;
    } else {
      const r = x as ValueRecord;
      for (const k of Object.keys(r).sort()) if (r[k] !== undefined) go(r[k]);
    }
  };
  if (v !== undefined) go(v);
  return sub;
}

/**
 * What the walk of the node being hashed gathers of its sub-nodes' remarks (children and the nodes in its values): how
 * many sub-nodes so far, and the remark hashes by place. Saved and restored around each node's walk.
 */
let walkN = 0;
let walkSub: string[] | undefined;

/** A sub-node's meaning hash, its remark hash gathered at its place. */
function nodeRef(node: Node): string {
  const hash = hashNode(node);
  const remarks = RemarkCache.get(node);
  walkN++;
  if (remarks) (walkSub ??= []).push(`${walkN}:${remarks}`);
  return hash;
}

function canonicalAnchor(at: RemarkAnchor): string {
  if (at === 'head') return 'h';
  if (at === 'tail') return 't';
  if ('arg' in at) return `a${at.arg}`;
  return `${at.where === 'custom' ? 'c' : 'k'}${JSON.stringify(at.key)}`;
}

/**
 * A remark list's text: each remark's type, text (`_` absent), data (`_` absent) and anchor, grouped by anchor (in
 * the anchors' text order), each group in its order: the order among remarks with one anchor is kept, and the order
 * across anchors is where the spellings place them, not data (a text spelling prints them by anchor).
 */
function canonicalRemarks(remarks: readonly Remark[]): string {
  // a remark's data is walked apart (its own walk, the node's restored after): a node in it counts by both its hashes,
  // never into the node's walk, whatever was hashed before
  const n = walkN;
  const sub = walkSub;
  const items: [string, string][] = [];
  try {
    for (const r of remarks) {
      let text = `${JSON.stringify(r.type)}${r.text === undefined ? '_' : JSON.stringify(r.text)}`;
      if (r.data === undefined) text += '_';
      else {
        walkN = 0;
        walkSub = undefined;
        text += canonicalRecord(r.data);
        const inner = walkSub as string[] | undefined; // set by the walk (nodeRef)
        if (inner) text += `|${inner.join(',')}|`;
      }
      items.push([canonicalAnchor(r.at), text]);
    }
  } finally {
    walkN = n;
    walkSub = sub;
  }
  // a stable sort: one anchor's remarks stay in order
  items.sort((x, y) => (x[0] < y[0] ? -1 : x[0] > y[0] ? 1 : 0));
  let s = '[';
  for (const [at, text] of items) s += `(${text}${at})`;
  return `${s}]`;
}

/** A content hash of bytes (32 hex digits; the same function and seed as `hashNode`). */
export function hashBytes(bytes: Uint8Array): string {
  return murmurHash3_128_fromBytes(bytes, Seed);
}

/** Whether two trees are equal: by their hashes (cached, so a second comparison of the same nodes is free). */
export function nodesEqual(a: Node, b: Node): boolean {
  return a === b || hashNode(a) === hashNode(b);
}

/**
 * Whether two values are equal: atoms by `Object.is` (`0` is not `-0`, NaN is NaN, `1` is not `1n`), the atom objects
 * by their content (a symbol by identity, being interned; never equal to a string), columns by element type and bytes,
 * lists item by item, records key by key (order aside, `undefined` absent), nodes by hash.
 */
export function valuesEqual(a: Value | undefined, b: Value | undefined): boolean {
  if (Object.is(a, b)) return true;
  if (typeof a !== 'object' || typeof b !== 'object' || a === null || b === null) return false;
  if (isAtomObject(a) || isAtomObject(b)) return atomObjectsEqual(a, b);
  if (isColumn(a) || isColumn(b)) return isColumn(a) && isColumn(b) && columnsEqual(a, b);
  if (Array.isArray(a) || Array.isArray(b)) {
    if (!Array.isArray(a) || !Array.isArray(b) || a.length !== b.length) return false;
    for (let i = 0; i < a.length; i++) if (!valuesEqual(a[i], b[i])) return false;
    return true;
  }
  if (isNode(a) || isNode(b)) return isNode(a) && isNode(b) && nodesEqual(a, b);
  const ra = a as ValueRecord;
  const rb = b as ValueRecord;
  const ka = Object.keys(ra).filter((k) => ra[k] !== undefined);
  if (ka.length !== Object.keys(rb).filter((k) => rb[k] !== undefined).length) return false;
  for (const k of ka) if (!Object.hasOwn(rb, k) || !valuesEqual(ra[k], rb[k])) return false;
  return true;
}

/** Two values one of which is an atom object: the same class and content (a symbol is interned: identity). */
function atomObjectsEqual(a: object, b: object): boolean {
  if (isQuantity(a)) return isQuantity(b) && Object.is(a.value, b.value) && a.unit === b.unit;
  if (isAddressAtom(a)) return isAddressAtom(b) && a.text === b.text;
  if (isBytes(a)) return isBytes(b) && bytesEqual(a.data, b.data);
  return false; // two symbols equal are the same object
}

function bytesEqual(a: Uint8Array, b: Uint8Array): boolean {
  if (a.length !== b.length) return false;
  for (let i = 0; i < a.length; i++) if (a[i] !== b[i]) return false;
  return true;
}

/**
 * The node's canonical text, with its child nodes (in children and in params) as their hashes; their remark hashes
 * gathered by place (`walkSub`).
 */
function canonicalNode(node: Node): string {
  const out = ['(', JSON.stringify(node.kind), node.id === undefined ? '_' : JSON.stringify(node.id)];
  out.push(node.params ? canonicalRecord(node.params) : '{}', '[');
  if (node.children) for (const child of node.children) out.push(nodeRef(child), ',');
  out.push(']');
  // a data form's args after its children, only when present: every other node's text is unchanged
  if (node.args?.length) out.push(canonicalValue(node.args));
  // custom data last, only when present: a tree without it hashes as it did before custom data existed
  if (node.custom && Object.keys(node.custom).some((k) => node.custom![k] !== undefined))
    out.push('$', canonicalRecord(node.custom));
  out.push(')');
  return out.join('');
}

function canonicalRecord(record: ValueRecord): string {
  // an `undefined` value is absent, as in the printers
  const keys = Object.keys(record)
    .filter((k) => record[k] !== undefined)
    .sort();
  let s = '{';
  for (const key of keys) s += `${JSON.stringify(key)}:${canonicalValue(record[key])},`;
  return `${s}}`;
}

/**
 * A bytes atom's hash, once per object: the tree owns a `Bytes`' data as it owns a column (`bytes()` takes it, no copy)
 * and never mutates it after, so the cached hash stays the data's. A caller that changes the array it gave breaks that.
 */
const BytesHashes = new WeakMap<Bytes, string>();

/**
 * An atom object's text, a prefix each that no other value's text opens with (`"`, a digit, `-`, `N`, `I`, `t`, `f`,
 * `n`, `%`, `[`, `#`, `{`): `y"name"`, `q<number>"<unit>"` (the number as a bare number's), `@"<text>"`,
 * `b<hash of the bytes>`. A tree without them keeps its hash.
 */
function canonicalAtom(value: Sym | Quantity | AddressAtom | Bytes): string {
  if (isSym(value)) return `y${JSON.stringify(value.name)}`;
  if (isQuantity(value)) return `q${canonicalNumber(value.value)}${JSON.stringify(value.unit)}`;
  if (isAddressAtom(value)) return `@${JSON.stringify(value.text)}`;
  let hash = BytesHashes.get(value);
  if (hash === undefined) BytesHashes.set(value, (hash = hashBytes(value.data)));
  return `b${hash}`;
}

/** A number's text: bare, String() spelling NaN and the infinities, -0 its own. */
const canonicalNumber = (value: number) => (Object.is(value, -0) ? '-0' : String(value));

function canonicalValue(value: Value): string {
  switch (typeof value) {
    case 'string':
      return JSON.stringify(value);
    case 'number':
      return canonicalNumber(value);
    case 'bigint':
      return `${value}n`;
    case 'boolean':
      return value ? 't' : 'f';
  }
  if (value === null) return 'n';
  if (isAtomObject(value)) return canonicalAtom(value);
  if (isColumn(value)) return `%${columnType(value)}:${hashColumn(value as Column)}`;
  if (Array.isArray(value)) return `[${value.map(canonicalValue).join(',')}]`;
  if (isNode(value)) return `#${nodeRef(value)}`;
  return canonicalRecord(value as ValueRecord);
}

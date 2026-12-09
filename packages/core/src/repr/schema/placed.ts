/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

// The values a written or derived tree places (_spec/definitions.md "Expansion", Bounded), by object: what the instance
// skeleton counts against `maxNodes` and expansion counts over the derived tree. With a record kind, a record-kind node
// at a key of definitions counts as the record it is read as (_spec/schema.md "Definitions", Record kinds), so the two
// spellings place alike. Internal: no entry exports it.

import { isColumn, isNode, isRecord, type Node, type Value, type ValueRecord } from '../tree/index.js';
import { isAtomObject } from '../tree/values.js';
import { bodyOf, isRecordNode, keyRecord, type RecordReading } from './definitions.js';

/** The values a list, record or node places, by object; with a record reading, apart (a body root apart again). */
const Sizes = new WeakMap<object, number>();
interface ReadSizes {
  readonly sizes: WeakMap<object, number>;
  readonly roots: WeakMap<object, number>;
  readonly types: WeakMap<object, number>;
}
const ReadSizes = new WeakMap<RecordReading, ReadSizes>();

function readSizes(r: RecordReading): ReadSizes {
  let m = ReadSizes.get(r);
  if (!m) ReadSizes.set(r, (m = { sizes: new WeakMap(), roots: new WeakMap(), types: new WeakMap() }));
  return m;
}

function sizesOf(r: RecordReading | undefined, bodyRoot: boolean): WeakMap<object, number> {
  if (!r) return Sizes;
  return bodyRoot ? readSizes(r).roots : readSizes(r).sizes;
}

/**
 * The values placed at a node (_spec/definitions.md "Expansion", Bounded): itself, the values in its params, its custom
 * data and its args, read alike (a node in them, an id-less node, a data form, each list item and record field), and
 * its children's, a shared subtree counted at every place it sits. Summed over the distinct objects, each once, so a
 * doubling of shared instances costs its distinct nodes. `r`: the language's record reading, when it has one.
 */
export function placedNodes(n: Node, r?: RecordReading): number {
  return nodeCount(n, r, false);
}

function nodeCount(n: Node, r: RecordReading | undefined, bodyRoot: boolean): number {
  const memo = sizesOf(r, bodyRoot);
  const known = memo.get(n);
  if (known !== undefined) return known;
  let s = 1 + (n.params ? paramsNodes(n, r, bodyRoot) : 0) + (n.custom ? slotsNodes(n.custom, r) : 0);
  if (n.args) for (const x of n.args) s += valueNodes(x, r);
  const body = r && n.kind === r.d.def ? bodyOf(n) : undefined;
  for (const c of n.children ?? []) s += nodeCount(c, r, c === body);
  memo.set(n, s);
  return s;
}

/**
 * The values placed in a node's params, a record-kind node at a key of definitions as the record it is read as
 * (`bodyRoot`: the node is a def's body root, its `exposes` read so).
 */
export function paramsNodes(n: Node, r: RecordReading | undefined, bodyRoot = false): number {
  if (!r) return slotsNodes(n.params!);
  let s = 0;
  const p = n.params!;
  for (const k of Object.keys(p)) {
    const v = p[k];
    if (v === undefined) continue;
    s += heldNodes(r, n, k, bodyRoot) ?? valueNodes(v, r);
  }
  return s;
}

/**
 * The values placed in a record of slots (a node's params or custom data, a use's arguments): its fields' values, not
 * the fields.
 */
export function slotsNodes(rec: ValueRecord, r?: RecordReading): number {
  let s = 0;
  for (const k of Object.keys(rec)) if (rec[k] !== undefined) s += valueNodes(rec[k], r);
  return s;
}

/**
 * The values a value places, by object: a node as `placedNodes` counts it; a list each item, a record each field (one,
 * or a node's count), and what they hold; a scalar in a slot is its holder's.
 */
export function valueNodes(v: Value, r?: RecordReading): number {
  if (v === null || typeof v !== 'object' || isAtomObject(v) || isColumn(v)) return 0;
  if (isNode(v)) return nodeCount(v, r, false);
  const memo = sizesOf(r, false);
  const known = memo.get(v);
  if (known !== undefined) return known;
  let s = 0;
  const item = (x: Value) => (isNode(x) ? nodeCount(x, r, false) : 1 + valueNodes(x, r));
  if (Array.isArray(v)) for (const x of v) s += item(x);
  else for (const x of Object.values(v as ValueRecord)) if (x !== undefined) s += item(x);
  memo.set(v, s);
  return s;
}

/**
 * The values a key of definitions places as the record it is read as (_spec/schema.md "Definitions", Record kinds): a
 * use's `with` and a body root's `exposes` (`bodyRoot`) held as a record-kind node count as its params' record; a def's
 * `parameters`, in either spelling, as records at every record position of each parameter's type. Undefined anywhere
 * else, and for a malformed key (counted as written).
 */
export function heldNodes(r: RecordReading, holder: Node, key: string, bodyRoot: boolean): number | undefined {
  const { d } = r;
  const parameters = holder.kind === d.def && key === d.keys.parameters;
  const role = parameters || (holder.kind === d.use && key === d.keys.with) || (bodyRoot && key === d.keys.exposes);
  if (!role) return undefined;
  const k = keyRecord(r.language, holder, key);
  if (k === undefined || k === 'malformed') return undefined;
  if (!parameters) return k.node ? valueNodes(k.record, r) : undefined;
  let s = 0;
  for (const name of Object.keys(k.record)) if (k.record[name] !== undefined) s += typeItem(k.record[name], r);
  return s;
}

/** A value at a type's record position as a list item or record field: a record-kind node as the record it is read as. */
function typeItem(v: Value, r: RecordReading): number {
  if (isRecordNode(r.d, v)) return 1 + typeNodes(v.params ?? {}, r);
  if (isNode(v)) return nodeCount(v, r, false);
  return 1 + (isRecord(v) ? typeNodes(v, r) : valueNodes(v, r));
}

/** The values a parameter's type places, as a record (a record spelling counts as `valueNodes` counts it), by object. */
function typeNodes(t: ValueRecord, r: RecordReading): number {
  const memo = readSizes(r).types;
  const known = memo.get(t);
  if (known !== undefined) return known;
  const item = (x: Value) => (isNode(x) ? nodeCount(x, r, false) : 1 + valueNodes(x, r));
  let s = 0;
  for (const k of Object.keys(t)) {
    const x = t[k];
    if (x === undefined) continue;
    if (k === 'of' && Array.isArray(x)) {
      s += 1;
      for (const y of x) s += typeItem(y, r);
    } else if (k === 'of') s += typeItem(x, r);
    else if (k === 'fields' || k === 'columns') {
      const f = isRecordNode(r.d, x) ? (x.params ?? {}) : x;
      if (!isRecord(f)) s += item(x);
      else {
        s += 1;
        for (const y of Object.values(f)) if (y !== undefined) s += typeItem(y, r);
      }
    } else s += item(x);
  }
  memo.set(t, s);
  return s;
}

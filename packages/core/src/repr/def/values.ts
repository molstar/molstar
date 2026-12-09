/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

// What expansion reads in values (_spec/definitions.md "Expansion"): holes filled from an environment, a use's ref
// arguments made absolute, the uses a value holds, and a node's placed count and height summed over the distinct
// objects (a shared subtree once a place, never walked once a place). Each reads a value once an object: a list held
// at many places costs its distinct objects.

import { type DefinitionsSpec, nameOf } from '../schema/definitions.js';
import {
  type Address,
  address,
  isAddressAtom,
  isColumn,
  isNode,
  type Node,
  printPattern,
  hashNode,
  revisionOf,
  resolveRelative,
  type Value,
  type ValueRecord,
} from '../tree/index.js';
import { isAtomObject } from '../tree/values.js';

/** What a hole's name gives: a value, nothing (an optional parameter with no default: the hole is dropped), or unknown. */
export type Filling = { readonly value: Value } | 'drop' | undefined;

const Drop = Symbol('drop');
type Filled = Value | typeof Drop;

/**
 * A body with its holes filled (_spec/definitions.md "Expansion", The derived tree): each `(<param> <name>)` the
 * argument or the default `fill` gives; dropped where it gives none (a key unset, a list item or arg left out); kept
 * where the name is unknown (validation's). A def node inside is kept as written: its holes are its own. The same
 * object when nothing changes; an object held at many places filled once, and its filling shared.
 */
export function fillHoles(d: DefinitionsSpec, body: Node, fill: (name: string) => Filling): Node {
  // by object: a hole's filling apart, as a hole object may sit as a child (kept) and as a value (filled)
  const memo = new Map<object, Filled>();
  const holes = new Map<object, Filled>();
  function node(n: Node): Node {
    const known = memo.get(n);
    if (known !== undefined) return known as Node;
    const out = nodeOnce(n);
    memo.set(n, out);
    return out;
  }
  function nodeOnce(n: Node): Node {
    if (n.kind === d.def) return n;
    const params = n.params && record(n.params);
    const custom = n.custom && record(n.custom);
    const args = n.args && list(n.args);
    let children = n.children;
    if (children) {
      const out = children.map(node);
      if (out.some((c, i) => c !== children![i])) children = out;
    }
    if (params === n.params && custom === n.custom && args === n.args && children === n.children) return n;
    const out: { -readonly [K in keyof Node]: Node[K] } = { ...n };
    if (params !== undefined) out.params = params;
    if (custom !== undefined) out.custom = custom;
    if (args !== undefined) out.args = args;
    if (children !== undefined) out.children = children;
    return out;
  }
  function value(v: Value): Filled {
    if (v === null || typeof v !== 'object' || isAtomObject(v) || isColumn(v)) return v;
    if (Array.isArray(v)) return list(v);
    if (isNode(v)) {
      if (v.kind !== d.param) return node(v);
      const known = holes.get(v);
      if (known !== undefined) return known;
      const name = nameOf(v);
      const f = name === undefined ? undefined : fill(name);
      const out = f === undefined ? v : f === 'drop' ? Drop : f.value;
      holes.set(v, out);
      return out;
    }
    return record(v as ValueRecord);
  }
  function list(v: readonly Value[]): readonly Value[] {
    const known = memo.get(v);
    if (known !== undefined) return known as readonly Value[];
    let out: Value[] | undefined;
    for (let i = 0; i < v.length; i++) {
      const x = value(v[i]);
      if (x !== v[i] && !out) out = v.slice(0, i);
      if (out && x !== Drop) out.push(x);
    }
    memo.set(v, out ?? v);
    return out ?? v;
  }
  function record(r: ValueRecord): ValueRecord {
    const known = memo.get(r);
    if (known !== undefined) return known as ValueRecord;
    let out: Record<string, Value> | undefined;
    for (const k of Object.keys(r)) {
      const x = r[k];
      if (x === undefined) continue;
      const y = value(x);
      if (y === x) continue;
      out ??= { ...r };
      if (y === Drop) delete out[k];
      else out[k] = y;
    }
    memo.set(r, out ?? r);
    return out ?? r;
  }
  return node(body);
}

/**
 * A use's arguments as keyed and substituted (_spec/schema.md "Parameters inside a body", A ref argument): a relative
 * address atom resolved against the use's address, so it names the same node wherever the body places it; inside a
 * body, or with no address, as written (validation's). A list or record held at many places is read once.
 */
export function absoluteArgs(args: ValueRecord, holder: Address | undefined): ValueRecord {
  if (!holder) return args;
  const memo = new Map<object, Value>();
  const value = (v: Value): Value => {
    if (isAddressAtom(v)) {
      if (v.pattern.up === undefined) return v;
      const p = resolveRelative(v.pattern, holder).pattern;
      return p ? address(printPattern(p)) : v;
    }
    if (v === null || typeof v !== 'object' || isAtomObject(v) || isColumn(v) || isNode(v)) return v;
    const known = memo.get(v);
    if (known !== undefined) return known;
    let result: Value;
    if (Array.isArray(v)) {
      const out = v.map(value);
      result = out.some((x, i) => x !== v[i]) ? out : v;
    } else {
      const r = v as ValueRecord;
      let out: Record<string, Value> | undefined;
      for (const k of Object.keys(r)) {
        if (r[k] === undefined) continue;
        const x = value(r[k]);
        if (x !== r[k]) (out ??= { ...r })[k] = x;
      }
      result = out ?? r;
    }
    memo.set(v, result);
    return result;
  };
  return value(args) as ValueRecord;
}

const NoUses: readonly Node[] = [];
const UsesMemo = new WeakMap<DefinitionsSpec, WeakMap<object, readonly Node[]>>();

/**
 * The uses a value holds, in the order written: a use itself (its arguments' and overrides' uses after it), and those in
 * a node's params, custom data and children, through lists and records; a def node's are its own. Read once an object,
 * so a value holding one list at many places costs its distinct objects.
 */
export function usesIn(d: DefinitionsSpec, v: Value | undefined): readonly Node[] {
  if (v === null || v === undefined || typeof v !== 'object' || isAtomObject(v) || isColumn(v)) return NoUses;
  let memo = UsesMemo.get(d);
  if (!memo) UsesMemo.set(d, (memo = new WeakMap()));
  const known = memo.get(v);
  if (known) return known;
  let out: Node[] | undefined;
  let only: readonly Node[] = NoUses;
  const add = (xs: readonly Node[]) => {
    if (!xs.length) return;
    if (!out && !only.length) only = xs;
    else (out ??= [...only]).push(...xs);
  };
  if (Array.isArray(v)) for (const x of v) add(usesIn(d, x));
  else if (isNode(v)) {
    if (v.kind !== d.def) {
      if (v.kind === d.use) add([v]);
      if (v.params) add(usesIn(d, v.params));
      if (v.custom) add(usesIn(d, v.custom));
      for (const c of v.children ?? []) add(usesIn(d, c));
    }
  } else for (const x of Object.values(v as ValueRecord)) add(usesIn(d, x));
  const r = out ?? only;
  memo.set(v, r);
  return r;
}

const ValueHashes = new WeakMap<object, string>();

/**
 * A value's hash, both of a node's hashes in it (a node by its revision), by object: a list or a record held at many
 * places is hashed once. Equal values hash alike whatever is shared in them. A key, never stored.
 */
export function valueHash(v: Value): string {
  if (v !== null && typeof v === 'object' && !isAtomObject(v)) {
    const known = ValueHashes.get(v);
    if (known !== undefined) return known;
    let h: string;
    if (isNode(v)) h = `N${revisionOf(v)}`;
    else if (isColumn(v)) h = `C${hashNode({ kind: 'c', params: { v } })}`;
    else if (Array.isArray(v)) h = combine(['L', ...v.map(valueHash)]);
    else {
      const r = v as ValueRecord;
      const keys = Object.keys(r)
        .filter((k) => r[k] !== undefined)
        .sort();
      h = combine(['R', ...keys.flatMap((k) => [k, valueHash(r[k])])]);
    }
    ValueHashes.set(v, h);
    return h;
  }
  return `A${hashNode({ kind: 'a', params: { v } })}`;
}

const combine = (parts: readonly string[]) => hashNode({ kind: 'k', params: { p: parts } });

/** The values a list or record places, by object. */
const Sizes = new WeakMap<object, number>();

/**
 * The values placed at a node (_spec/definitions.md "Expansion", Bounded): itself, the values in its params, its custom
 * data and its args, read alike (a node in them, an id-less node, a data form, each list item and record field), and
 * its children's, a shared subtree counted at every place it sits. Summed over the distinct objects, each once, so a
 * doubling of shared instances costs its distinct nodes.
 */
export function placedNodes(n: Node): number {
  const known = Sizes.get(n);
  if (known !== undefined) return known;
  let s = 1 + (n.params ? slotsNodes(n.params) : 0) + (n.custom ? slotsNodes(n.custom) : 0);
  if (n.args) for (const x of n.args) s += valueNodes(x);
  for (const c of n.children ?? []) s += placedNodes(c);
  Sizes.set(n, s);
  return s;
}

/**
 * The values placed in a record of slots (a node's params or custom data, a use's arguments): its fields' values, not
 * the fields.
 */
export function slotsNodes(r: ValueRecord): number {
  let s = 0;
  for (const k of Object.keys(r)) if (r[k] !== undefined) s += valueNodes(r[k]);
  return s;
}

/**
 * The values a value places, by object: a node as `placedNodes` counts it; a list each item, a record each field (one,
 * or a node's count), and what they hold; a scalar in a slot is its holder's.
 */
export function valueNodes(v: Value): number {
  if (v === null || typeof v !== 'object' || isAtomObject(v) || isColumn(v)) return 0;
  if (isNode(v)) return placedNodes(v);
  const known = Sizes.get(v);
  if (known !== undefined) return known;
  let s = 0;
  const item = (x: Value) => (isNode(x) ? placedNodes(x) : 1 + valueNodes(x));
  if (Array.isArray(v)) for (const x of v) s += item(x);
  else for (const x of Object.values(v as ValueRecord)) if (x !== undefined) s += item(x);
  Sizes.set(v, s);
  return s;
}

const Heights = new WeakMap<object, number>();

/**
 * A node's height as a reader nests it (1 for a leaf, its values' nesting counted, as the patch work reads it), by
 * object, so a shared subtree is measured once. The rule is `nodeHeight`'s (patch/paths.ts), which walks a tree at every
 * place: the two change together.
 */
export function heightOf(n: Node): number {
  const known = Heights.get(n);
  if (known !== undefined) return known;
  let h = 0;
  for (const r of [n.params, n.custom]) if (r) for (const x of Object.values(r)) h = Math.max(h, valueHeight(x));
  for (const x of n.args ?? []) h = Math.max(h, valueHeight(x));
  for (const c of n.children ?? []) h = Math.max(h, heightOf(c));
  Heights.set(n, h + 1);
  return h + 1;
}

function valueHeight(v: Value | undefined): number {
  if (v === null || v === undefined || typeof v !== 'object' || isAtomObject(v) || isColumn(v)) return 0;
  if (isNode(v)) return heightOf(v);
  const known = Heights.get(v);
  if (known !== undefined) return known;
  let h = 0;
  for (const x of Array.isArray(v) ? v : Object.values(v as ValueRecord)) h = Math.max(h, valueHeight(x));
  Heights.set(v, h + 1);
  return h + 1;
}

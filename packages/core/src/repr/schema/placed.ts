/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

// The values a written or derived tree places (_spec/definitions.md "Expansion", Bounded), by object: what the instance
// skeleton counts against `maxNodes` and expansion counts over the derived tree. Internal: no entry exports it.

import { isColumn, isNode, type Node, type Value, type ValueRecord } from '../tree/index.js';
import { isAtomObject } from '../tree/values.js';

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

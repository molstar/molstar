/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

// The patch's plain helpers on addresses and values (_spec/patches.md "Patches"): prefixes of addresses, a value's
// nesting (the depth bound), and a value with one leaf set (a ref rewritten). No draft, so every patch file imports
// them without a cycle.

import {
  type Address,
  isColumn,
  isNode,
  isUnder,
  type Node,
  type Params,
  type TreePath,
  type Value,
} from '../tree/index.js';
import { isAtomObject } from '../tree/values.js';

// the prefix test is the tree's public one (_spec/README.md "Addresses"): one copy, re-exported for the patch's files
export { isUnder };

export const sameAddress = (a: Address, b: Address) => a.length === b.length && isUnder(a, b);

/** How many levels a value nests (lists, records and nodes count one each), or more than `budget` past it. */
export function valueHeight(v: Value, budget: number): number {
  if (typeof v !== 'object' || v === null || isAtomObject(v) || isColumn(v)) return 0;
  if (isNode(v)) return nodeHeight(v, budget);
  if (budget <= 0) return 1;
  let h = 0;
  const items = Array.isArray(v) ? v : Object.values(v as Params);
  for (const x of items) {
    h = Math.max(h, valueHeight(x, budget - 1));
    if (h > budget - 1) return budget + 1;
  }
  return h + 1;
}

/**
 * A node's height, 1 for a leaf, its values' nesting counted; exact up to `budget`, and past it some number above it
 * (so a hostile depth costs no more than the bound).
 */
export function nodeHeight(n: Node, budget: number): number {
  if (budget <= 0) return 1;
  let h = 0;
  const parts: Value[] = [];
  for (const r of [n.params, n.custom]) if (r) parts.push(...Object.values(r));
  if (n.args) parts.push(...n.args);
  for (const x of parts) {
    h = Math.max(h, valueHeight(x, budget - 1));
    if (h > budget - 1) return budget + 1;
  }
  for (const c of n.children ?? []) {
    h = Math.max(h, nodeHeight(c, budget - 1));
    if (h > budget - 1) return budget + 1;
  }
  return h + 1;
}

/** `value` with the leaf at `path` (keys and list indices) set to `leaf`; the same object when nothing changes. */
export function setIn(value: Value, path: TreePath, leaf: Value): Value {
  if (!path.length) return Object.is(value, leaf) ? value : leaf;
  const [head, ...rest] = path;
  if (Array.isArray(value) && typeof head === 'number') {
    const next = setIn(value[head], rest, leaf);
    if (next === value[head]) return value;
    const out = [...value];
    out[head] = next;
    return out;
  }
  if (
    typeof value === 'object' &&
    value !== null &&
    !isAtomObject(value) &&
    !isColumn(value) &&
    typeof head === 'string'
  ) {
    // a record, or a node in a slot (its params, args and children are read the same way)
    const rec = value as unknown as Record<string, Value>;
    const inner = Object.hasOwn(rec, head) ? rec[head] : undefined;
    if (inner === undefined) return value;
    const next = setIn(inner, rest, leaf);
    return next === inner ? value : ({ ...rec, [head]: next } as Value);
  }
  return value;
}

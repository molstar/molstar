/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

// The `remark` ops between two trees equal by meaning (_spec/README.md "Patches"): what `diff` emits where only
// remarks differ, and what a `replace` equal by meaning applies instead of making the node anew. Each node whose own
// list differs gets one op: at its address when it has one (a child with an id), else at its nearest addressed
// ancestor with the path to it (through a value, or an anonymous child's `['children', i]`).

import {
  type Address,
  hashRemarks,
  isColumn,
  isNode,
  type Node,
  type Params,
  remarksEqual,
  type TreePath,
  type Value,
  valueRemarks,
} from '../tree/index.js';
import type { RemarkChange } from '../schema/index.js';
import { isAtomObject } from '../tree/values.js';
import type { RemarkOp } from './patch.js';
import type { Draft } from './work.js';

/**
 * The ops taking a node's remarks (its own, its values' nodes', its children's) to another's, the two equal by meaning.
 * `path` is from the op's node (`at`): a child with an id below the op's node itself is reached by its address.
 */
export function nodeRemarkOps(x: Node, y: Node, at: Address, path: TreePath, ops: { push(op: RemarkOp): unknown }) {
  if (x === y || hashRemarks(x) === hashRemarks(y)) return;
  if (!remarksEqual(x.remarks, y.remarks))
    ops.push(
      path.length
        ? { op: 'remark', at, path, remarks: y.remarks ?? [] }
        : { op: 'remark', at, remarks: y.remarks ?? [] },
    );
  for (const f of ['args', 'params', 'custom'] as const)
    if (x[f] !== undefined && y[f] !== undefined) valueRemarkOps(x[f] as Value, y[f] as Value, at, [...path, f], ops);
  const xc = x.children ?? [];
  const yc = y.children ?? [];
  for (let i = 0; i < xc.length && i < yc.length; i++) {
    const id = xc[i].id;
    if (!path.length && id !== undefined) nodeRemarkOps(xc[i], yc[i], [...at, id], [], ops);
    else nodeRemarkOps(xc[i], yc[i], at, [...path, 'children', i], ops);
  }
}

/** The ops taking a value's nodes' remarks to another's, the two equal by meaning (so alike in shape). */
export function valueRemarkOps(x: Value, y: Value, at: Address, path: TreePath, ops: { push(op: RemarkOp): unknown }) {
  if (typeof x !== 'object' || x === null || typeof y !== 'object' || y === null) return;
  // remarks only: the meaning is the caller's to have compared
  if (valueRemarks(x) === valueRemarks(y)) return;
  if (isNode(x) && isNode(y)) nodeRemarkOps(x, y, at, path, ops);
  else if (Array.isArray(x) && Array.isArray(y))
    for (let i = 0; i < x.length; i++) valueRemarkOps(x[i], y[i], at, [...path, i], ops);
  else if (!Array.isArray(x) && !Array.isArray(y)) {
    const rx = x as Params;
    const ry = y as Params;
    for (const k of Object.keys(rx).sort())
      if (rx[k] !== undefined && Object.hasOwn(ry, k)) valueRemarkOps(rx[k], ry[k], at, [...path, k], ops);
  }
}

/**
 * A draft's remark changes against its origin: its own list, and the lists at the paths a remark op set (`now` the
 * draft finalized), but a path into a key an op set or unset (that key is in `params`, or a set changed only remarks; `siteKeyOf`'s
 * spelling).
 */
export function remarkChanges(d: Draft, now: Node, at: Address, out: RemarkChange[]) {
  if (d.remarks !== d.origin!.remarks && !remarksEqual(d.remarks, d.origin!.remarks)) out.push({ at });
  if (!d.remarkPaths) return;
  const seen = new Set<string>();
  for (const path of d.remarkPaths) {
    const k = JSON.stringify(path);
    if (seen.has(k)) continue;
    seen.add(k);
    const [where, key] = path;
    if (
      (where === 'params' || where === 'custom') &&
      d.byOp?.has(where === 'params' ? String(key) : `custom\u0000${key}`)
    )
      continue;
    const was = getIn(d.origin! as unknown as Value, path);
    const is = getIn(now as unknown as Value, path);
    const r = (v: Value | undefined) => (isNode(v) ? v.remarks : undefined);
    if (!remarksEqual(r(was), r(is))) out.push({ at, path });
  }
}

/** The value at `path` (keys and list indices; a node read as the record it is), or undefined. */
export function getIn(value: Value, path: TreePath): Value | undefined {
  let v: Value | undefined = value;
  for (const k of path) {
    if (typeof v !== 'object' || v === null || isAtomObject(v) || isColumn(v)) return undefined;
    if (Array.isArray(v)) v = typeof k === 'number' ? v[k] : undefined;
    else {
      const r = v as unknown as Record<string, Value>;
      v = typeof k === 'string' && Object.hasOwn(r, k) ? r[k] : undefined;
    }
  }
  return v;
}

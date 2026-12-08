/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

// The `remark` ops between two trees equal by meaning (_spec/README.md "Patches"): what `diff` emits where only
// remarks differ, and what a `replace` equal by meaning applies instead of making the node anew. Each node whose own
// list differs gets one op: at its address when it has one (a child with an id), else at its nearest addressed
// ancestor with the path to it (through a value, or an anonymous child's `['children', i]`). The `remark` op at work
// (`remark`), as `set-rows`'s is in rows.ts.

import {
  type Address,
  hashRemarks,
  isColumn,
  isNode,
  MaxDepth,
  type Node,
  own,
  type Params,
  type Remark,
  remarkMisfit,
  remarksEqual,
  type TreePath,
  type Value,
  valueRemarks,
} from '../tree/index.js';
import type { RemarkChange } from '../schema/index.js';
import { isAtomObject } from '../tree/values.js';
import type { RemarkOp, Where } from './patch.js';
import { type Draft, setIn, valueHeight, type Work } from './work.js';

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

/**
 * Sets the remarks of a draft, or of the node at `path` below it (in its values: a slot's node, a data form in args,
 * deeper; or an anonymous child, `['children', i]`), whole. Checked whole first: a well-formed list, a path that names
 * a node (a child with an id is reached by `at`).
 */
export function remark(work: Work, op: RemarkOp) {
  const { at, path, remarks } = op;
  const d = work.target(at);
  if (!Array.isArray(remarks)) work.refuse('repr.patch.op', 'Remarks are a list', 'remarks');
  for (const r of remarks) {
    const why = remarkMisfit(r);
    if (why) work.refuse('repr.patch.op', `A malformed remark: ${why}`, 'remarks');
  }
  let height = 0;
  for (const r of remarks) if (r.data) height = Math.max(height, valueHeight(r.data, MaxDepth));
  if (at.length + (path?.length ?? 0) + 2 + height > MaxDepth)
    work.refuse('repr.patch.depth', `The remarks nest past ${MaxDepth} levels`, 'remarks');
  const steps = path ?? [];
  if (
    !Array.isArray(steps) ||
    !steps.every((s) => (typeof s === 'string' && s !== 'remarks') || (Number.isInteger(s) && (s as number) >= 0))
  )
    work.refuse('repr.patch.op', 'A path is params, custom, args or children, a key, then keys and indices', 'path');
  const old = setRemarks(work, d, steps, remarks.length ? remarks : undefined);
  if (!old) return;
  work.push(
    steps.length ? { op: 'remark', at, path, remarks: old.was ?? [] } : { op: 'remark', at, remarks: old.was ?? [] },
    undefined,
  );
  if (steps.length) (d.remarkPaths ??= []).push(steps);
}

/** Sets the remarks at `path` below a draft: the list it had, or undefined when equal (a no-op). */
function setRemarks(
  work: Work,
  d: Draft,
  path: TreePath,
  next: readonly Remark[] | undefined,
): { was: readonly Remark[] | undefined } | undefined {
  if (!path.length) {
    if (remarksEqual(d.remarks, next)) return undefined;
    const was = d.remarks;
    d.remarks = next;
    return { was };
  }
  const [where, key, ...rest] = path;
  if (where === 'children' && typeof key === 'number') {
    const kid = work.kids(d)[key];
    if (!kid) work.refuse('repr.patch.target', 'No node at this path', 'path');
    if (kid.id !== undefined) work.refuse('repr.patch.op', 'A child with an id is reached by its address', 'path');
    return setRemarks(work, kid, rest, next);
  }
  if (
    !(
      (where === 'args' && typeof key === 'number') ||
      ((where === 'params' || where === 'custom') && typeof key === 'string')
    )
  )
    work.refuse('repr.patch.op', 'A path is params, custom, args or children, a key, then keys and indices', 'path');
  const record = where === 'args' ? undefined : d[where as Where];
  const value = where === 'args' ? d.args?.[key as number] : record ? own(record, key as string) : undefined;
  const node = value === undefined ? undefined : getIn(value, rest);
  if (!isNode(node)) work.refuse('repr.patch.target', 'No node at this path', 'path');
  if (remarksEqual(node.remarks, next)) return undefined;
  const { remarks: was, ...bare } = node;
  const v = setIn(value!, rest, next ? { ...bare, remarks: next } : bare);
  if (where === 'args') {
    const args = [...d.args!];
    args[key as number] = v;
    d.args = args;
  } else d[where as Where] = { ...record, [key as string]: v };
  return { was };
}

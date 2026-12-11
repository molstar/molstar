/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

// The value at a path inside a value (_spec/README.md "The tree"): list indices and record keys (a node read as the
// record it is), never into an atom or a column. The one walker the patch ops, the ref index and validation read
// values by.

import { isColumn } from './column.js';
import { isNode, type Value } from './node.js';
import type { TreePath } from './issues.js';
import { isAtomObject } from './values.js';

/**
 * The value at `path` in `value` (a list by an integer, a record or a node by an own key), or undefined; with
 * `nodes: false`, undefined past a node too (through records and lists only).
 */
export function valueAtPath(value: unknown, path: TreePath, nodes = true): Value | undefined {
  let v = value;
  for (const k of path) {
    if (typeof v !== 'object' || v === null || isAtomObject(v) || isColumn(v) || (!nodes && isNode(v as Value)))
      return undefined;
    if (Array.isArray(v)) v = typeof k === 'number' ? v[k] : undefined;
    else v = typeof k === 'string' && Object.hasOwn(v, k) ? (v as Record<string, unknown>)[k] : undefined;
  }
  return v as Value | undefined;
}

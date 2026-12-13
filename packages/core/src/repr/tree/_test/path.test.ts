/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

import { describe, expect, it } from 'vitest';
import { valueAtPath } from '../path.js';
import { address, categoryColumn, type Node, sym } from '../index.js';

// The one path walker (tree/path.ts): lists by index, records and nodes by own key, never into an atom or a column.

describe('repr/tree: valueAtPath', () => {
  const col = Float32Array.of(1, 2);
  const node: Node = { kind: 'k', params: { x: { list: [1, { c: col }] }, a: address('/a'), s: sym('s') } };

  it('reads through lists, records and nodes', () => {
    expect(valueAtPath(node, ['params', 'x', 'list', 1, 'c'])).toBe(col);
    expect(valueAtPath(node, [])).toBe(node);
    expect(valueAtPath({ n: node }, ['n', 'params', 'x'], false)).toBeUndefined();
    expect(valueAtPath({ r: [{ c: col }] }, ['r', 0, 'c'], false)).toBe(col);
  });

  it('never into an atom, a column, a list by a key or a record by an index', () => {
    expect(valueAtPath(node, ['params', 'x', 'list', 1, 'c', 0])).toBeUndefined();
    expect(valueAtPath(categoryColumn(['a']), ['dict'])).toBeUndefined();
    expect(valueAtPath(node, ['params', 'a', 'text'])).toBeUndefined();
    expect(valueAtPath(node, ['params', 's', 'name'])).toBeUndefined();
    expect(valueAtPath(node, ['params', 'x', 'list', '0'])).toBeUndefined();
    expect(valueAtPath(node, ['params', 'x', 0])).toBeUndefined();
    expect(valueAtPath({ toString: 1 } as never, ['hasOwnProperty'])).toBeUndefined();
  });
});

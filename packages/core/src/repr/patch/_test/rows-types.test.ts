/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

import { describe, expect, expectTypeOf, it } from 'vitest';
import type { ColumnRows, Op, RowSet, SetRowsOp } from '../../patch.js';
import type { ParamChange } from '../../schema/index.js';
import { categoryColumn } from '../../tree/index.js';

// The types of `set-rows` (_spec/patches.md "Patches"): the op, its rows as a value, and what it wrote in `Changes`.

describe('repr/patch: the set-rows types', () => {
  it('an op of the patch, dense or sparse, its values a column or a plain list', () => {
    const dense: SetRowsOp = {
      op: 'set-rows',
      at: ['a'],
      key: 'pos',
      rows: { from: 10, count: 3 },
      values: new Float32Array(3),
    };
    const sparse: Op = {
      op: 'set-rows',
      at: [],
      key: 't',
      where: 'custom',
      path: ['x'],
      rows: { rows: Int32Array.of(1, 5) },
      values: categoryColumn(['a', null]),
    };
    const listed: SetRowsOp = { ...dense, values: [1, 2, null] };
    expectTypeOf(dense).toExtend<Op>();
    expectTypeOf<SetRowsOp['rows']>().toEqualTypeOf<RowSet>();
    expect([dense, sparse, listed].map((o) => o.op)).toEqual(['set-rows', 'set-rows', 'set-rows']);

    // @ts-expect-error rows are a range or sorted rows, not a plain list
    const bad1: SetRowsOp = { ...dense, rows: [1, 2] };
    // @ts-expect-error sparse rows are an Int32Array
    const bad2: SetRowsOp = { ...dense, rows: { rows: [1, 2] } };
    // @ts-expect-error a range has its count
    const bad3: SetRowsOp = { ...dense, rows: { from: 1 } };
    // @ts-expect-error values are a column or a plain list of numbers, strings and null
    const bad4: SetRowsOp = { ...dense, values: [{ x: 1 }] };
    // @ts-expect-error a path is keys and indices
    const bad5: SetRowsOp = { ...dense, path: [true] };
    expect([bad1, bad2, bad3, bad4, bad5]).toHaveLength(5);
  });

  it('a param change with the rows a set-rows wrote', () => {
    const rows: ColumnRows = { key: 'pos', rows: { from: 0, count: 2 } };
    const change: ParamChange = { at: ['a'], keys: ['pos', 'table'], where: 'params', rows: [rows] };
    const inTable: ColumnRows = { key: 'table', path: ['x'], rows: { rows: Int32Array.of(3) } };
    expectTypeOf(change.rows).toEqualTypeOf<readonly ColumnRows[] | undefined>();
    // @ts-expect-error a column's rows name its key
    const bad: ColumnRows = { rows: { from: 0, count: 1 } };
    expect([change.rows?.length, inTable.path, bad.rows]).toEqual([1, ['x'], { from: 0, count: 1 }]);
  });
});

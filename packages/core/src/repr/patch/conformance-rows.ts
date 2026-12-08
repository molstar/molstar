/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

// The patches' conformance cases of `set-rows` (_spec/README.md "Patches", set-rows), part of `PatchCases`: every
// element type, dense and sparse rows, a column in a table, in a record and in custom data, several writes of one
// column in a patch, a whole `set` before and after, and every refusal; each case's inverse is checked by the suite.

import {
  type Column,
  categoryColumn,
  columnConstructor,
  type NumericColumnType,
  type Node,
  type Value,
} from '../tree/index.js';
import type { CaseKit } from './conformance-atoms.js';
import type { PatchCase } from './conformance.js';
import type { Op, Patch, SetRowsOp } from './patch.js';

const Numeric: readonly NumericColumnType[] = [
  'int8',
  'uint8',
  'int16',
  'uint16',
  'int32',
  'uint32',
  'float32',
  'float64',
];

/** A numeric column of `type` from plain values. */
const col = (type: NumericColumnType, values: readonly number[]): Column => columnConstructor(type).from(values);

export function rowCases({ lang, box, doc, no }: CaseKit): PatchCase[] {
  const tree = (params: Node['params'], custom?: Node['params']) =>
    doc(undefined, { ...box('a', params), ...(custom ? { custom } : {}) });
  const rows = (op: Omit<SetRowsOp, 'op' | 'at' | 'key'> & { key?: string }): SetRowsOp => ({
    op: 'set-rows',
    at: ['a'],
    key: 'c',
    ...op,
  });
  const ok = (name: string, root: Node, ops: Op[], expected: Node, extra: Partial<PatchCase['expect']> = {}) => ({
    name: `set-rows: ${name}`,
    root,
    patch: { ops } as Patch,
    expect: { ok: true, root: expected, ...extra },
  });
  const cases: PatchCase[] = [];

  // every element type, dense and sparse
  for (const t of Numeric) {
    const before = [1, 2, 3, 4, 5, 6];
    cases.push(
      ok(
        `${t}, dense`,
        tree({ c: col(t, before) }),
        [rows({ rows: { from: 1, count: 2 }, values: col(t, [20, 30]) })],
        tree({ c: col(t, [1, 20, 30, 4, 5, 6]) }),
        {
          changes: {
            made: [],
            params: [{ at: ['a'], keys: ['c'], where: 'params', rows: [{ key: 'c', rows: { from: 1, count: 2 } }] }],
            children: [],
            removed: [],
            moved: [],
          },
        },
      ),
      ok(
        `${t}, sparse`,
        tree({ c: col(t, before) }),
        [rows({ rows: { rows: Int32Array.of(0, 3, 5) }, values: col(t, [10, 40, 60]) })],
        tree({ c: col(t, [10, 2, 3, 40, 5, 60]) }),
      ),
    );
  }
  const cat = (...v: (string | null)[]) => categoryColumn(v);
  cases.push(
    ok(
      'category, dense: a new value, an entry no longer used, the dictionary canonical',
      tree({ c: cat('a', 'b', 'c', 'a') }),
      [rows({ rows: { from: 0, count: 2 }, values: cat('z', 'c') })],
      tree({ c: cat('z', 'c', 'c', 'a') }),
    ),
    ok(
      'category, sparse, a missing value',
      tree({ c: cat('a', 'b', 'c', 'a') }),
      [rows({ rows: { rows: Int32Array.of(1, 3) }, values: cat(null, 'b') })],
      tree({ c: cat('a', null, 'c', 'b') }),
    ),
    ok(
      'float NaN written, and -0 apart from 0',
      tree({ c: col('float64', [1, 2, 3]) }),
      [rows({ rows: { from: 0, count: 2 }, values: col('float64', [Number.NaN, -0]) })],
      tree({ c: col('float64', [Number.NaN, -0, 3]) }),
    ),
    // inside a key's value: a table's column, a record's, custom data
    ok(
      'a column of a table, by its path',
      tree({ c: { x: col('float32', [1, 2, 3]), y: col('int32', [4, 5, 6]) } }),
      [rows({ path: ['y'], rows: { rows: Int32Array.of(2) }, values: col('int32', [7]) })],
      tree({ c: { x: col('float32', [1, 2, 3]), y: col('int32', [4, 5, 7]) } }),
    ),
    ok(
      'a column deep in a record and a list',
      tree({ c: { r: [1, { z: col('uint8', [1, 2]) }] } }),
      [rows({ path: ['r', 1, 'z'], rows: { from: 1, count: 1 }, values: col('uint8', [9]) })],
      tree({ c: { r: [1, { z: col('uint8', [1, 9]) }] } }),
    ),
    ok(
      'a column in custom data',
      tree(undefined, { c: col('int16', [1, 2]) }),
      [rows({ where: 'custom', rows: { from: 0, count: 2 }, values: col('int16', [3, 4]) })],
      tree(undefined, { c: col('int16', [3, 4]) }),
    ),
    ok(
      'at the root',
      doc({ c: col('int8', [1, 2]) } as Record<string, Value>),
      [{ op: 'set-rows', at: [], key: 'c', rows: { from: 1, count: 1 }, values: col('int8', [5]) }],
      doc({ c: col('int8', [1, 5]) } as Record<string, Value>),
    ),
    // several ops on one column, and a whole set before and after
    ok(
      'two writes of one column, overlapping, and one of another',
      tree({ c: col('float32', [0, 0, 0, 0]), d: col('int32', [1, 1]) }),
      [
        rows({ rows: { from: 0, count: 3 }, values: col('float32', [1, 2, 3]) }),
        rows({ key: 'd', rows: { from: 1, count: 1 }, values: col('int32', [7]) }),
        rows({ rows: { rows: Int32Array.of(2, 3) }, values: col('float32', [5, 6]) }),
      ],
      tree({ c: col('float32', [1, 2, 5, 6]), d: col('int32', [1, 7]) }),
    ),
    ok(
      'a set of the key, then its rows',
      tree({ c: col('int32', [1, 2]) }),
      [
        { op: 'set', at: ['a'], key: 'c', value: col('int32', [5, 6, 7]) },
        rows({ rows: { from: 2, count: 1 }, values: col('int32', [9]) }),
      ],
      tree({ c: col('int32', [5, 6, 9]) }),
    ),
    ok(
      'rows, then a set of the key',
      tree({ c: col('int32', [1, 2]) }),
      [
        rows({ rows: { from: 0, count: 1 }, values: col('int32', [9]) }),
        { op: 'set', at: ['a'], key: 'c', value: col('int32', [5]) },
      ],
      tree({ c: col('int32', [5]) }),
    ),
    ok(
      'rows written back as they were: no change',
      tree({ c: col('int32', [1, 2]) }),
      [
        rows({ rows: { from: 0, count: 1 }, values: col('int32', [9]) }),
        rows({ rows: { from: 0, count: 1 }, values: col('int32', [1]) }),
      ],
      tree({ c: col('int32', [1, 2]) }),
    ),
    ok(
      'no rows',
      tree({ c: col('int32', [1, 2]) }),
      [rows({ rows: { rows: new Int32Array(0) }, values: col('int32', []) })],
      tree({ c: col('int32', [1, 2]) }),
    ),
    {
      name: 'set-rows: a column of a typed param, with a language',
      root: doc(undefined, box('a', { cols: col('float32', [1, 2, 3]) })),
      patch: { ops: [rows({ key: 'cols', rows: { from: 2, count: 1 }, values: col('float32', [4]) })] },
      options: lang,
      expect: { ok: true, root: doc(undefined, box('a', { cols: col('float32', [1, 2, 4]) })) },
    },
  );

  // refusals: all or nothing
  const root = () => tree({ c: col('int32', [1, 2, 3]), s: 'text', t: { x: col('int32', [1]) } });
  const v = (...x: number[]) => col('int32', x);
  const refused = (name: string, ops: Op[], codes: readonly string[]) =>
    no(`set-rows: ${name}`, { ops }, codes, undefined, root());
  cases.push(
    refused('no key', [rows({ key: 'none', rows: { from: 0, count: 1 }, values: v(1) })], ['repr.patch.rows']),
    refused('not a column', [rows({ key: 's', rows: { from: 0, count: 1 }, values: v(1) })], ['repr.patch.rows']),
    refused(
      'a path to no column',
      [rows({ key: 't', path: ['y'], rows: { from: 0, count: 1 }, values: v(1) })],
      ['repr.patch.rows'],
    ),
    refused(
      'another element type',
      [rows({ rows: { from: 0, count: 1 }, values: col('int16', [1]) })],
      ['repr.patch.rows'],
    ),
    refused('rows past the end', [rows({ rows: { from: 2, count: 2 }, values: v(1, 2) })], ['repr.patch.rows']),
    refused('a negative row', [rows({ rows: { rows: Int32Array.of(-1) }, values: v(1) })], ['repr.patch.rows']),
    refused(
      'a sparse row past the end',
      [rows({ rows: { rows: Int32Array.of(3) }, values: v(1) })],
      ['repr.patch.rows'],
    ),
    refused('rows not sorted', [rows({ rows: { rows: Int32Array.of(2, 1) }, values: v(1, 2) })], ['repr.patch.rows']),
    refused('a row twice', [rows({ rows: { rows: Int32Array.of(1, 1) }, values: v(1, 2) })], ['repr.patch.rows']),
    refused('values of another length', [rows({ rows: { from: 0, count: 2 }, values: v(1) })], ['repr.patch.rows']),
    refused(
      'a later op refused, the first undone',
      [rows({ rows: { from: 0, count: 1 }, values: v(9) }), rows({ rows: { from: 0, count: 9 }, values: v(9) })],
      ['repr.patch.rows'],
    ),
    refused(
      'malformed rows',
      [rows({ rows: { rows: [1] as unknown as Int32Array }, values: v(1) })],
      ['repr.patch.op'],
    ),
    refused('a range of no integers', [rows({ rows: { from: 0.5, count: 1 }, values: v(1) })], ['repr.patch.op']),
    refused(
      'values no column, without a language',
      [rows({ rows: { from: 0, count: 1 }, values: [1] })],
      ['repr.patch.op'],
    ),
    refused('a reserved key', [rows({ key: '$x', rows: { from: 0, count: 1 }, values: v(1) })], ['repr.patch.key']),
    refused(
      'no node there',
      [{ ...rows({ rows: { from: 0, count: 1 }, values: v(1) }), at: ['none'] }],
      ['repr.patch.target'],
    ),
  );
  return cases;
}

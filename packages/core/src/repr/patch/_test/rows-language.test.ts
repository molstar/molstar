/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

import { describe, expect, it } from 'vitest';
import { applyPatch, type Op, type SetRowsOp } from '../../patch.js';
import { defineLanguage } from '../../schema/index.js';
import { CategoryColumn, categoryColumn, type Node } from '../../tree/index.js';

// `set-rows` with a language and in `Changes` (_spec/patches.md "Patches", set-rows): its values typed by the column's
// declaration, the written rows validated (never the whole column), and the rows a key's `params` entry says.

const L = defineLanguage({
  id: 'rows',
  version: '1.0.0',
  root: 'doc',
  doc: 'Columns.',
  kinds: {
    doc: {
      doc: 'The root.',
      parents: [],
      params: {
        pos: { type: 'column', of: 'float32', doc: 'Positions.' },
        names: { type: 'column', of: 'category', doc: 'Names, none missing.' },
        notes: { type: 'column', of: 'category', missing: true, doc: 'Notes.' },
        either: {
          type: 'union',
          of: [{ type: 'column', of: 'category' }, { type: 'string' }],
          doc: 'A column of names, none missing, or a string.',
        },
        atoms: {
          type: 'table',
          key: 'id',
          columns: {
            id: { type: 'column', of: 'int32', doc: 'Ids.' },
            b: { type: 'column', of: 'float64', doc: 'B-factors.' },
          },
          doc: 'Atoms.',
        },
      },
    },
  },
});

const root = (names: (string | null)[] = ['a', 'b', 'c']): Node => ({
  kind: 'doc',
  params: {
    pos: Float32Array.of(1, 2, 3),
    names: categoryColumn(names),
    notes: categoryColumn([null, 'x', null]),
    either: categoryColumn(['a', 'b']),
    atoms: { id: Int32Array.of(1, 2, 3), b: Float64Array.of(0, 0, 0) },
  },
});
const rows = (key: string, r: SetRowsOp['rows'], values: SetRowsOp['values'], path?: string[]): SetRowsOp => ({
  op: 'set-rows',
  at: [],
  key,
  rows: r,
  values,
  ...(path ? { path } : {}),
});
const apply = (ops: Op[], n = root()) => applyPatch(n, { ops }, { language: L });
const codes = (r: ReturnType<typeof apply>) => (r.ok ? [] : r.issues.map((i) => [i.code, i.path]));

describe('repr/patch: set-rows with a language', () => {
  it('types plain values by the column declared at the key and path', () => {
    const r = apply([
      rows('pos', { from: 0, count: 2 }, [5, null]),
      rows('names', { rows: Int32Array.of(2) }, ['z']),
      rows('atoms', { from: 1, count: 1 }, [7.5], ['b']),
    ]);
    expect(r.ok).toBe(true);
    const p = r.ok ? r.root.params! : {};
    expect(Array.from(p.pos as Float32Array)).toEqual([5, Number.NaN, 3]);
    expect((p.names as CategoryColumn).dict).toEqual(['a', 'b', 'z']);
    expect(Array.from((p.atoms as { b: Float64Array }).b)).toEqual([0, 7.5, 0]);
    // without a language a plain list is no column
    expect(codes(applyPatch(root(), { ops: [rows('pos', { from: 0, count: 1 }, [5])] }))).toEqual([
      ['repr.patch.op', ['children', 0, 'params', 'values']],
    ]);
    // values that do not fit the column
    expect(codes(apply([rows('atoms', { from: 0, count: 1 }, [1.5], ['id'])]))).toEqual([
      ['repr.patch.rows', ['children', 0, 'params', 'values']],
    ]);
  });

  it('validates the written rows against the declaration, never the whole column', () => {
    // a missing name where none is allowed, by its row
    expect(codes(apply([rows('names', { rows: Int32Array.of(0, 2) }, ['q', null])]))).toEqual([
      ['repr.schema.column.type', ['params', 'names', 2]],
    ]);
    expect(apply([rows('notes', { from: 0, count: 1 }, ['y'])]).ok).toBe(true);
    // a missing value already there (not this patch's) is not reported: only the rows written are read
    const invalid = root([null, 'b', 'c']);
    expect(apply([rows('names', { from: 2, count: 1 }, ['d'])], invalid).ok).toBe(true);
    // a table's key column stays unique: the whole table read
    expect(codes(apply([rows('atoms', { from: 0, count: 1 }, Int32Array.of(2), ['id'])]))).toEqual([
      ['repr.schema.table.key', ['params', 'atoms', 'id', 1]],
    ]);
  });

  it('validates the whole value where no column is declared at the path (a union), as a set of it would', () => {
    const r = apply([rows('either', { from: 0, count: 1 }, categoryColumn([null]))]);
    const set = apply([{ op: 'set', at: [], key: 'either', value: categoryColumn([null, 'b']) }]);
    expect(codes(set).map((c) => c[0])).toEqual(['repr.schema.param.type']);
    expect(codes(r)).toEqual(codes(set));
    expect(apply([rows('either', { from: 0, count: 1 }, categoryColumn(['c']))]).ok).toBe(true);
    // a plain list where no column is declared: nothing types it
    const listed = apply([rows('either', { from: 0, count: 1 }, ['c'])]);
    expect(listed.ok ? [] : listed.issues.map((i) => [i.code, i.message])).toEqual([
      ['repr.patch.op', 'Values are a column: no declared column types a plain list here'],
    ]);
  });

  it("says in Changes the rows a key's columns were written at, unless the key changed whole", () => {
    const r = apply([
      rows('pos', { from: 0, count: 1 }, [9]),
      rows('pos', { rows: Int32Array.of(1, 2) }, [8, 7]),
      rows('atoms', { rows: Int32Array.of(0, 2) }, [1, 1], ['b']),
      rows('atoms', { from: 1, count: 1 }, [4], ['id']),
      rows('notes', { rows: Int32Array.of(2) }, ['n']),
    ]);
    expect(r.ok && r.changes.params).toEqual([
      {
        at: [],
        keys: ['atoms', 'notes', 'pos'],
        where: 'params',
        rows: [
          { key: 'atoms', path: ['b'], rows: { rows: Int32Array.of(0, 2) } },
          { key: 'atoms', path: ['id'], rows: { from: 1, count: 1 } },
          { key: 'notes', rows: { from: 2, count: 1 } },
          { key: 'pos', rows: { from: 0, count: 3 } },
        ],
      },
    ]);
    // set whole before or after: the key alone
    const set: Op = { op: 'set', at: [], key: 'pos', value: Float32Array.of(0, 0, 0) };
    for (const ops of [
      [set, rows('pos', { from: 0, count: 1 }, [9])],
      [rows('pos', { from: 0, count: 1 }, [9]), set],
    ]) {
      const w = apply(ops);
      expect(w.ok && w.changes.params).toEqual([{ at: [], keys: ['pos'], where: 'params' }]);
    }
  });
});

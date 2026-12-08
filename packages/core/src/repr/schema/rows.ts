/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

// The declarations a `set-rows` writes against (_spec/README.md "Patches", set-rows): the column's type at a path
// inside a param's value, and what validating the written rows reads of it, never the whole column.

import { CategoryColumn, type Column, isColumn, own, type Value } from '../tree/index.js';
import type { ColumnRows, RowSet } from './changes.js';
import type { ColumnSpec, ParamType } from './language.js';

/**
 * The type at `path` inside a value of `type`: a table's or a record's column or field by name, a map's or a list's
 * items; undefined where the type says nothing (`any`, a union, past a column). `keyed`: a table's key column is on
 * the path (its values are unique across the column).
 */
export function typeAt(
  type: ParamType,
  path: readonly (string | number)[],
): { readonly type: ParamType; readonly keyed: boolean } | undefined {
  let t: ParamType = type;
  let keyed = false;
  for (const k of path) {
    let next: ParamType | undefined;
    if (t.type === 'table' && typeof k === 'string') {
      next = own(t.columns, k);
      if (t.key === k) keyed = true;
    } else if (t.type === 'record' && typeof k === 'string') next = own(t.fields, k);
    else if (t.type === 'map' && typeof k === 'string') next = t.of;
    else if (t.type === 'list' && typeof k === 'number') next = t.of;
    if (!next) return undefined;
    t = next;
  }
  return { type: t, keyed };
}

/** The type of a column at `path` inside a value of `type`, or undefined when no `column` is declared there. */
export function columnSpecAt(type: ParamType, path: readonly (string | number)[]): ColumnSpec | undefined {
  const t = typeAt(type, path)?.type;
  return t?.type === 'column' ? t : undefined;
}

/** The value at `path` inside a value, through records and lists; undefined past them. */
export function valueAt(value: Value, path: readonly (string | number)[]): Value | undefined {
  let v: Value | undefined = value;
  for (const k of path) {
    if (Array.isArray(v)) v = typeof k === 'number' ? v[k] : undefined;
    else if (typeof v === 'object' && v !== null && typeof k === 'string')
      v = own(v as unknown as Record<string, Value>, k);
    else return undefined;
  }
  return v;
}

/** The first of the rows where a category column is missing a value, or -1. */
export function missingAt(column: Column, rows: RowSet): number {
  if (!(column instanceof CategoryColumn)) return -1;
  const codes = column.codes;
  if ('rows' in rows) {
    for (const r of rows.rows) if (codes[r] < 0) return r;
    return -1;
  }
  for (let r = rows.from; r < rows.from + rows.count; r++) if (codes[r] < 0) return r;
  return -1;
}

/** What `writtenRows` reads of the validation under way: its value check and its report, at its current path. */
export interface RowsChecker {
  value(type: ParamType, value: Value): boolean;
  report(code: 'repr.schema.column.type', message: string, hint?: string, ...at: (string | number)[]): void;
}

/**
 * A key a `set-rows` alone changed: its written rows against the column's declaration, never the whole column (a
 * category's missing values); a table's key column (unique across its rows), or a column no declaration types (a
 * union, `any`), the whole value.
 */
export function writtenRows(c: RowsChecker, p: ParamType, v: Value, rows: readonly ColumnRows[]) {
  for (const r of rows) {
    const path = r.path ?? [];
    const at = typeAt(p, path);
    const column = valueAt(v, path);
    // a key column, or no column declared at the path (a union, `any`, undeclared): the whole value, as a set's
    if (at?.keyed || at?.type.type !== 'column' || !isColumn(column)) return void c.value(p, v);
    if (at.type.missing) continue;
    const row = missingAt(column, r.rows);
    if (row >= 0)
      c.report(
        'repr.schema.column.type',
        'A missing value where none is allowed',
        'every value a string',
        ...path,
        row,
      );
  }
}

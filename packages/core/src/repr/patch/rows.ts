/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

// The `set-rows` op at work (_spec/patches.md "Patches", set-rows): some rows of a column written, its length kept. The
// first write of a patch to a column copies it into the draft (the tree never mutates a column it owns); later writes
// of the patch go into that copy. Every check is made before anything changes. The inverse is a `set-rows` at the same
// rows with the values overwritten.

import * as Interval from '../../data/int/impl/interval.js';
// the set's functions, not its namespace: a namespace bundles whole, with its siblings', and a set of rows needs five
import * as OrderedSetOf from '../../data/int/impl/ordered-set.js';
import type { OrderedSet } from '../../data/int/ordered-set.js';
import type { ColumnRows, RowSet } from '../schema/index.js';
import {
  CategoryColumn,
  type Column,
  columnType,
  isColumn,
  type IdColumn,
  type NumericColumn,
  own,
  type Value,
} from '../tree/index.js';
import { valueAtPath } from '../tree/path.js';
import type { SetRowsOp, Where } from './patch.js';
import { setIn } from './paths.js';
import { type Draft, siteKeyOf, type Work } from './work.js';

/**
 * Whether the column already holds `values` at the rows: by bytes, NaN canonical (so NaN is NaN, -0 is not 0); a
 * category by its strings.
 */
function sameRows(c: Column, rows: Rows, values: Column): boolean {
  const n = sizeOf(rows);
  if (c instanceof CategoryColumn) {
    const v = values as CategoryColumn;
    for (let i = 0; i < n; i++) if (c.get(rows.rows ? rows.rows[i] : rows.from + i) !== v.get(i)) return false;
    return true;
  }
  const v = values as NumericColumn | IdColumn;
  for (let i = 0; i < n; i++) if (!Object.is(c[rows.rows ? rows.rows[i] : rows.from + i], v[i])) return false;
  return true;
}

/** Where a draft holds a `set-rows` copy, and a category copy's dictionary index (its dictionary grows in place). */
export interface Held {
  readonly where: Where;
  readonly key: string;
  readonly path: readonly (string | number)[];
  index?: Map<string, number>;
}

/**
 * The copies a draft holds in a key (or all of them) made the tree's: an op is about to read the value whole (compare,
 * hash, or keep it in an inverse), or the node is finalized, so a later `set-rows` copies again. A category copy is
 * made canonical here, once, however many writes it took. Why: hashes are cached per column object, and one taken
 * before a write would stay wrong for good.
 */
export function seal(d: Draft, where?: Where, key?: string) {
  if (!d.columns) return;
  for (const [column, held] of d.columns) {
    if (where !== undefined && (held.where !== where || held.key !== key)) continue;
    d.columns.delete(column);
    if (!(column instanceof CategoryColumn)) continue;
    const record = d[held.where]!;
    const canonical = canonicalCategory(column.dict, column.codes);
    d[held.where] = { ...record, [held.key]: setIn(own(record, held.key)!, held.path, canonical) };
  }
  if (!d.columns.size) d.columns = undefined;
}

/** The rows of an op, checked for their shape: a range, or sorted rows (checked against the column later). */
type Rows =
  | { readonly from: number; readonly count: number; readonly rows?: undefined }
  | { readonly rows: Int32Array };

const sizeOf = (r: Rows) => (r.rows ? r.rows.length : r.count);

/** Whether every code of a category is in its dictionary or missing (-1): one built by hand may not be. */
function codesFit(c: CategoryColumn): boolean {
  const n = c.dict.length;
  for (const code of c.codes) if (code < -1 || code >= n) return false;
  return true;
}

/** A copy of a column the draft may write. */
function copyOf(c: Column): Column {
  return c instanceof CategoryColumn ? new CategoryColumn(c.dict.slice(), c.codes.slice()) : c.slice();
}

/** The values of a column at the rows, as a column of its type. */
function valuesAt(c: Column, rows: Rows): Column {
  const n = sizeOf(rows);
  if (c instanceof CategoryColumn) {
    const codes = new Int32Array(n);
    const dict: string[] = [];
    const index = new Map<number, number>();
    for (let i = 0; i < n; i++) {
      const code = c.codes[rows.rows ? rows.rows[i] : rows.from + i];
      if (code < 0) {
        codes[i] = -1;
        continue;
      }
      let k = index.get(code);
      if (k === undefined) {
        k = dict.length;
        dict.push(c.dict[code]);
        index.set(code, k);
      }
      codes[i] = k;
    }
    return new CategoryColumn(dict, codes);
  }
  if (!rows.rows) return c.slice(rows.from, rows.from + rows.count);
  // one type on both sides: read as numbers, which copies ids as they are
  const from = c as NumericColumn;
  const out = new (from.constructor as { new (n: number): NumericColumn })(n);
  for (let i = 0; i < n; i++) out[i] = from[rows.rows[i]];
  return out;
}

/**
 * The dictionary and codes made canonical again, the codes in place: the dictionary in the order of first use, no
 * unused entry. O(rows of the column), once a copy (`seal`).
 */
function canonicalCategory(dict: readonly string[], codes: Int32Array): CategoryColumn {
  const remap = new Int32Array(dict.length).fill(-1);
  const next: string[] = [];
  for (let i = 0; i < codes.length; i++) {
    const c = codes[i];
    if (c < 0) continue;
    let m = remap[c];
    if (m < 0) {
      m = remap[c] = next.length;
      next.push(dict[c]);
    }
    codes[i] = m;
  }
  return new CategoryColumn(next, codes);
}

/**
 * Writes `values` at the rows of a column the draft holds, in place; a category's new strings go at the end of its
 * dictionary (made canonical when sealed).
 */
function write(target: Column, rows: Rows, values: Column, held: Held) {
  const n = sizeOf(rows);
  if (target instanceof CategoryColumn) {
    const src = values as CategoryColumn;
    const dict = target.dict as string[];
    const index = (held.index ??= new Map(dict.map((s, i) => [s, i])));
    // the source's codes as the target's, new strings added
    const codeOf = new Int32Array(src.dict.length);
    src.dict.forEach((s, i) => {
      let c = index.get(s);
      if (c === undefined) {
        c = dict.length;
        dict.push(s);
        index.set(s, c);
      }
      codeOf[i] = c;
    });
    for (let i = 0; i < n; i++) {
      const c = src.codes[i];
      target.codes[rows.rows ? rows.rows[i] : rows.from + i] = c < 0 ? -1 : codeOf[c];
    }
    return;
  }
  // one type on both sides, checked by the caller
  const src = values as NumericColumn;
  const to = target as NumericColumn;
  const float = target instanceof Float32Array || target instanceof Float64Array;
  for (let i = 0; i < n; i++) {
    const v = src[i];
    // one NaN: the canonical one, whatever the written payload
    to[rows.rows ? rows.rows[i] : rows.from + i] = float && Number.isNaN(v) ? Number.NaN : v;
  }
}

/** Applies a `set-rows` to the work's draft (all checks first: a refusal leaves the draft as it was). */
export function setRows(work: Work, op: SetRowsOp) {
  const where: Where = op.where ?? 'params';
  work.keyOf(op.key, where);
  const d = work.target(op.at);
  const path = op.path ?? [];
  if (!Array.isArray(path) || !path.every((s) => typeof s === 'string' || (Number.isInteger(s) && (s as number) >= 0)))
    work.refuse('repr.patch.op', 'A path is keys and indices', 'path');
  const rows = rowsOf(work, op.rows);
  const record = d[where];
  const value = record ? own(record, op.key) : undefined;
  const column = value === undefined ? undefined : valueAtPath(value, path, false);
  if (!isColumn(column)) work.refuse('repr.patch.rows', 'No column there', path.length ? 'path' : 'key');
  // with a language, the values typed by the column's declaration (a plain list to its typed array)
  const typed = where === 'params' ? work.normalizer?.column(d.kind, op.key, path, op.values as Value) : undefined;
  const values = typed ?? op.values;
  if (!isColumn(values))
    work.refuse(
      typed === undefined ? 'repr.patch.op' : 'repr.patch.rows',
      typed === undefined
        ? 'Values are a column: no declared column types a plain list here'
        : "Values that do not fit the column's element type",
      'values',
    );
  const type = columnType(column);
  if (columnType(values) !== type)
    work.refuse('repr.patch.rows', `Values of another element type than the column's (${type})`, 'values');
  if (values.length !== sizeOf(rows)) work.refuse('repr.patch.rows', 'One value a row', 'values');
  if (values instanceof CategoryColumn && !codesFit(values))
    work.refuse('repr.patch.rows', 'A category code out of its dictionary', 'values');
  checkRows(work, rows, column.length);
  // a no-op by the written rows' bytes alone: no copy, no inverse
  if (sameRows(column, rows, values)) return;

  // the first write of the patch copies the column into the draft; later ones write that copy
  let held = d.columns?.get(column);
  const target = held ? column : copyOf(column);
  const old = valuesAt(target, rows);
  if (!held) {
    held = { where, key: op.key, path: [...path] };
    (d.columns ??= new Map()).set(target, held);
    d[where] = { ...record, [op.key]: setIn(value!, path, target) };
  }
  write(target, rows, values, held);
  work.push(
    {
      op: 'set-rows',
      at: op.at,
      key: op.key,
      ...(op.where ? { where: op.where } : {}),
      ...(op.path ? { path: [...path] } : {}),
      rows: rows.rows ? { rows: rows.rows.slice() } : { from: rows.from, count: rows.count },
      values: old,
    },
    undefined,
  );
  recordRows(d, where, op.key, path, rows);
  work.touch(d, where, op.key, 'rows');
}

/**
 * What `set-rows` wrote in a key of a draft: per column (by its path), the union of its rows; `whole` once an op set,
 * unset or rewrote the key (before or after), when `Changes` says the key alone.
 */
export interface KeyRows {
  whole: boolean;
  readonly columns: Map<string, { readonly path: readonly (string | number)[]; set: OrderedSet }>;
}

function recordRows(d: Draft, where: Where, key: string, path: readonly (string | number)[], rows: Rows) {
  const site = siteKeyOf(where, key);
  let k = d.columnRows?.get(site);
  if (!k) {
    // a key an op set or rewrote earlier changed whole
    k = { whole: !!d.touched?.[where]?.has(key), columns: new Map() };
    (d.columnRows ??= new Map()).set(site, k);
  }
  const set = (
    rows.rows ? OrderedSetOf.ofSortedArray(rows.rows) : OrderedSetOf.ofBounds(rows.from, rows.from + rows.count)
  ) as OrderedSet;
  const at = JSON.stringify(path);
  const had = k.columns.get(at);
  if (had) had.set = OrderedSetOf.union(had.set, set) as OrderedSet;
  else k.columns.set(at, { path: [...path], set });
}

/** A key of a draft set, unset or rewritten whole (a site key): `Changes` no longer says its rows. */
export function wholeKey(d: Draft, site: string) {
  const k = d.columnRows?.get(site);
  if (k) k.whole = true;
}

/** The columns `set-rows` alone changed among a draft's changed keys, with their rows; undefined when none. */
export function columnRowsOf(d: Draft, where: Where, keys: readonly string[]): ColumnRows[] | undefined {
  if (!d.columnRows) return undefined;
  const out: ColumnRows[] = [];
  for (const key of keys) {
    const k = d.columnRows.get(siteKeyOf(where, key));
    if (!k || k.whole) continue;
    for (const { path, set } of k.columns.values())
      out.push({ key, ...(path.length ? { path } : {}), rows: rowSetOf(set) });
  }
  return out.length ? out : undefined;
}

/** An ordered set as a value: a range, or its rows in a new Int32Array. */
function rowSetOf(set: OrderedSet): RowSet {
  const count = OrderedSetOf.size(set);
  if (Interval.is(set)) return { from: OrderedSetOf.start(set), count };
  const rows = new Int32Array(count);
  for (let i = 0; i < count; i++) rows[i] = OrderedSetOf.getAt(set, i);
  return { rows };
}

/** The op's rows by their shape (a range of integers, or an Int32Array). */
function rowsOf(work: Work, r: SetRowsOp['rows']): Rows {
  if (r && typeof r === 'object' && 'rows' in r) {
    if (!(r.rows instanceof Int32Array)) work.refuse('repr.patch.op', 'Sparse rows are an Int32Array', 'rows');
    return { rows: r.rows };
  }
  const { from, count } = (r ?? {}) as { from?: unknown; count?: unknown };
  if (!Number.isInteger(from) || !Number.isInteger(count) || (count as number) < 0)
    work.refuse('repr.patch.op', 'Rows are a range (from, count) or sorted rows', 'from');
  return { from: from as number, count: count as number };
}

/** The rows within a column of `length`, sorted and unique. */
function checkRows(work: Work, rows: Rows, length: number) {
  if (!rows.rows) {
    if (rows.from < 0 || rows.from + rows.count > length)
      work.refuse('repr.patch.rows', `Rows out of the column (${length} rows)`, 'from');
    return;
  }
  const r = rows.rows;
  for (let i = 0; i < r.length; i++) {
    if (r[i] < 0 || r[i] >= length) work.refuse('repr.patch.rows', `A row out of the column (${length} rows)`, 'rows');
    if (i > 0 && r[i] <= r[i - 1]) work.refuse('repr.patch.rows', 'Rows sorted and unique', 'rows');
  }
}

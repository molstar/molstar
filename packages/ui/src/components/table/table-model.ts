/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

// The table's model (table §1), DOM-free: the sort's cycle and the rows sorted by it, the columns' widths, and the window
// over the rows as shown (`listWindow`, rows of one height). The view (`table.tsx`) draws it.

import { derive, type ReadonlyState } from '@molstar/core/reactive';
import { type ListRange, type ListWindow, listWindow } from '../virtual-list/list-window.js';

/** A row's height until the rows lay out (`--msui-row`, table §1). */
export const TableRowHeight = 24;
/** The header's height (table §1): a unit over a row's. */
export const TableHeaderHeight = 28;
/** A column's width when it gives none, and the least a drag or Narrower leaves it when it gives no `minWidth` (px). */
export const DefaultColumnWidth = 120;
export const DefaultMinWidth = 40;
/** How far the header's menu's Wider and Narrower move a column's edge (px). */
export const WidthStep = 16;

/** Which way a column sorts. */
export type SortDir = 'asc' | 'desc';

/** The table's sort: a column's id and its direction; none, the rows as given. */
export interface TableSort {
  readonly id: string;
  readonly dir: SortDir;
}

/** What the model reads of a column: its id, its widths and its comparison. */
export interface ColumnShape<R> {
  readonly id: string;
  readonly width?: number;
  readonly minWidth?: number;
  readonly sort?: (a: R, b: R) => number;
}

/** A header's press (table §1): ascending, descending, none; another column starts ascending. */
export function nextSort(sort: TableSort | undefined, id: string): TableSort | undefined {
  if (!sort || sort.id !== id) return { id, dir: 'asc' };
  return sort.dir === 'asc' ? { id, dir: 'desc' } : undefined;
}

/**
 * The rows sorted by `compare` (table §1): a copy, stable (rows that compare equal keep their order, either way);
 * descending reverses the comparison, not the result.
 */
export function sortRows<R>(rows: readonly R[], compare: (a: R, b: R) => number, dir: SortDir): R[] {
  const out = rows.slice();
  out.sort(dir === 'asc' ? compare : (a, b) => compare(b, a));
  return out;
}

/** The least a column's width may be. */
export const minWidthOf = <R>(column: ColumnShape<R>): number => column.minWidth ?? DefaultMinWidth;

/** A column's width (table §1): the caller's kept width, else its own, else the default; never under its least. */
export function columnWidth<R>(column: ColumnShape<R>, widths: Readonly<Record<string, number>>): number {
  return Math.max(minWidthOf(column), widths[column.id] ?? column.width ?? DefaultColumnWidth);
}

/** Fit (table §1): the widest of the cells measured, rounded up, never under the column's least. */
export function fitWidth<R>(column: ColumnShape<R>, measured: Iterable<number>): number {
  let most = 0;
  for (const w of measured) if (w > most) most = w;
  return Math.max(minWidthOf(column), Math.ceil(most));
}

/** The rows the window holds: the rows as shown, the window's range clamped to them, the row height. */
export interface TableRange<R> {
  readonly rows: readonly R[];
  readonly first: number;
  readonly last: number;
  readonly rowHeight: number;
}

/** A table's rows as shown and their window (table §1). */
export interface TableModel<R, K> {
  /** The rows as shown: sorted by the sorted column's `sort`, else as given. */
  readonly shown: ReadonlyState<readonly R[]>;
  /** The window over them (`listWindow`): its scroll position, height, rows. */
  readonly window: ListWindow;
  readonly range: ReadonlyState<TableRange<R>>;
  /** The rows' keys as shown, in order: made once per change of the rows shown, when asked. */
  keys(): readonly K[];
  /** A key's place among the rows shown; undefined when not shown. */
  indexOf(key: K): number | undefined;
}

/**
 * The model of a table (table §1): its rows sorted when the sorted column has a `sort` (a stable sort of a copy, once a
 * change of the rows or the sort, never a frame), else as given (the caller sorts); the window over them, rows of one
 * height. Made in a scope (the window's bindings are its).
 */
export function tableModel<R, K>(options: {
  rows: ReadonlyState<readonly R[]>;
  rowKey: (row: R) => K;
  columns: readonly ColumnShape<R>[];
  sort: ReadonlyState<TableSort | undefined>;
  rowHeight?: number;
  onScroll?(): void;
}): TableModel<R, K> {
  const byId = new Map(options.columns.map((c) => [c.id, c]));
  const shown = derive([options.rows, options.sort], (rows, sort) => {
    const compare = sort && byId.get(sort.id)?.sort;
    return compare ? sortRows(rows, compare, sort.dir) : rows;
  });
  const rowsWindow = listWindow({
    items: shown,
    rowHeight: options.rowHeight ?? TableRowHeight,
    onScroll: options.onScroll,
  });
  const range = derive(
    [shown, rowsWindow.range, rowsWindow.rowHeight],
    (rows, w: ListRange, rh) => ({
      rows,
      first: Math.min(w.first, rows.length),
      last: Math.min(w.last, rows.length),
      rowHeight: rh,
    }),
    (a, b) => a.rows === b.rows && a.first === b.first && a.last === b.last && a.rowHeight === b.rowHeight,
  );
  let indexed: readonly R[] | undefined;
  let keys: K[] = [];
  let index = new Map<K, number>();
  const sync = () => {
    const rows = shown.value;
    if (indexed === rows) return;
    indexed = rows;
    keys = rows.map(options.rowKey);
    index = new Map();
    for (let i = 0; i < keys.length; i++) index.set(keys[i], i);
  };
  return {
    shown,
    window: rowsWindow,
    range,
    keys: () => {
      sync();
      return keys;
    },
    indexOf: (key) => {
      sync();
      return index.get(key);
    },
  };
}

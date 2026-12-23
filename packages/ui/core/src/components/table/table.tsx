/** @jsxImportSource @molstar/ui/dom */

/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

import { derive, type ReadonlyState, type State } from '@molstar/core/reactive';
import { formatCount } from '@molstar/core/util/number';
import { isMenuKey } from '../../keys/keys.js';
import {
  bind,
  type Child,
  DomHost,
  cancelFrameCallback,
  drag,
  For,
  flush,
  flushFrame,
  type MaybeReactive,
  observeResize,
  on,
  onCleanup,
  requestFrameCallback,
  Show,
  setAttr,
  uniqueId,
  watch,
} from '../../dom/index.js';
import { inlineSign } from '../../dom/inline-scroll.js';
import { ListSelection, type SelectionPort } from '../selection/list-selection.js';
import { held, state } from '../../state.js';
import { inputRest } from '../../input/rest.js';
import { type MenuItem, openMenu } from '../context-menu/open-menu.js';
import { Glyph } from '../icon/glyph.js';
import { lucideArrowUp } from '../icon/_generated/lucide/arrow-up.js';
import { ScrollArea } from '../scroll-area/scroll-area.js';
import { viewHeight } from '../virtual-list/list-window.js';
import { classes } from './_generated/table.module.css.js';
import {
  type ColumnShape,
  columnWidth,
  fitWidth,
  minWidthOf,
  nextSort,
  TableHeaderHeight,
  type TableSort,
  tableModel,
  WidthStep,
} from './table-model.js';
import { CutText, isWords } from '../cut-text/cut-text.js';

export { type SortDir, type TableSort, TableHeaderHeight, TableRowHeight } from './table-model.js';

/** A column of a table (table §1). */
export interface TableColumn<R> extends ColumnShape<R> {
  readonly id: string;
  /** The header's words. */
  readonly label: string;
  /** Its width (px) until the caller's `widths` keep one; default 120. */
  readonly width?: number;
  /** The least a drag or Narrower leaves it (px); default 40. */
  readonly minWidth?: number;
  /** Where its cells' content sits; default the start. */
  readonly align?: 'start' | 'center' | 'end';
  /** A row's cell: called once per row element (a row follows its own record by key). */
  cell(row: R): Child;
  /** The table sorts by it (stable, a copy); without it the caller sorts and the header shows the sort. */
  readonly sort?: (a: R, b: R) => number;
}

/** The table's words (English by default): the header's count, the header menu's rows. */
export interface TableLabels {
  /**
   * The header's trailing words when the rows are the first of more: the rows shown and the total, each written by
   * `formatCount` in the table's `locale` (short in the cell, exact in its tip): "First 1K of 24.5K".
   */
  readonly first?: (shown: string, total: string) => string;
  readonly wider?: string;
  readonly narrower?: string;
  /** Why Narrower cannot go on. */
  readonly narrowest?: string;
  readonly fit?: string;
}

/** A cell's words are cut one way (styles §10), its whole text the cell's tip; what draws itself is taken as it is. */
const cellContent = (content: Child): Child => (isWords(content) ? <CutText text={content} part /> : content);

const DefaultLabels: Required<TableLabels> = {
  first: (shown, total) => `First ${shown} of ${total}`,
  wider: 'Wider',
  narrower: 'Narrower',
  narrowest: 'At its least width',
  fit: 'Fit',
};

export interface TableProps<R, K> {
  /** The rows (a query's, capped by the caller). */
  readonly rows: ReadonlyState<readonly R[]>;
  readonly rowKey: (row: R) => K;
  readonly columns: readonly TableColumn<R>[];
  /** The sort, the caller's (table §1): a header's press cycles it. Default the table's own. */
  readonly sort?: State<TableSort | undefined>;
  /** The columns' widths by id, the caller's to keep (table §1). Default the table's own. */
  readonly widths?: State<Readonly<Record<string, number>>>;
  /** The rows the source holds: more than `rows`, the header says "First N of M" (table §1). */
  readonly total?: ReadonlyState<number>;
  /** The app's selection (selection §1): the table builds its grammar over the rows as shown. */
  readonly selection?: SelectionPort<K>;
  /** A row's menu: a right-click, Shift+F10 or the menu key on its cell (`anchor`, the cell). */
  readonly menu?: (row: R, anchor: HTMLElement) => void;
  /**
   * The row the pointer or the focus came to last, and its element (what a card beside it is anchored to); undefined on
   * none (table §1). The pointer gone, the focused row again.
   */
  readonly onOver?: (row: R | undefined, el: HTMLElement | undefined) => void;
  /** The one line shown when there are no rows: the grid's one row, a cell across the columns (table §1). */
  readonly empty?: MaybeReactive<string>;
  readonly labels?: TableLabels;
  /** The locale the counts are written in (`formatCount`); default `en-US`, the package's words. */
  readonly locale?: string;
  /** The grid's name: required with a `selection` (a focusable widget). */
  readonly 'aria-label'?: string;
  readonly class?: string;
}

/** The header row's place in the cursor (a row of its own, above the rows). */
const HeaderRow: unique symbol = Symbol('header');

/** Where the keyboard's cursor is: a row (or the header) and a column. */
interface At<K> {
  readonly row: K | typeof HeaderRow;
  readonly col: number;
}

/** What in a cell is a control of its own (a press on it is the control's; a label is its field's). */
const CellControls = 'button, input, select, textarea, a[href], [contenteditable], label';

/** A column's width as a custom property on the grid: one write a change, read by its header and its cells. */
const widthVar = (i: number) => `--msui-table-w${i}`;

/** `aria-sort`'s words for a direction. */
const AriaSort = { asc: 'ascending', desc: 'descending' } as const;

/**
 * A bounded table (table §1): a window on a query's rows (`listWindow`, rows of one height) under a pinned header,
 * `role="grid"`. A header's press cycles the sort; a drag on its edge sets the column's width, its menu Wider, Narrower,
 * Fit; ↑ ↓ Home End PageUp PageDown move the row, ← → the cell (one Tab stop); the selection grammar's keys and presses;
 * the menu key opens the row's `menu`. When `total` is more than the rows, the header's trailing cell says so.
 */
export function Table<R, K = string>(props: TableProps<R, K>) {
  const cols = props.columns;
  const labels = { ...DefaultLabels, ...props.labels };
  const sort = props.sort ?? state<TableSort | undefined>(undefined);
  const widths = props.widths ?? state<Readonly<Record<string, number>>>({});
  const model = tableModel<R, K>({ rows: props.rows, rowKey: props.rowKey, columns: cols, sort });
  const win = model.window;
  const { range, shown } = model;
  const slice = derive(range, (r) => r.rows.slice(r.first, r.last));
  const selection = props.selection ? new ListSelection<K>({ port: props.selection, rows: model.keys }) : undefined;
  if (selection && !props['aria-label'])
    console.warn('Table: a table with a selection has no name (`aria-label`); a screen reader reads it unnamed.');
  const sortable = (c: TableColumn<R>) => !!c.sort || !!props.sort;
  const noteId = uniqueId('msui-table-note');

  let grid!: HTMLElement;
  let header!: HTMLElement;
  let viewport: HTMLElement | undefined;
  let windowEl: HTMLElement | undefined;
  /** The empty line's cell, while it shows. */
  let emptyCell: HTMLElement | undefined;
  const headerCells: HTMLElement[] = [];
  const rowEls = new Map<K, HTMLElement>();
  const rowKeys = new WeakMap<Element, K>();
  const rowValues = new WeakMap<Element, R>();

  // --- Widths (table §1): the caller's or the table's, each a custom property on the grid ---
  const widthOf = (i: number) => columnWidth(cols[i], widths.value);
  const setWidth = (i: number, px: number) => {
    const w = Math.max(minWidthOf(cols[i]), Math.round(px));
    if (w !== widths.value[cols[i].id]) widths.set({ ...widths.value, [cols[i].id]: w });
  };
  /** Fit: the column at its content's width, measured once from the header and the cells made. */
  const fit = (i: number) => {
    const name = widthVar(i);
    const was = grid.style.getPropertyValue(name);
    grid.style.setProperty(name, 'max-content');
    // the header with room for its sort arrow, sorted or not
    grid.setAttribute('data-msui-fitting', '');
    const measured = [headerCells[i].offsetWidth];
    for (const row of windowEl?.children ?? []) {
      const cell = row.children[i];
      if (cell instanceof HTMLElement) measured.push(cell.offsetWidth);
    }
    grid.removeAttribute('data-msui-fitting');
    grid.style.setProperty(name, was);
    setWidth(i, fitWidth(cols[i], measured));
  };
  const rtl = () => inlineSign(grid) < 0;

  // --- The cursor and the one Tab stop ---
  let cursor: At<K> | undefined;
  /** The cursor's row's index when last seen: where the keys go on from once that row is gone (filtered out). */
  let cursorIndex = 0;
  let stopEl: HTMLElement | undefined;
  let pressing = false;
  const valid = (at: At<K> | undefined): at is At<K> =>
    !!at && (at.row === HeaderRow || model.indexOf(at.row) !== undefined);
  const cellAt = (at: At<K>): HTMLElement | undefined =>
    at.row === HeaderRow ? headerCells[at.col] : (rowEls.get(at.row)?.children[at.col] as HTMLElement | undefined);
  const posOf = (el: EventTarget | null): At<K> | undefined => {
    if (!(el instanceof HTMLElement)) return undefined;
    const col = el.dataset.msuiCol;
    const row = el.parentElement;
    if (col === undefined || !row) return undefined;
    if (row === header) return { row: HeaderRow, col: Number(col) };
    return rowKeys.has(row) ? { row: rowKeys.get(row) as K, col: Number(col) } : undefined;
  };
  const focusWithin = () => !!grid?.contains(grid.ownerDocument.activeElement);
  /**
   * The last member among the rows shown, if any: walked once a change of the selection or the rows shown, never a
   * scroll (the stop is synced as the window moves).
   */
  let memberOf: [ReadonlySet<K>, readonly R[]] | undefined;
  let member: K | undefined;
  const lastMember = (): K | undefined => {
    if (!selection) return undefined;
    const members = selection.value.value;
    const rows = shown.value;
    if (memberOf && memberOf[0] === members && memberOf[1] === rows) return member;
    memberOf = [members, rows];
    member = undefined;
    for (const k of members) if (model.indexOf(k) !== undefined) member = k;
    return member;
  };
  /** The Tab stop: with the focus in, the cursor; from outside, the last member, else the cursor, else the first row. */
  const stopOf = (inside: boolean): At<K> => {
    const col = cursor?.col ?? 0;
    if (inside && valid(cursor)) return cursor;
    const last = lastMember();
    if (last !== undefined) return { row: last, col };
    if (valid(cursor)) return cursor;
    const keys = model.keys();
    return { row: keys.length ? keys[0] : HeaderRow, col };
  };
  const syncStop = (inside = focusWithin()) => {
    // the grid holding the focus (its row gone) stays the one stop until a key moves on
    const active = grid.ownerDocument.activeElement;
    const holding = active === grid;
    // the empty line holding the focus is the stop: Shift+Tab leaves the grid, not back to the header (table §1)
    const el = holding ? undefined : emptyCell && active === emptyCell ? emptyCell : cellAt(stopOf(inside));
    if (el !== stopEl) {
      if (stopEl) stopEl.tabIndex = -1;
      if (el) el.tabIndex = 0;
      stopEl = el;
    }
    grid.tabIndex = el ? -1 : 0;
  };

  /** Brings the row at `index` into view under the header, made before returning. */
  const reveal = (index: number) => {
    const rh = win.rowHeight.value;
    const head = header.offsetHeight || TableHeaderHeight;
    const view = viewHeight(win.height.value);
    const y = head + index * rh;
    let t = win.top.value;
    if (y - head < t) t = y - head;
    else if (y + rh > t + view) t = y + rh - view;
    if (t !== win.top.value) {
      if (viewport) viewport.scrollTop = t;
      win.top.offer(t);
    }
    flushFrame();
    flush();
  };
  /** Brings a cell into view across (the columns wider than the view). */
  const revealAcross = (cell: HTMLElement) => {
    if (!viewport) return;
    const view = viewport.clientWidth;
    let start = cell.offsetLeft;
    let end = start + cell.offsetWidth;
    const sign = inlineSign(grid);
    if (sign < 0) [start, end] = [grid.offsetWidth - end, grid.offsetWidth - start];
    const at = sign * viewport.scrollLeft;
    if (start < at) viewport.scrollLeft = sign * start;
    else if (end > at + view) viewport.scrollLeft = sign * (end - view);
  };
  const focusAt = (at: At<K>) => {
    if (at.row !== HeaderRow) {
      const i = model.indexOf(at.row);
      if (i === undefined) return;
      reveal(i);
      cursorIndex = i;
    }
    cursor = at;
    const cell = cellAt(at);
    if (!cell) return;
    cell.focus({ preventScroll: true });
    revealAcross(cell);
  };

  // --- The sort and the header's menu ---
  const press = (i: number) => {
    if (sortable(cols[i])) sort.set(nextSort(sort.value, cols[i].id));
  };
  const headerMenu = (i: number, anchor: HTMLElement, at?: { x: number; y: number }) => {
    const items: MenuItem[] = [
      { id: 'wider', label: labels.wider, run: () => setWidth(i, widthOf(i) + WidthStep) },
      {
        id: 'narrower',
        label: labels.narrower,
        reason: widthOf(i) <= minWidthOf(cols[i]) ? labels.narrowest : undefined,
        run: () => setWidth(i, widthOf(i) - WidthStep),
      },
      { id: 'fit', label: labels.fit, run: () => fit(i) },
    ];
    if (at) openMenu(at, items, { pointer: true, from: anchor });
    else openMenu({ below: anchor }, items);
  };

  /** A row's keys (table §1): the cursor's moves, with Shift the selection's range. True when taken. */
  const move = (e: KeyboardEvent, at: At<K>, gone?: number): boolean => {
    if (e.altKey || e.ctrlKey || e.metaKey) return false;
    const keys = model.keys();
    const n = keys.length;
    // no rows: ↓ from the header reaches the empty line (table §1)
    if (at.row === HeaderRow && n === 0 && emptyCell && e.key === 'ArrowDown') {
      emptyCell.focus({ preventScroll: true });
      return true;
    }
    if (e.key === 'ArrowLeft' || e.key === 'ArrowRight') {
      const step = (e.key === 'ArrowRight') !== rtl() ? 1 : -1;
      const col = Math.max(0, Math.min(cols.length - 1, at.col + step));
      if (col !== at.col) focusAt({ row: at.row, col });
      return true;
    }
    // the cursor's row gone: from its place, the row now there taken as the one below it
    const from = gone ?? (at.row === HeaderRow ? -1 : (model.indexOf(at.row) ?? -1));
    const head = header.offsetHeight || TableHeaderHeight;
    const page = Math.max(1, Math.floor((viewHeight(win.height.value) - head) / win.rowHeight.value) - 1);
    let to: number;
    switch (e.key) {
      case 'ArrowDown':
        to = gone ?? from + 1;
        break;
      case 'ArrowUp':
        // from the first row up to the header (not with Shift: no range there)
        if (from === 0 && gone === undefined && !e.shiftKey) {
          focusAt({ row: HeaderRow, col: at.col });
          return true;
        }
        to = from - 1;
        break;
      case 'Home':
        to = 0;
        break;
      case 'End':
        to = n - 1;
        break;
      case 'PageDown':
        to = Math.min(n - 1, Math.max(0, from) + page);
        break;
      case 'PageUp':
        to = from < 0 ? -1 : Math.max(0, from - page);
        break;
      default:
        return false;
    }
    const end = e.key === 'Home' || e.key === 'End';
    if (to < 0 || to >= n) return true;
    const key = keys[to];
    const fromKey = at.row === HeaderRow || gone !== undefined ? undefined : at.row;
    if (to !== from || gone !== undefined) focusAt({ row: key, col: at.col });
    if (e.shiftKey && selection && (to !== from || end)) selection.extendFrom(fromKey, key, end);
    return true;
  };

  const onKey = (e: KeyboardEvent) => {
    if (e.defaultPrevented) return;
    // the empty line (table §1): ↑ back to the header; the other arrows go nowhere
    if (emptyCell && e.target === emptyCell) {
      if (e.altKey || e.ctrlKey || e.metaKey || !e.key.startsWith('Arrow')) return;
      // to the cursor's column: the header's ↓ came from, or the last one used before a press on the line
      if (e.key === 'ArrowUp') focusAt({ row: HeaderRow, col: cursor?.col ?? 0 });
      return e.preventDefault();
    }
    let at = e.target === grid ? stopOf(true) : posOf(e.target);
    let gone: number | undefined;
    const was = cursor;
    if (e.target === grid && was && was.row !== HeaderRow && model.indexOf(was.row) === undefined) {
      const keys = model.keys();
      if (keys.length) {
        gone = Math.min(cursorIndex, keys.length - 1);
        at = { row: keys[gone], col: was.col };
      }
    }
    // a key on a control in a cell is the control's
    if (!at) return;
    if (move(e, at, gone)) return e.preventDefault();
    if (isMenuKey(e)) {
      const cell = cellAt(at);
      if (!cell) return;
      if (at.row === HeaderRow) headerMenu(at.col, cell);
      else if (props.menu) props.menu(model.shown.value[model.indexOf(at.row)!], cell);
      else return;
      return e.preventDefault();
    }
    if (at.row === HeaderRow && (e.key === 'Enter' || e.key === ' ') && !e.altKey && !e.ctrlKey && !e.metaKey) {
      press(at.col);
      return e.preventDefault();
    }
    if (selection?.fromKey(e)) {
      e.preventDefault();
      e.stopPropagation();
    }
  };

  // --- The row the pointer or the focus is on, for the caller (table §1) ---
  const rest = props.onOver ? inputRest() : undefined;
  let pointed: K | undefined;
  let focusedRow: K | undefined;
  let told: { readonly key: K; readonly el: HTMLElement } | undefined;
  const over = (key: K | undefined) => {
    const el = key === undefined ? undefined : rowEls.get(key);
    if (el === told?.el) return;
    told = el && { key: key as K, el };
    props.onOver?.(el && rowValues.get(el), el);
  };
  /** The rows were drawn: one made again for a new record is told again, one gone is told gone. */
  const settleOver = () => {
    if (pointed !== undefined && !rowEls.has(pointed)) pointed = undefined;
    if (focusedRow !== undefined && !rowEls.has(focusedRow)) focusedRow = undefined;
    if (told) over(rowEls.has(told.key) ? told.key : (pointed ?? focusedRow));
  };
  onCleanup(() => over(undefined));
  /** The grid holds the focus for a row being made again. */
  let holding = false;

  /** A focus coming onto the grid itself from outside (a Tab while the stop's row is not made) goes on to the stop. */
  const focusIn = (e: FocusEvent) => {
    const from = e.relatedTarget;
    const entering = e.target === grid && !(from instanceof Node && grid.contains(from)) && !pressing;
    if (!holding) over((focusedRow = keyOf(e)));
    const at = posOf(e.target);
    if (at) {
      cursor = at;
      if (at.row !== HeaderRow) cursorIndex = model.indexOf(at.row) ?? cursorIndex;
    }
    if (entering) focusAt(stopOf(false));
    syncStop(true);
  };
  const focusOut = (e: FocusEvent) => {
    const to = e.relatedTarget;
    if (to instanceof Node && grid.contains(to)) return;
    focusedRow = undefined;
    over(pointed);
    pressing = false;
    syncStop(false);
  };

  /** A row made: its key and value by its element, its members drawn, the focus handed on when it goes. */
  const made = (row: HTMLElement, item: R) => {
    const key = props.rowKey(item);
    rowKeys.set(row, key);
    rowValues.set(row, item);
    rowEls.set(key, row);
    onCleanup(() => {
      if (rowEls.get(key) === row) rowEls.delete(key);
      if (stopEl && row.contains(stopEl)) stopEl = undefined;
      // a focused row leaving (scrolled away, filtered out) gives the focus to the grid: its next key moves from the
      // cursor; made again (a new value under its key), the focus goes back to its cell
      const doc = row.ownerDocument;
      const focused = doc.activeElement;
      if (grid && focused && row.contains(focused)) {
        grid.tabIndex = 0;
        holding = true;
        grid.focus({ preventScroll: true });
        holding = false;
        DomHost.queueMicrotask(() => {
          if (doc.activeElement !== grid || !cursor || cursor.row !== key) return;
          const again = cellAt(cursor);
          if (again?.isConnected) again.focus({ preventScroll: true });
        });
      }
    });
    // its place among the rows from its own index, whatever else the window holds (a slice still to come, a gap)
    const members = selection?.value;
    watch(members ? [members, shown] : [shown], () => {
      setAttr(row, 'aria-rowindex', String((model.indexOf(key) ?? -1) + 2));
      if (!members) return;
      setAttr(row, 'aria-selected', String(members.value.has(key)));
      setAttr(row, 'data-block', blockOf(members.value, key));
    });
  };
  /** A member's place in its run of members (first, middle, last; none alone): a run is one block. */
  const blockOf = (members: ReadonlySet<K>, key: K): string | false => {
    if (!members.has(key)) return false;
    const i = model.indexOf(key);
    if (i === undefined) return false;
    const keys = model.keys();
    const up = i > 0 && members.has(keys[i - 1]);
    const down = i + 1 < keys.length && members.has(keys[i + 1]);
    return up && down ? 'middle' : up ? 'last' : down ? 'first' : false;
  };

  /** The row element and cell a pointer event is on. */
  const rowOf = (e: Event): { row: HTMLElement; cell: HTMLElement | undefined } | undefined => {
    let el = e.target instanceof Element ? e.target : null;
    let cell: HTMLElement | undefined;
    while (el && el.parentElement !== windowEl) {
      if (el instanceof HTMLElement && el.dataset.msuiCol !== undefined) cell = el;
      el = el.parentElement;
    }
    return el instanceof HTMLElement && rowKeys.has(el) ? { row: el, cell } : undefined;
  };
  const keyOf = (e: Event): K | undefined => {
    const row = rowOf(e)?.row;
    return row && rowKeys.get(row);
  };
  const onPress = (e: MouseEvent) => {
    const hit = rowOf(e);
    if (!hit) return;
    const key = rowKeys.get(hit.row) as K;
    if (selection && !selection.fromPointer(e, key)) return;
    // the cursor on the cell pressed (selection §1: the arrows move from it); a press on a control keeps its focus
    const cell = hit.cell ?? (hit.row.children[cursor?.col ?? 0] as HTMLElement | undefined);
    const control = e.target instanceof Element ? e.target.closest(CellControls) : null;
    if (cell && (!control || !cell.contains(control))) {
      cursor = { row: key, col: Number(cell.dataset.msuiCol) };
      cell.focus({ preventScroll: true });
    }
  };

  // the empty line is a row (table §1)
  // the empty line is a row while it has words ('' none)
  const emptyText = held(props.empty, '');
  const line = derive([shown, emptyText], (rows, t) => rows.length === 0 && t !== '');
  const rowCount = props.total
    ? derive([shown, props.total, line], (rows, total, l) => Math.max(rows.length, total, l ? 1 : 0))
    : derive([shown, line], (rows, l) => Math.max(rows.length, l ? 1 : 0));
  const locale = props.locale;
  const note = props.total
    ? derive([shown, props.total], (rows, total) => {
        if (total <= rows.length) return undefined;
        const n = rows.length;
        const short = { style: 'short', locale } as const;
        return {
          text: labels.first(formatCount(n, short), formatCount(total, short)),
          tip: labels.first(formatCount(n, { locale }), formatCount(total, { locale })),
        };
      })
    : undefined;

  const headCell = (c: TableColumn<R>, i: number) => {
    const edge = (<div class={classes.edge} data-msui-edge="" aria-hidden="true" />) as HTMLElement;
    // a drag's width written at most once a frame; cancelled, the widths as they were (none kept stays none)
    let pending: number | undefined;
    let queued: number | undefined;
    const write = () => {
      queued = undefined;
      if (pending !== undefined) setWidth(i, pending);
      pending = undefined;
    };
    drag<{ x: number; w: number; dir: number; before: Readonly<Record<string, number>> }>(edge, {
      start: (e) => {
        if (e.button !== 0) return undefined;
        e.preventDefault();
        e.stopPropagation();
        return { x: e.clientX, w: widthOf(i), dir: inlineSign(grid), before: widths.value };
      },
      move: (e, s) => {
        pending = s.w + s.dir * (e.clientX - s.x);
        queued ??= requestFrameCallback(write);
      },
      end: (s, how) => {
        if (queued !== undefined) cancelFrameCallback(queued);
        if (how === 'up') write();
        else {
          queued = undefined;
          pending = undefined;
          widths.set(s.before);
        }
      },
    });
    onCleanup(() => {
      if (queued !== undefined) cancelFrameCallback(queued);
    });
    const cell = (
      <div
        role="columnheader"
        class={classes.head}
        tabIndex={-1}
        data-msui-col={String(i)}
        data-align={c.align}
        data-sortable={sortable(c) ? '' : undefined}
        style={`width: var(${widthVar(i)})`}
        aria-sort={derive(sort, (s) => (s?.id === c.id ? AriaSort[s.dir] : undefined))}
        onClick={(e: MouseEvent) => {
          if (e.target instanceof Element && e.target.closest('[data-msui-edge]')) return;
          cursor = { row: HeaderRow, col: i };
          (e.currentTarget as HTMLElement).focus({ preventScroll: true });
          press(i);
        }}
        onContextMenu={(e: MouseEvent) => {
          e.preventDefault();
          headerMenu(i, e.currentTarget as HTMLElement, { x: e.clientX, y: e.clientY });
        }}
      >
        <CutText text={c.label} />
        <Glyph glyph={lucideArrowUp} class={classes.arrow} />
        {edge}
      </div>
    ) as HTMLElement;
    headerCells[i] = cell;
    return cell;
  };

  // A reorder moves the rows' nodes, and a moved node drops its focus: noted before the rows are placed (this binding is
  // made before the rows' `For`'s), given back after (the grid's, made after it).
  let refocus: At<K> | undefined;
  bind(slice, () => {
    refocus = focusWithin() && valid(cursor) && cursor.row !== HeaderRow ? cursor : undefined;
  });

  return (
    <ScrollArea
      class={`${classes.table} ${props.class ?? ''}`}
      contentClass={classes.content}
      axis="both"
      fade={false}
      viewportRef={(el) => {
        viewport = el;
        win.attach(el);
      }}
    >
      <div
        role="grid"
        class={classes.grid}
        aria-label={props['aria-label']}
        aria-multiselectable={selection ? 'true' : undefined}
        aria-rowcount={derive(rowCount, (n) => String(n + 1))}
        aria-colcount={String(cols.length)}
        aria-describedby={note ? derive(note, (n) => (n ? noteId : undefined)) : undefined}
        ref={(el: HTMLElement) => {
          grid = el;
          for (let i = 0; i < cols.length; i++) el.style.setProperty(widthVar(i), `${widthOf(i)}px`);
          watch([widths], () => {
            for (let i = 0; i < cols.length; i++) el.style.setProperty(widthVar(i), `${widthOf(i)}px`);
          });
          on<KeyboardEvent>(el, 'keydown', onKey);
          on<FocusEvent>(el, 'focusin', focusIn);
          on<FocusEvent>(el, 'focusout', focusOut);
          on(el, 'pointerdown', () => (pressing = true));
          const released = () => (pressing = false);
          on(el.ownerDocument, 'click', released, { capture: true });
          on(el, 'keydown', released, { capture: true });
          on(el.ownerDocument, 'pointercancel', released, { capture: true });
          watch([slice, selection ? selection.value : shown], () => {
            if (valid(cursor) && cursor.row !== HeaderRow) cursorIndex = model.indexOf(cursor.row) ?? cursorIndex;
            const back = refocus && cellAt(refocus);
            refocus = undefined;
            if (back && el.ownerDocument.activeElement !== back) back.focus({ preventScroll: true });
            syncStop();
            settleOver();
          });
        }}
      >
        <div
          role="row"
          class={classes.header}
          aria-rowindex="1"
          ref={(el: HTMLElement) => {
            header = el;
          }}
        >
          {cols.map(headCell)}
          <div class={classes.trail} id={noteId} data-tip={note ? derive(note, (n) => n?.tip) : undefined}>
            {note ? derive(note, (n) => n?.text ?? '') : ''}
          </div>
        </div>
        <div
          class={classes.body}
          style={{ height: derive([shown, win.rowHeight], (rows, rh) => `${rows.length * rh}px`) }}
        >
          <div
            class={classes.window}
            style={{ transform: derive(range, (r) => `translateY(${r.first * r.rowHeight}px)`) }}
            ref={(el: HTMLElement) => {
              windowEl = el;
              on<MouseEvent>(el, 'click', onPress);
              if (rest) {
                on<PointerEvent>(el, 'pointerover', (e) => {
                  const row = rowOf(e)?.row;
                  const key = keyOf(e);
                  if (!row || key === pointed || e.pointerType === 'touch') return;
                  // one that came under a resting pointer is told once the pointer moves (input §1)
                  rest.over(row, () => over((pointed = key)));
                });
                on<PointerEvent>(el, 'pointerleave', (e) => {
                  if (e.pointerType === 'touch') return;
                  pointed = undefined;
                  over(focusedRow);
                });
              }
              // a Shift press extends the selection, not the page's text (selection §1)
              on<MouseEvent>(el, 'mousedown', (e) => {
                if (!selection || !e.shiftKey || e.button !== 0) return;
                const control = e.target instanceof Element ? e.target.closest(CellControls) : null;
                if (!control) e.preventDefault();
              });
              on<MouseEvent>(el, 'contextmenu', (e) => {
                const hit = rowOf(e);
                if (!hit || !props.menu) return;
                e.preventDefault();
                props.menu(rowValues.get(hit.row) as R, hit.cell ?? hit.row);
              });
              // The rows' height: the window's over the rows made, from the observer's entry (nothing read).
              observeResize(el, (entries) => {
                const h = entries[entries.length - 1].contentRect.height;
                const count = el.childElementCount;
                if (count > 0 && h > 0) win.setRowHeight(h / count);
              });
            }}
          >
            <For each={slice} by={props.rowKey}>
              {(item) => {
                const row = (
                  <div role="row" class={classes.row}>
                    {cols.map((c, i) => (
                      <div
                        role="gridcell"
                        class={classes.cell}
                        tabIndex={-1}
                        data-msui-col={String(i)}
                        data-align={c.align}
                        data-tip-overflow=""
                        style={`width: var(${widthVar(i)})`}
                      >
                        {cellContent(c.cell(item))}
                      </div>
                    ))}
                  </div>
                ) as HTMLElement;
                made(row, item);
                return row;
              }}
            </For>
          </div>
        </div>
        <Show when={line}>
          {() => (
            <div role="row" class={classes.emptyRow} aria-rowindex="2">
              <div
                role="gridcell"
                class={classes.empty}
                tabIndex={-1}
                aria-colspan={String(cols.length)}
                ref={(el: HTMLElement) => {
                  emptyCell = el;
                  onCleanup(() => {
                    if (emptyCell === el) emptyCell = undefined;
                    if (stopEl === el) stopEl = undefined;
                    // rows came while it held the focus: the grid takes it, its next key moves from the header
                    if (el.contains(el.ownerDocument.activeElement)) {
                      grid.tabIndex = 0;
                      grid.focus({ preventScroll: true });
                    }
                  });
                }}
              >
                {emptyText}
              </div>
            </div>
          )}
        </Show>
      </div>
    </ScrollArea>
  );
}

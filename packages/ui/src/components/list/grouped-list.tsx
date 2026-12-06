/** @jsxImportSource @molstar/ui/dom */

/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

import { derive, type ReadonlyState, State } from '@molstar/core/reactive';
import {
  bind,
  type Child,
  deepActiveElement,
  flush,
  flushFrame,
  insert,
  type MaybeReactive,
  observeResize,
  on,
  onCleanup,
  requireScope,
  runInScope,
  TreeNavigation,
  type ViewScope,
} from '../../dom/index.js';
import { Interval } from '@molstar/core/data/int/interval';
import { SortedArray } from '@molstar/core/data/int/sorted-array';
import { ListSelection, type SelectionPort } from '../../selection/list-selection.js';
import { ViewRow } from '../../shell/view-frame.js';
import { held, state } from '../../state.js';
import type { IconRef } from '../icon/icon.js';
import { ScrollArea } from '../scroll-area/scroll-area.js';
import { DefaultRowHeight, listWindow, viewHeight } from '../virtual-list/list-window.js';
import { classes } from './_generated/grouped-list.module.css.js';
import { FoldChevron, type FoldTiming, foldTiming, HoverWriter, ListHead, lastOf } from './parts.js';
import { DetailEntry, HeadEntry, ListLayout, RowEntry } from './list-layout.js';

/** A group of rows (list §1): its key, the label its head shows, its rows. */
export interface ListGroup<R> {
  readonly key: string;
  readonly label: string;
  readonly rows: readonly R[];
  /** The count its head shows after the label: default its rows' (a filter's hits of a larger whole: the whole's). */
  readonly count?: number;
}

/** What a row shows (list §1): a `ViewRow`'s parts (styles §8.5), as a tree row's. */
export interface ListRowView {
  readonly icon?: IconRef | Child;
  readonly label: MaybeReactive<string>;
  readonly description?: MaybeReactive<string>;
  /** What trails (an eye, "…", a status): its buttons stop their clicks, or they press the row too. */
  readonly trailing?: Child;
  /** Dimmed: what it stands for is hidden. */
  readonly muted?: MaybeReactive<boolean>;
  /** Lit from elsewhere (a member of a selected parent the app reports): the lit step, never an edge (list §3). */
  readonly lit?: MaybeReactive<boolean>;
}

/** What a grouped list lets its owner do (its `ref`). */
export interface GroupedListHandle {
  /** Brings the row of `key` into view (its group opened) and renders it before returning. */
  scrollToRow(key: string): void;
}

export interface GroupedListProps<R> {
  /** The groups in order; a group with no rows is not drawn (list §1). */
  readonly groups: ReadonlyState<readonly ListGroup<R>[]>;
  readonly rowKey: (row: R) => string;
  /** What the row shows; called once per row element (a row follows its own record by key for changes). */
  readonly render: (row: R) => ListRowView;
  /**
   * The body a row opens in place, under it (list §1); none: rows do not open. Called once per body with its row's record
   * as a state: a new record under the row's key updates it in place, so what it holds (a field, its focus) stays.
   */
  readonly detail?: (row: ReadonlyState<R>) => Child;
  /** Whether a row opens (default: every row, with `detail`). */
  readonly opens?: (row: R) => boolean;
  /** Several rows open at once; default one, opening a row closes the other (list §1). */
  readonly openMany?: boolean;
  /** The folded groups' keys: the host's to keep; default the list's own (every group open). */
  readonly folded?: State<ReadonlySet<string>>;
  /** The open rows' keys: the host's to keep; default the list's own (none open). */
  readonly opened?: State<ReadonlySet<string>>;
  /**
   * The app's selection (list §3, selection §1): the list builds its grammar over the rows it shows (open groups, in
   * order); each row `aria-selected`, members one block.
   */
  readonly selection?: SelectionPort<string>;
  /** A click's selection of one, when the app's differs (`ListSelectionOptions.selectOne`). */
  readonly selectOne?: (key: string) => void;
  /** The hovered row, the app's (list §3): written on a pointer over a row, read back to light the row it names. */
  readonly hovered?: State<string | undefined>;
  /** Enter and a double-click: what the row opens elsewhere (a view of its own). Without it Enter presses the row. */
  readonly onActivate?: (row: R) => void;
  /** Its menu: a right-click (at the pointer), Shift+F10 or the menu key (under the row). */
  readonly onMenu?: (row: R, at: { x: number; y: number }, anchor: HTMLElement) => void;
  /** The one line shown when no group has a row (list §1). */
  readonly empty?: MaybeReactive<string>;
  /** A head's and a row's height (px) until they lay out (default 24, `--msui-row`); measured from then on. */
  readonly headHeight?: number;
  readonly rowHeight?: number;
  readonly 'aria-label'?: string;
  readonly class?: string;
  /** Reaches into its parent's side padding (`ScrollArea`'s `edge`): a list that fills a panel. */
  readonly edge?: boolean;
  readonly ref?: (list: GroupedListHandle) => void;
}

/** A group in the window: its element (as tall as the group), its head, the clip its rows sit in. */
interface Box<R> {
  readonly key: string;
  readonly el: HTMLElement;
  readonly head: HTMLElement;
  readonly body: HTMLElement;
  readonly rows: HTMLElement;
  readonly scope: ViewScope;
  readonly group: State<ListGroup<R>>;
  /** Its place among the drawn groups (`aria-posinset`). */
  readonly at: State<number>;
  y: number;
  h: number;
}

/** A row or an open body in the window. */
interface Entry<R> {
  readonly key: string;
  item: R;
  /** A body's record: set anew when its row's record changes under its key (the body kept, list §1). */
  readonly record?: State<R>;
  readonly el: HTMLElement;
  readonly scope: ViewScope;
  box: Box<R>;
  /** Its row's place in its group, as last laid out: where the focus goes when the row leaves (list §3). */
  at: number;
  y: number;
}

/** A fold playing (list §1): the group, which way, the animations. */
interface Fold {
  readonly key: string;
  readonly closing: boolean;
  readonly anims: Animation[];
}

const RowControls = 'button, [tabindex], input, select, textarea, a[href], [contenteditable]';
const Empty: ReadonlySet<string> = new Set();

// Entry keys: a head's, a row's and a body's, apart from each other whatever the app's keys are.
const headKey = (k: string) => `g:${k}`;
const rowKey = (k: string) => `r:${k}`;
const detailKey = (k: string) => `d:${k}`;

/**
 * A grouped list (list §1): groups under heads (a label, a count, a fold chevron) that fold as a tree's nodes do, rows
 * that open a body in place, the selection grammar (list §3), virtualized over a column of two heights (list §2, a
 * head sticking while its group scrolls) with a tree's keys.
 */
export function GroupedList<R>(props: GroupedListProps<R>) {
  const owner = requireScope('GroupedList');
  const folded = props.folded ?? state<ReadonlySet<string>>(Empty);
  const opened = props.opened ?? state<ReadonlySet<string>>(Empty);
  const keyOf = props.rowKey;
  const opens = (row: R) => !!props.detail && (props.opens?.(row) ?? true);
  const layout = new ListLayout();
  const heights = new Map<string, number>();
  let headH = props.headHeight ?? DefaultRowHeight;
  let rowH = props.rowHeight ?? DefaultRowHeight;
  // What shows, as of the last build: the drawn groups, the keyboard's keys, the rows' keys (the selection's rows).
  let groups: readonly ListGroup<R>[] = [];
  let navKeys: string[] = [];
  let navIndex = new Map<string, number>();
  let shownRows: string[] = [];
  let groupOf = new Map<string, string>();
  const isEmpty = state(true);
  const groupCount = state(0);

  let content: HTMLElement | undefined;
  let viewport: HTMLElement | undefined;
  let emptyLine: HTMLElement | undefined;
  let boxes = new Map<string, Box<R>>();
  let entries = new Map<string, Entry<R>>();
  // A layout's maps, kept and cleared rather than made a layout (list §4): the next window's and each clip's cursor.
  let spareBoxes = new Map<string, Box<R>>();
  let spareEntries = new Map<string, Entry<R>>();
  const cursor = new Map<HTMLElement, Node | null>();
  let fold: Fold | undefined;
  let asked: { key: string; closing: boolean } | undefined;

  // What this list wrote to `hovered`: cleared when its row leaves the rows, and when the list goes (list §3)
  const hover = props.hovered ? new HoverWriter(props.hovered) : undefined;
  const selection = props.selection
    ? new ListSelection<string>({ port: props.selection, rows: () => shownRows, selectOne: props.selectOne })
    : undefined;

  // The window: `listWindow`'s over the column's offsets (list §2), its policy every list's (ahead of a scroll at its
  // speed, a jump, the rest). A build sets the column and renders once (`building`); a scroll that moves it renders.
  const column = state<ArrayLike<number>>(new Float64Array(1), (a, b) => a === b);
  let building = false;
  const win = listWindow({ offsets: column, onScroll: () => settle() });
  let laid: unknown;
  bind(win.range, (r) => {
    if (!building && r !== laid) render();
  });

  const nav = new TreeNavigation<string>({
    rows: () => navKeys,
    key: (k) => k,
    // heads 1, rows 2, a row's body 3 (list §3)
    level: (k) => (k.charCodeAt(0) === 103 /* g */ ? 1 : k.charCodeAt(0) === 114 /* r */ ? 2 : 3),
    scrollTo: (i) => scrollToEntry(i),
    selected: () => {
      const last = lastOf(selection?.value.value);
      return last === undefined ? undefined : rowKey(last);
    },
  });

  // --- What shows (list §2): the column built from the groups, the folds, the open rows and the heights ---
  const build = () => {
    const fs = folded.value;
    const os = opened.value;
    groups = props.groups.value.filter((g) => g.rows.length > 0);
    // a body's height is kept while its row is open (scrolled away and back, it is where it was), dropped once closed
    for (const k of heights.keys()) if (!os.has(k)) heights.delete(k);
    layout.build({
      groups: groups.length,
      rows: (g) => groups[g].rows.length,
      folded: (g) => fs.has(groups[g].key),
      opened: (g, r) => {
        const row = groups[g].rows[r];
        return os.has(keyOf(row)) && opens(row);
      },
      headHeight: headH,
      rowHeight: rowH,
      detailHeight: (g, r) => heights.get(keyOf(groups[g].rows[r])) ?? rowH,
    });
    navKeys = [];
    shownRows = [];
    navIndex = new Map();
    groupOf = new Map();
    // the keyboard walks every entry, in order: its index is the entry's
    for (let k = 0; k < layout.count; k++) {
      const i = k;
      const g = groups[layout.group[i]];
      let key: string;
      if (layout.row[i] < 0) key = headKey(g.key);
      else if (layout.kinds[i] === DetailEntry) key = detailKey(keyOf(g.rows[layout.row[i]]));
      else {
        const rk = keyOf(g.rows[layout.row[i]]);
        shownRows.push(rk);
        groupOf.set(rk, g.key);
        key = rowKey(rk);
      }
      navIndex.set(key, k);
      navKeys.push(key);
    }
    isEmpty.set(groups.length === 0);
    groupCount.set(groups.length);
    setColumn();
  };
  /** The column's offsets to the window, placed at once (`building`: laid out by the caller, once). */
  const setColumn = () => {
    building = true;
    try {
      column.set(layout.column());
      win.update();
    } finally {
      building = false;
    }
  };

  bind(
    derive([props.groups, folded, opened], (g, f, o) => ({ g, f, o })),
    () => {
      const ask = asked;
      asked = undefined;
      const f = fold;
      if (f && ask && ask.key === f.key && ask.closing !== f.closing) {
        // the same group toggled back mid-fold: it plays back from where it is and ends as the list now is (list §1)
        for (const a of f.anims) a.reverse();
        build();
        return;
      }
      if (f) end(f, false);
      const anchor = takeAnchor();
      // a closing's reach is read from the column before the change
      const closing = ask?.closing ? closeReach(ask.key) : undefined;
      build();
      if (closing ? closeFold(ask!.key, closing) : ask && openFold(ask.key)) return;
      relayout(anchor);
      hover?.keepIf((k) => groupOf.has(k));
    },
  );

  // --- The DOM: the window's groups, their heads and rows, in screen order ---
  const sizes = observeResize(undefined, (es) => {
    // a body's new height moves the offsets after it in place; a head's or a row's builds the column anew
    const anchor = fold ? undefined : takeAnchor();
    let resized = false;
    let rebuild = false;
    for (const e of es) {
      const el = e.target as HTMLElement;
      const h = e.borderBoxSize?.[0]?.blockSize ?? el.getBoundingClientRect().height;
      if (!(h > 0)) continue;
      const d = el.dataset.detail;
      if (d !== undefined) {
        if (Math.abs((heights.get(d) ?? -1) - h) <= 0.5) continue;
        heights.set(d, h);
        const i = navIndex.get(detailKey(d));
        if (fold || i === undefined) rebuild = true;
        else resized = layout.resize(i, h) || resized;
      } else if (el.dataset.measure === 'head' && Math.abs(h - headH) > 0.5) {
        headH = h;
        rebuild = true;
      } else if (el.dataset.measure === 'row' && Math.abs(h - rowH) > 0.5) {
        rowH = h;
        rebuild = true;
      }
    }
    if (fold || !(resized || rebuild)) return;
    if (rebuild) build();
    else setColumn();
    relayout(anchor);
  });

  let measuredHead = false;
  let measuredRow = false;

  const makeBox = (g: ListGroup<R>, at: number): Box<R> => {
    const scope = owner.child();
    const group = new State(g);
    const place = new State(at);
    const el = document.createElement('div');
    el.className = classes.group;
    const body = document.createElement('div');
    body.className = classes.body;
    body.setAttribute('role', 'group');
    const rows = document.createElement('div');
    rows.className = classes.rows;
    body.append(rows);
    let head!: HTMLElement;
    runInScope(scope, () => {
      head = headView(g.key, group, place) as HTMLElement;
      head.dataset.entry = headKey(g.key);
      nav.row(headKey(g.key))(head);
    });
    body.setAttribute('aria-label', g.label);
    el.append(head, body);
    return { key: g.key, el, head, body, rows, scope, group, at: place, y: Number.NaN, h: Number.NaN };
  };
  const makeEntry = (key: string, item: R, box: Box<R>, detail: boolean): Entry<R> => {
    const scope = owner.child();
    const el = document.createElement('div');
    el.className = detail ? classes.detail : classes.row;
    el.dataset.entry = key;
    const record = detail ? new State(item) : undefined;
    runInScope(scope, () => {
      if (record) {
        // a treeitem a level under its row, so a tree's reading mode and keys reach it (list §3)
        el.setAttribute('role', 'treeitem');
        el.setAttribute('aria-level', '3');
        el.setAttribute('aria-posinset', '1');
        el.setAttribute('aria-setsize', '1');
        el.dataset.detail = keyOf(item);
        insert(el, props.detail!(record), null);
        nav.row(key)(el);
        sizes?.observe(el);
      } else {
        el.dataset.rowKey = keyOf(item);
        insert(el, rowView(item), null);
        nav.row(key)(el);
      }
    });
    box.rows.append(el);
    return { key, item, record, el, scope, box, at: 0, y: Number.NaN };
  };
  /** An element measured no longer: unobserved, and a head or row measured anew from the next one made. */
  const unmeasure = (el: HTMLElement) => {
    if (el.dataset.detail === undefined && el.dataset.measure === undefined) return;
    sizes?.unobserve(el);
    if (el.dataset.measure === 'head') measuredHead = false;
    else if (el.dataset.measure === 'row') measuredRow = false;
  };
  const dropEntry = (e: Entry<R>) => {
    unmeasure(e.el);
    e.scope.dispose();
    e.el.remove();
  };
  const dropBox = (b: Box<R>) => {
    unmeasure(b.head);
    b.scope.dispose();
    b.el.remove();
  };
  const translate = (el: HTMLElement, y: number) => {
    el.style.transform = `translateY(${y}px)`;
  };

  /**
   * The window laid out (no fold playing, or a fold setting up): its groups placed (each as tall as its head and rows),
   * its rows placed in their group's clip; what left the window dropped; screen order kept. A focus whose row folded
   * away or whose body closed goes to its head (list §3, dom §7). Not re-entered: it runs again once done.
   */
  let laying = false;
  let again = false;
  function render(carry?: string) {
    if (!content || (fold && carry === undefined)) return;
    if (laying) {
      again = true;
      return;
    }
    laying = true;
    let lost: Entry<R> | undefined;
    try {
      do {
        again = false;
        lost = renderOnce(content, carry) ?? lost;
      } while (again);
    } finally {
      laying = false;
    }
    if (lost !== undefined) refocus(lost);
  }
  const renderOnce = (box: HTMLElement, carry: string | undefined): Entry<R> | undefined => {
    const L = layout;
    const active = deepActiveElement(box.ownerDocument);
    const focused =
      active && box.contains(active) ? active.closest<HTMLElement>('[data-entry]')?.dataset.entry : undefined;
    box.style.height = `${L.total}px`;
    const lostEntry = focused === undefined ? undefined : entries.get(focused);
    const nextBoxes = spareBoxes;
    const next = spareEntries;
    nextBoxes.clear();
    next.clear();
    const lay = (i: number) => {
      const g = L.group[i];
      const grp = groups[g];
      let b = nextBoxes.get(grp.key);
      if (!b) {
        b = boxes.get(grp.key) ?? makeBox(grp, g);
        if (b.group.value !== grp) b.group.set(grp);
        if (b.at.value !== g) b.at.set(g);
        nextBoxes.set(grp.key, b);
        const y = L.offsets[L.heads[g]];
        const end = g + 1 < groups.length ? L.offsets[L.heads[g + 1]] : L.total;
        // by its top, not a transform: a sticky head reads its box's place in the layout, which a transform leaves
        if (b.y !== y) b.el.style.top = `${(b.y = y)}px`;
        if (b.h !== end - y && carry !== grp.key) {
          b.h = end - y;
          b.el.style.height = `${b.h}px`;
          b.body.style.top = `${headH}px`;
          b.body.style.height = `${b.h - headH}px`;
        }
      }
      if (L.kinds[i] === HeadEntry) return;
      const item = grp.rows[L.row[i]];
      const detail = L.kinds[i] === DetailEntry;
      const key = detail ? detailKey(keyOf(item)) : rowKey(keyOf(item));
      let e = next.get(key) ?? entries.get(key);
      if (e && e.item !== item) {
        // a row is made anew for a new record (tree §1); a body is kept and told it, or a field in it would go with
        // what was typed and its focus (list §1)
        e.item = item;
        if (e.record) e.record.set(item);
        else {
          dropEntry(e);
          e = undefined;
        }
      }
      if (!e) e = makeEntry(key, item, b, detail);
      else if (e.box !== b) {
        e.box = b;
        b.rows.append(e.el);
      }
      next.set(key, e);
      e.at = L.row[i];
      // a row's place in its group, whatever the window holds (list §3)
      const at = e.record ? undefined : e.el.firstElementChild;
      if (at) {
        const pos = String(L.row[i] + 1);
        const size = String(grp.rows.length);
        if (at.getAttribute('aria-posinset') !== pos) at.setAttribute('aria-posinset', pos);
        if (at.getAttribute('aria-setsize') !== size) at.setAttribute('aria-setsize', size);
      }
      const y = L.offsets[i] - L.offsets[L.heads[g]] - headH;
      if (e.y !== y) translate(e.el, (e.y = y));
    };
    const range = win.range.value;
    laid = range;
    const { first, last } = range;
    for (let i = first; i < last; i++) lay(i);
    // A focused row or body scrolled out of the window stays made where it is (its focus kept, list §3)
    if (focused !== undefined && !next.has(focused)) {
      const k = focused.charCodeAt(0) === 103 ? undefined : navIndex.get(focused);
      const i = k === undefined ? -1 : k;
      if (i >= 0 && i < L.count && L.kinds[i] !== HeadEntry && keyOfEntry(i) === focused) lay(i);
    }
    // A fold closing keeps its rows where they were until it ends (list §1).
    if (carry !== undefined) {
      const b = boxes.get(carry);
      if (b && !nextBoxes.has(carry)) nextBoxes.set(carry, b);
      for (const [k, e] of entries) if (e.box.key === carry && !next.has(k)) next.set(k, e);
    }
    for (const [k, e] of entries) if (next.get(k) !== e) dropEntry(e);
    for (const [k, b] of boxes) if (nextBoxes.get(k) !== b) dropBox(b);
    spareEntries = entries;
    spareBoxes = boxes;
    entries = next;
    boxes = nextBoxes;
    // a head and a row measured: the first of each made, another once it leaves
    if (sizes && !measuredHead)
      for (const b of nextBoxes.values()) {
        measuredHead = true;
        b.head.dataset.measure = 'head';
        sizes.observe(b.head);
        break;
      }
    if (sizes && !measuredRow)
      for (const e of next.values()) {
        if (e.record) continue;
        measuredRow = true;
        e.el.dataset.measure = 'row';
        sizes.observe(e.el);
        break;
      }
    // In screen order in the DOM (what a screen reader walks): only what is out of place moves.
    let at: Node | null = emptyLine ? emptyLine.nextSibling : box.firstChild;
    for (const b of nextBoxes.values()) {
      if (b.el === at) at = at.nextSibling;
      else box.insertBefore(b.el, at);
    }
    cursor.clear();
    for (const e of next.values()) {
      const parent = e.box.rows;
      const c = cursor.has(parent) ? cursor.get(parent)! : parent.firstChild;
      if (e.el === c) cursor.set(parent, c.nextSibling);
      else {
        parent.insertBefore(e.el, c);
        cursor.set(parent, e.el.nextSibling);
      }
    }
    markBlocks();
    lightHover();
    if (focused === undefined || next.has(focused)) return undefined;
    return lostEntry;
  };

  /**
   * The focus of an entry that left (dom §7), to a named place: a body closed to its row; a row folded away (or a body
   * with it) to its group's head; a row filtered out or removed (or a body with it) to the row now in its place in its
   * group, else, its group gone, to the list (its first entry, or the list itself when empty). One scrolled away is kept made, never
   * lost (`renderOnce`).
   */
  const refocus = (lost: Entry<R>) => {
    const kind = lost.key.charCodeAt(0);
    const key = keyOf(lost.item);
    if (kind === 103 /* g */) return;
    const row = navIndex.get(rowKey(key));
    if (row !== undefined) {
      if (kind === 100 /* d */) nav.focusIndex(row);
      return;
    }
    const g = groups.findIndex((x) => x.key === lost.box.key);
    if (g < 0) {
      // the list: its first entry, else the list itself (the tab stop)
      if (layout.count) nav.focusIndex(0);
      else content?.focus({ preventScroll: true });
      return;
    }
    const grp = groups[g];
    const to = folded.value.has(grp.key)
      ? navIndex.get(headKey(grp.key))
      : navIndex.get(rowKey(keyOf(grp.rows[Math.min(lost.at, grp.rows.length - 1)])));
    if (to !== undefined) nav.focusIndex(to);
  };

  /** The key of entry `i` (a row's or a body's; a head's). */
  const keyOfEntry = (i: number) => {
    const grp = groups[layout.group[i]];
    if (layout.kinds[i] === HeadEntry) return headKey(grp.key);
    const k = keyOf(grp.rows[layout.row[i]]);
    return layout.kinds[i] === DetailEntry ? detailKey(k) : rowKey(k);
  };

  /** Brings entry `i` into view (a row below the sticking head) and renders it before returning. */
  function scrollToEntry(i: number) {
    if (i < 0 || i >= layout.count) return;
    win.handle.scrollToIndex(i, layout.kinds[i] === HeadEntry ? 0 : headH);
  }

  // --- Folds (list §1): a group's rows come out of, or go back under, its head as one block; the groups below move
  // with them. Only a fold pressed plays; anything else is instant. ---
  const toggleGroup = (key: string) => {
    const s = new Set(folded.value);
    const closing = !s.has(key);
    if (closing) s.add(key);
    else s.delete(key);
    asked = { key, closing };
    folded.set(s);
    asked = undefined;
  };
  /** Where a fold of group `g` plays: its head on screen, the motion on; its clip's reach (px) and its timing. */
  const reach = (g: number, open: boolean): { L: number; t: FoldTiming } | undefined => {
    if (!content || typeof content.animate !== 'function') return undefined;
    const t = foldTiming(content, open);
    if (!t.duration) return undefined;
    const top = win.top.value;
    const bottom = top + viewHeight(win.height.value);
    const y = layout.offsets[layout.heads[g]];
    if (y < top || y >= bottom) return undefined;
    const end = g + 1 < groups.length ? layout.offsets[layout.heads[g + 1]] : layout.total;
    const L = Math.min(end - y - headH, bottom - y - headH);
    return L > 0 ? { L, t } : undefined;
  };
  const below = (key: string) => {
    const out: HTMLElement[] = [];
    let after = false;
    for (const b of boxes.values()) {
      if (after) out.push(b.el);
      else if (b.key === key) after = true;
    }
    return out;
  };
  function openFold(key: string): boolean {
    const g = groups.findIndex((x) => x.key === key);
    const r = g < 0 ? undefined : reach(g, true);
    if (!r) return false;
    render();
    const b = boxes.get(key);
    if (!b) return false;
    const o: KeyframeAnimationOptions = { duration: r.t.duration, easing: r.t.easing };
    const anims = [b.rows.animate([{ translate: `0 ${-r.L}px` }, { translate: '0 0' }], o)];
    for (const el of below(key)) anims.push(el.animate([{ translate: `0 ${-r.L}px` }, { translate: '0 0' }], o));
    start({ key, closing: false, anims });
    return true;
  }
  /** A closing of `key` read before the change: where its head was, whether it sticks, where it plays. */
  function closeReach(key: string) {
    const g = groups.findIndex((x) => x.key === key);
    const y = g < 0 ? 0 : layout.offsets[layout.heads[g]];
    const stuck = g >= 0 && y < win.top.value;
    return { y, stuck, r: g < 0 || stuck ? undefined : reach(g, false) };
  }
  function closeFold(key: string, { y, stuck, r }: ReturnType<typeof closeReach>): boolean {
    if (stuck) {
      // its head stuck at the top: the list scrolls back to it, or the groups after it would jump past the view
      render();
      scrollTo(y);
      return true;
    }
    if (!r || !boxes.has(key)) return false;
    render(key);
    const b = boxes.get(key)!;
    const o: KeyframeAnimationOptions = { duration: r.t.duration, easing: r.t.easing };
    const anims = [b.rows.animate([{ translate: '0 0' }, { translate: `0 ${-r.L}px` }], o)];
    for (const el of below(key)) anims.push(el.animate([{ translate: `0 ${r.L}px` }, { translate: '0 0' }], o));
    start({ key, closing: true, anims });
    return true;
  }
  /**
   * Scroll anchoring (list §2): the entry at the top of the view, and how far into it the view starts, before a change
   * (a body measured, a fold or a body opened by the host above the view); `relayout` keeps it there after.
   */
  function takeAnchor() {
    const t = win.top.value;
    if (t <= 0 || !layout.count) return undefined;
    const col = layout.offsets;
    const all = Interval.ofBounds(0, layout.count + 1);
    let a = SortedArray.findPredecessorIndexInInterval(col as unknown as SortedArray, t, all);
    if (a >= layout.count || col[a] > t) a--;
    if (a < 0) return undefined;
    return { key: keyOfEntry(a), head: headKey(groups[layout.group[a]].key), delta: t - col[a], top: t };
  }
  /** Lays out after a change, the anchor (if any) kept where it was in the view; its entry gone, its group's head. */
  function relayout(anchor: ReturnType<typeof takeAnchor>) {
    if (anchor) {
      const at = navIndex.get(anchor.key);
      const k = at ?? navIndex.get(anchor.head);
      if (k !== undefined) {
        const t = Math.max(0, layout.offsets[k] + (at === undefined ? 0 : anchor.delta));
        if (Math.abs(t - anchor.top) > 0.5) scrollTo(t);
      }
    }
    render();
  }
  const scrollTo = (t: number) => {
    if (viewport) viewport.scrollTop = t;
    win.top.offer(t);
    flushFrame();
    flush();
  };
  const start = (f: Fold) => {
    fold = f;
    f.anims[0].finished.then(
      () => end(f, true),
      () => {},
    );
  };
  function settle() {
    if (fold) end(fold, true);
  }
  function end(f: Fold, lay: boolean) {
    if (fold !== f) return;
    fold = undefined;
    for (const a of f.anims) a.cancel();
    if (!lay) return;
    const anchor = takeAnchor();
    build();
    relayout(anchor);
  }
  onCleanup(() => {
    if (fold) for (const a of fold.anims) a.cancel();
    fold = undefined;
  });

  // --- A head (list §1) ---
  const headView = (key: string, group: ReadonlyState<ListGroup<R>>, at: ReadonlyState<number>) => (
    <ListHead
      label={derive(group, (g) => g.label)}
      count={derive(group, (g) => String(g.count ?? g.rows.length))}
      open={derive(folded, (s) => !s.has(key))}
      at={at}
      of={groupCount}
      onToggle={() => toggleGroup(key)}
    />
  );

  // --- A row (list §1, §3) ---
  const toggleRow = (key: string) => {
    const was = opened.value.has(key);
    const s = props.openMany ? new Set(opened.value) : new Set<string>();
    if (was) s.delete(key);
    else s.add(key);
    opened.set(s);
  };
  const pick = (key: string, e: MouseEvent | KeyboardEvent) => {
    selection?.fromPointer(e, key);
  };
  function rowView(item: R) {
    const key = keyOf(item);
    const v = props.render(item);
    const open = opens(item) ? derive(opened, (s) => s.has(key)) : undefined;
    const menu = (e: Event, at?: { x: number; y: number }) => {
      if (!props.onMenu) return;
      e.preventDefault();
      const el = e.currentTarget as HTMLElement;
      const r = el.getBoundingClientRect();
      props.onMenu(item, at ?? { x: r.left, y: r.bottom }, el);
    };
    // the row's toggle (`TreeNavigation` clicks it for → and ←): a press opens or closes without pressing the row
    const chevron = open ? <FoldChevron onToggle={() => toggleRow(key)} /> : null;
    return (
      <ViewRow
        role="treeitem"
        class={classes.item}
        aria-level="2"
        aria-expanded={open ? derive(open, String) : undefined}
        aria-selected={selection ? derive(selection.value, (s) => String(s.has(key))) : undefined}
        data-muted={v.muted === undefined ? undefined : derive(held(v.muted, false), (m) => (m ? '' : undefined))}
        data-lit={v.lit === undefined ? undefined : derive(held(v.lit, false), (m) => (m ? '' : undefined))}
        icon={v.icon}
        label={v.label}
        description={v.description}
        trailing={v.trailing !== undefined || chevron ? [v.trailing ?? null, chevron] : undefined}
        onClick={(e: MouseEvent) => {
          // the focus on the pressed row, its ring hidden (list §3); a press on a control in it leaves the focus there
          const row = e.currentTarget as HTMLElement;
          const on = e.target instanceof Element ? e.target.closest(RowControls) : row;
          if (on === row) row.focus({ preventScroll: true });
          pick(key, e);
        }}
        onDblClick={() => {
          if (props.onActivate) props.onActivate(item);
          else if (open) toggleRow(key);
        }}
        onContextMenu={(e: MouseEvent) => menu(e, { x: e.clientX, y: e.clientY })}
        onKeyDown={(e: KeyboardEvent) => {
          if (e.target !== e.currentTarget) return;
          if (e.key === 'Enter') {
            e.preventDefault();
            if (props.onActivate) props.onActivate(item);
            else pick(key, e);
          } else if (e.key === ' ') {
            e.preventDefault();
            pick(key, e);
          } else if (e.key === 'ContextMenu' || (e.key === 'F10' && e.shiftKey)) menu(e);
        }}
      />
    );
  }

  // --- Members as one block (list §3): each member's place in its run among the entries as shown (`data-block`) ---
  function markBlocks() {
    const members = selection?.value.value;
    if (!members) return;
    const L = layout;
    const memberAt = (i: number) => {
      if (i < 0 || i >= L.count || L.kinds[i] !== RowEntry) return false;
      return members.has(keyOf(groups[L.group[i]].rows[L.row[i]]));
    };
    const { first, last } = win.range.value;
    for (let i = first; i < last; i++) {
      if (L.kinds[i] !== RowEntry) continue;
      const k = keyOf(groups[L.group[i]].rows[L.row[i]]);
      const item = entries.get(rowKey(k))?.el.firstElementChild;
      if (!item) continue;
      let at: string | null = null;
      if (members.has(k)) {
        const up = memberAt(i - 1);
        const down = memberAt(i + 1);
        at = up && down ? 'middle' : up ? 'last' : down ? 'first' : null;
      }
      if (item.getAttribute('data-block') === at) continue;
      if (at === null) item.removeAttribute('data-block');
      else item.setAttribute('data-block', at);
    }
  }
  if (selection) bind(selection.value, () => markBlocks());

  // --- The hovered row (list §3): written on a pointer over a row (only when it changes), read back to light it ---
  let lit: Element | undefined;
  function lightHover() {
    const key = props.hovered?.value;
    const el = (key === undefined ? undefined : entries.get(rowKey(key))?.el.firstElementChild) ?? undefined;
    if (el === lit) return;
    lit?.removeAttribute('data-hover');
    el?.setAttribute('data-hover', '');
    lit = el;
  }
  if (props.hovered) bind(props.hovered, () => lightHover());
  if (hover) onCleanup(() => hover.release());

  props.ref?.({
    scrollToRow(key) {
      const g = groupOf.get(key) ?? groups.find((x) => x.rows.some((r) => keyOf(r) === key))?.key;
      if (g === undefined) return;
      if (folded.value.has(g)) {
        const s = new Set(folded.value);
        s.delete(g);
        folded.set(s);
      }
      const k = navIndex.get(rowKey(key));
      if (k !== undefined) scrollToEntry(k);
    },
  });

  const emptyText = held(props.empty, 'Nothing to show');
  return (
    <ScrollArea
      class={props.class ? `${classes.list} ${props.class}` : classes.list}
      contentClass={classes.content}
      edge={props.edge}
      fade={false}
      viewportRef={(el) => {
        viewport = el;
        win.attach(el);
      }}
      role="tree"
      aria-label={props['aria-label']}
      aria-multiselectable={selection ? 'true' : undefined}
      ref={(el: HTMLElement) => {
        content = el;
        emptyLine = (
          <div class={classes.empty} hidden={derive(isEmpty, (e) => !e)}>
            {emptyText}
          </div>
        ) as HTMLElement;
        el.prepend(emptyLine);
        // Mod+A and Escape are the selection's (selection §1); an Escape with nothing selected goes on (keys K2)
        on<KeyboardEvent>(el, 'keydown', (e) => {
          el.removeAttribute('data-pressed');
          // the list's keys from the list or a head or row itself, never from a body (its own, or a control in it) or a
          // control in a row (a trailing button): an Escape there is theirs
          const at = e.target as Element;
          if (at !== el && (at.getAttribute('role') !== 'treeitem' || at.hasAttribute('data-detail'))) return;
          if (!selection?.fromKey(e)) return;
          e.preventDefault();
          e.stopPropagation();
        });
        // a pointer press: the focus it moves is the pressed row's, its ring hidden until a key (list §3)
        let pressing = false;
        on(el, 'pointerdown', () => {
          pressing = true;
          el.setAttribute('data-pressed', '');
        });
        on(el.ownerDocument, 'pointerup', () => (pressing = false), { capture: true });
        on(el.ownerDocument, 'pointercancel', () => (pressing = false), { capture: true });
        // a Shift press on a row extends the selection, not the page's text (selection §1)
        on<MouseEvent>(el, 'mousedown', (e) => {
          if (!e.shiftKey || e.button !== 0 || !(e.target instanceof Element)) return;
          const row = e.target.closest('[role="treeitem"]');
          if (row && e.target.closest(RowControls) === row) e.preventDefault();
        });
        // Tab into the list (not a press, not a move inside it) rings the last member when one is shown (list §3)
        on<FocusEvent>(el, 'focusin', (e) => {
          const from = e.relatedTarget;
          if ((from instanceof Node && el.contains(from)) || pressing) return;
          el.removeAttribute('data-pressed');
          const last = lastOf(selection?.value.value);
          const k = last === undefined ? undefined : navIndex.get(rowKey(last));
          const at = (e.target as HTMLElement).closest<HTMLElement>('[data-tree-key]')?.dataset.treeKey;
          if (k === undefined || at === undefined || at === rowKey(last!)) return;
          e.stopImmediatePropagation();
          nav.focusIndex(k);
        });
        if (hover) {
          on<PointerEvent>(el, 'pointerover', (e) => hover.over(e.target as Element | null));
          on(el, 'pointerleave', () => hover.leave());
        }
        nav.tree(el);
        render();
      }}
    />
  );
}

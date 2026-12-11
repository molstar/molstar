/** @jsxImportSource @molstar/ui/dom */

/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

import { derive, type ReadonlyState } from '@molstar/core/reactive';
import {
  type Child,
  DomHost,
  For,
  observeResize,
  on,
  onCleanup,
  restartable,
  setAttr,
  watch,
} from '../../dom/index.js';
import type { ListSelection } from '../../selection/list-selection.js';
import { ScrollArea } from '../scroll-area/scroll-area.js';
import { classes } from './_generated/virtual-list.module.css.js';
import { listWindow, revealMs, type VirtualListHandle } from './list-window.js';
import { insertedRun } from './window.js';

export { DefaultRowHeight, type VirtualListHandle } from './list-window.js';

/** The rows a list in a part's body always has room for (`listHeight`). */
export const ListLeastRows = 7;

/**
 * The height (a CSS length) of a virtual list in a body that scrolls (styles §8.4, one scroll): as tall as its `count`
 * rows (`--msui-row` each), at most half its part (a `ViewSplit` part, a size container: the list grows with the
 * inspector), never under `ListLeastRows` rows; past that the list scrolls itself (its window needs a bound).
 */
export function listHeight(count: number): string {
  const rows = `calc(${Math.max(1, count)} * var(--msui-row))`;
  return `min(${rows}, max(calc(${ListLeastRows} * var(--msui-row)), 50cqh))`;
}

/**
 * A long list that renders only what is on screen (and a screenful around it, at least `overscan` rows): rows of
 * one height (a row, `--msui-row`, by default), in a `ScrollArea`. A tree is a list here too: its shown nodes,
 * flattened (`flattenTree`), so 5,000 cells cost what 40 do, expanding one only recomputes the list, and scrolling swaps
 * a few rows. Rows are keyed: one that stays in the window keeps its nodes while its item is the same value
 * (`keepRows`), so it should follow its own record (by id) for changes. The window is `listWindow`'s (list-window.ts).
 *
 * Rows are of one height, measured: the window's height over its rows, read from a `ResizeObserver` entry (no layout
 * read). `rowHeight` holds until the first rows lay out, so rows a host makes taller (a touch layout) need nothing.
 * What would make a row taller goes elsewhere: an inline menu to a popover, a body opened under a row to a `GroupedList`
 * (`components/list`, rows of their own heights on this window's `offsets`); a tree's extra lines (Show all, Loading…)
 * are rows of their own.
 */
/** What in a row is a control of its own (a press on it is the control's, not the row's; a label is its field's). */
const RowControls = 'button, [tabindex], input, select, textarea, a[href], [contenteditable], label';

export function VirtualList<T, K = unknown>(props: {
  items: ReadonlyState<readonly T[]>;
  /**
   * An item's key: a row stays its item's while the key stays in the list. Not `key`: the JSX runtime keeps `key` for
   * itself (the compiler passes it apart), so a component never gets it.
   */
  itemKey: (item: T) => K;
  /**
   * The selection its rows show and the grammar they go through (selection §1, as a tree's: tree §1): the list
   * `aria-multiselectable`, each row (the element `children` returns) `aria-selected`; a press on a row is
   * `fromPointer` (one listener, on the window), the row pressed focused (Shift and Mod too), Mod+A and Escape
   * `fromKey`. On a focused row ↑↓ move the focus a row (scrolled into view), Home and End to the ends; Shift+↑↓,
   * Shift+Home and Shift+End range to the row moved to (`extendFrom`). One Tab stop: the row last focused, else the last
   * member, else the first; Tab into the list rings the last member when one is shown. A row `aria-disabled` takes no
   * press, and no range when the selection names it (`ListSelectionOptions.disabled`, the app's: selection §1); a row
   * `data-lit` (lit from elsewhere: a hover on the canvas) takes the lit step (`--msui-control-lit`).
   */
  selection?: ListSelection<K>;
  /** A row's height (px) until the first rows lay out (default 24, `--msui-row`); measured from then on. */
  rowHeight?: number;
  overscan?: number;
  children: (item: T) => Child;
  class?: string;
  /** Reaches into its parent's side padding (`ScrollArea`'s `edge`): a list that fills a panel. */
  edge?: boolean;
  /** The rows' container's role: with a `selection`, `listbox` by default. */
  role?: string;
  /** The list's name: required with a `selection` (a focusable widget; warned about without one). */
  'aria-label'?: string;
  /** The element that holds the rows (the one with `role`): a tree binds its keyboard there (`TreeNavigation`). */
  contentRef?: (el: HTMLElement) => void;
  ref?: (list: VirtualListHandle) => void;
  /**
   * Rows inserted in one run (a tree's node opened, its children loaded) grow in (reset.css' `data-reveal`), the rows
   * below gliding down, as a tree's rows open. Any other change, and a scroll, is instant.
   */
  reveal?: boolean;
  /**
   * Each row says its place in the whole list (`aria-posinset`, `aria-setsize` on its element), not in the window: a
   * flat list's options (a listbox). A tree's rows say their place among their siblings themselves (`flattenTree`).
   */
  positions?: boolean;
}) {
  let windowEl: HTMLElement | undefined;
  // A reveal (`reveal`): the keys of the run inserted, whose rows grow in as they are made; the rows' height is not
  // measured meanwhile (a growing row is not a row's height). It ends after its time, or at a scroll.
  const entering = new Set<unknown>();
  const grown: Element[] = [];
  let revealing = false;
  function endReveal() {
    if (!revealing) return;
    revealing = false;
    revealEnd.cancel();
    entering.clear();
    for (const el of grown) el.removeAttribute('data-reveal');
    grown.length = 0;
  }
  // Held while the list is paused (dom §6), so a hidden list ends its reveal when it shows again.
  const revealEnd = restartable(endReveal);
  const list = listWindow({
    items: props.items,
    rowHeight: props.rowHeight,
    overscan: props.overscan,
    onScroll: () => endReveal(),
  });
  const { rowHeight } = list;
  // Compared where the rows are cut (`range`, read before the rows are made), with the rows last cut.
  const keyOf = (item: T): unknown => props.itemKey(item);
  let laid: readonly T[] = [];
  const noteRun = (rows: readonly T[]) => {
    if (!props.reveal || rows === laid) return;
    const run = insertedRun(laid, rows, keyOf);
    laid = rows;
    if (!run) return;
    endReveal();
    const ms = revealMs(windowEl);
    if (!ms) return;
    for (let i = run.at; i < run.at + run.count; i++) entering.add(keyOf(rows[i]));
    revealing = true;
    revealEnd.start(ms);
  };
  onCleanup(endReveal);
  const range = derive(
    [props.items, list.range, rowHeight],
    (rows, w, rh) => {
      noteRun(rows);
      return { items: rows, first: Math.min(w.first, rows.length), last: Math.min(w.last, rows.length), rh };
    },
    (a, b) => a.items === b.items && a.first === b.first && a.last === b.last && a.rh === b.rh,
  );
  const shown = derive(range, (r) => r.items.slice(r.first, r.last));
  props.ref?.(list.handle);
  // The selection (`selection`): each row's key by its element, a press read by one listener on the window.
  const selection = props.selection;
  // A list that selects is a focusable widget (a listbox by default): it needs a name
  if (selection && !props['aria-label'])
    console.warn('VirtualList: a list with a selection has no name (`aria-label`); a screen reader reads it unnamed.');
  const rowKeys = new WeakMap<Element, K>();
  // A member's place in its run of members among the items (`data-block`: first, middle, last; none alone), so a run is
  // one block (tree §1's drawing) whatever the window's DOM holds. The index by key is made once per items.
  let indexed: readonly T[] | undefined;
  let indexOfKey = new Map<K, number>();
  const indexOf = (items: readonly T[], key: K) => {
    if (indexed !== items) {
      indexed = items;
      indexOfKey = new Map();
      for (let i = 0; i < items.length; i++) indexOfKey.set(props.itemKey(items[i]), i);
    }
    return indexOfKey.get(key);
  };
  const blockOf = (items: readonly T[], members: ReadonlySet<K>, key: K): string | false => {
    if (!members.has(key)) return false;
    const i = indexOf(items, key);
    if (i === undefined) return false;
    const up = i > 0 && members.has(props.itemKey(items[i - 1]));
    const down = i + 1 < items.length && members.has(props.itemKey(items[i + 1]));
    return up && down ? 'middle' : up ? 'last' : down ? 'first' : false;
  };
  // Each made row's element by its key: where a key's move puts the focus.
  const rowEls = new Map<K, HTMLElement>();
  // --- One Tab stop (selection §1, as a tree's: tree §1) ---
  // With the focus in the list, the row last focused (the arrows' cursor: Tab leaves from it); with the focus out, the
  // last member shown (where Tab comes in), else the row last focused, else the first: `tabindex="0"`, the others -1;
  // while that row is not made (scrolled away), the list itself is the stop and gives the focus on to it.
  let content: HTMLElement | undefined;
  let active: K | undefined;
  let stopEl: HTMLElement | undefined;
  /** The stop's key, as of the last change of the rows, the members or the focus. */
  let stop: K | undefined;
  /** The last member among the rows, if any is shown. */
  const lastMember = (items: readonly T[]) => {
    let last: K | undefined;
    for (const k of selection!.value.value) if (indexOf(items, k) !== undefined) last = k;
    return last;
  };
  const focusWithin = () => !!content?.contains(content.ownerDocument.activeElement);
  const stopKey = (inside = focusWithin()) => {
    const items = props.items.value;
    const cursor = active !== undefined && indexOf(items, active) !== undefined ? active : undefined;
    const last = (inside ? cursor : undefined) ?? lastMember(items) ?? cursor;
    return last ?? (items.length ? props.itemKey(items[0]) : undefined);
  };
  const syncStop = (inside?: boolean) => {
    const key = (stop = stopKey(inside));
    const el = key === undefined ? undefined : rowEls.get(key);
    if (el !== stopEl) {
      if (stopEl) stopEl.tabIndex = -1;
      if (el) el.tabIndex = 0;
      stopEl = el;
    }
    if (content) content.tabIndex = el || key === undefined ? -1 : 0;
  };
  /** Focuses the row `key`, scrolled into view (rendered) first. */
  const focusRow = (key: K) => {
    const i = indexOf(props.items.value, key);
    if (i === undefined) return;
    list.handle.scrollToIndex(i);
    rowEls.get(key)?.focus({ preventScroll: true });
  };
  // A press under way, until its click (a touch sends its mousedown and focus after its pointerup), a key, a cancel or
  // the focus leaving the list: the focus it moves is the pressed one's, never sent on to the stop.
  let pressing = false;
  /**
   * A focus coming onto the list itself from outside (a Tab while the stop's row is not made; not a press) goes on to
   * the stop's row (the last member, else the cursor, else the first). A row given the focus directly (a Tab to the
   * stop, a menu or the window giving it back) keeps it and becomes the cursor; a control in a row keeps its focus.
   */
  const focusIn = (e: FocusEvent) => {
    const from = e.relatedTarget;
    const entering = e.target === content && !(from instanceof Node && content.contains(from)) && !pressing;
    const at = e.target instanceof Element && rowKeys.has(e.target) ? (rowKeys.get(e.target) as K) : undefined;
    if (at !== undefined) active = at;
    if (entering) {
      const to = stopKey(false);
      if (to !== undefined) {
        active = to;
        focusRow(to);
      }
    }
    syncStop(true);
  };
  /** The focus leaving the list: the stop is where Tab comes back in. */
  const focusOut = (e: FocusEvent) => {
    const to = e.relatedTarget;
    if (to instanceof Node && content!.contains(to)) return;
    pressing = false;
    syncStop(false);
  };
  const member = (row: Element, key: K) => {
    rowKeys.set(row, key);
    if (row instanceof HTMLElement) {
      rowEls.set(key, row);
      // the stop's row made: it takes the stop from the list
      row.tabIndex = key === stop ? 0 : -1;
      if (key === stop && row !== stopEl) {
        if (stopEl) stopEl.tabIndex = -1;
        stopEl = row;
        if (content) content.tabIndex = -1;
      }
      onCleanup(() => {
        if (rowEls.get(key) === row) rowEls.delete(key);
        if (stopEl === row) stopEl = undefined;
        // a focused row leaving (scrolled away, filtered out) gives the focus to the list: its next key moves from the
        // stop (dom §7); made again (a new value under its key), the focus goes back to its new element once made
        const doc = row.ownerDocument;
        if (content && row.contains(doc.activeElement)) {
          const list = content;
          list.tabIndex = 0;
          list.focus({ preventScroll: true });
          DomHost.queueMicrotask(() => {
            if (doc.activeElement !== list) return;
            const again = rowEls.get(key);
            if (again?.isConnected) again.focus({ preventScroll: true });
          });
        }
        // the list the stop while its row is not made
        if (content && !stopEl) content.tabIndex = 0;
      });
    }
    const members = selection!.value;
    watch([members, props.items], () => {
      setAttr(row, 'aria-selected', String(members.value.has(key)));
      setAttr(row, 'data-block', blockOf(props.items.value, members.value, key));
    });
  };
  const press = (windowEl: HTMLElement) => (e: MouseEvent) => {
    let row = e.target instanceof Element ? e.target : null;
    while (row && row.parentElement !== windowEl) row = row.parentElement;
    if (!row || !rowKeys.has(row) || row.getAttribute('aria-disabled') === 'true') return;
    if (!selection!.fromPointer(e, rowKeys.get(row) as K)) return;
    // the cursor on the row pressed, Shift and Mod too (selection §1: the arrows move from it); a Shift press's focus
    // is not the browser's (its mousedown's default is not done). A press on a control in the row keeps its focus.
    const control = e.target instanceof Element ? e.target.closest(RowControls) : null;
    if (row instanceof HTMLElement && (!control || control === row || !row.contains(control)))
      row.focus({ preventScroll: true });
  };
  /**
   * A key on a focused row (selection §1): ↑↓ a row, Home and End to the ends, the row moved to scrolled into view
   * (rendered) and focused; with Shift (↑↓, Home, End) ranges to it (`extendFrom`: from the anchor, else from the row
   * left). A key on a control in a row is the control's.
   */
  const rowKey = (e: KeyboardEvent) => {
    // a key another handler took (the row's own) is not the list's
    if (
      e.defaultPrevented ||
      e.altKey ||
      e.ctrlKey ||
      e.metaKey ||
      !(e.target instanceof Element) ||
      !(rowKeys.has(e.target) || e.target === content)
    )
      return false;
    const items = props.items.value;
    // on the list itself (its focused row left): from the stop
    const from = e.target === content ? stopKey() : (rowKeys.get(e.target) as K);
    const at = from === undefined ? undefined : indexOf(items, from);
    if (at === undefined) return false;
    const to =
      e.key === 'ArrowDown'
        ? at + 1
        : e.key === 'ArrowUp'
          ? at - 1
          : e.key === 'Home'
            ? 0
            : e.key === 'End'
              ? items.length - 1
              : -2;
    if (to === -2) return false;
    if (to < 0 || to >= items.length) return true;
    const key = props.itemKey(items[to]);
    // already there: a Shift+Home or End still ranges from the anchor (selection §1), the focus where it is
    if (to === at) {
      if (e.shiftKey && (e.key === 'Home' || e.key === 'End')) selection!.extendFrom(from, key, true);
      return true;
    }
    list.handle.scrollToIndex(to);
    rowEls.get(key)?.focus({ preventScroll: true });
    if (e.shiftKey) selection!.extendFrom(from, key, e.key === 'Home' || e.key === 'End');
    return true;
  };
  return (
    <ScrollArea
      class={`${classes.list} ${props.class ?? ''}`}
      contentClass={classes.content}
      edge={props.edge}
      fade={false}
      viewportRef={(el) => list.attach(el)}
      role={props.role ?? (selection ? 'listbox' : undefined)}
      aria-label={props['aria-label']}
      aria-multiselectable={selection ? 'true' : undefined}
      ref={(el: HTMLElement) => {
        // A row's moves (`rowKey`); Mod+A and Escape are the selection's; an Escape with nothing selected goes on (keys K2)
        if (selection) {
          on<KeyboardEvent>(el, 'keydown', (e) => {
            if (rowKey(e)) return e.preventDefault();
            if (!selection.fromKey(e)) return;
            e.preventDefault();
            e.stopPropagation();
          });
          content = el;
          on<FocusEvent>(el, 'focusin', focusIn);
          on<FocusEvent>(el, 'focusout', focusOut);
          on(el, 'pointerdown', () => (pressing = true));
          const released = () => (pressing = false);
          on(el.ownerDocument, 'click', released, { capture: true });
          on(el, 'keydown', released, { capture: true });
          on(el.ownerDocument, 'pointercancel', released, { capture: true });
          watch([props.items, selection.value], () => syncStop());
        }
        props.contentRef?.(el);
      }}
      style={{
        height: derive([props.items, rowHeight], (items, rh) => `${items.length * rh}px`),
        // The skeleton's row height (virtual-list.module.css): what the browser uncovers before the rows are made.
        '--msui-virtual-row': derive(rowHeight, (rh) => `${rh}px`),
      }}
    >
      <div
        class={classes.window}
        style={{ transform: derive(range, (r) => `translateY(${r.first * r.rh}px)`) }}
        ref={(el: HTMLElement) => {
          windowEl = el;
          if (selection) {
            on<MouseEvent>(el, 'click', press(el));
            // a Shift press extends the selection, not the page's text (selection §1): no text selected on its rows
            on<MouseEvent>(el, 'mousedown', (e) => {
              if (!e.shiftKey || e.button !== 0 || !(e.target instanceof Element)) return;
              let row: Element | null = e.target;
              while (row && row.parentElement !== el) row = row.parentElement;
              // on the row itself or its words, not a control in it (a field keeps its caret, a button its focus)
              const control = e.target.closest(RowControls);
              if (row && (!control || control === row || !row.contains(control))) e.preventDefault();
            });
          }
          // The rows' height: the window's over the rows made (not the rows planned: `For` time-slices new rows, and
          // a window with fewer than planned would read short), from the observer's entry (after layout, nothing read).
          observeResize(el, (entries) => {
            const h = entries[entries.length - 1].contentRect.height;
            const count = el.childElementCount;
            if (count <= 0 || h <= 0 || revealing) return;
            list.setRowHeight(h / count);
          });
          // Each row's place in the whole list, in window order (the rows are in it in order).
          if (props.positions)
            watch([range, shown], () => {
              const r = range.value;
              const total = String(r.items.length);
              let i = r.first;
              for (const row of el.children) {
                setAttr(row, 'aria-posinset', String(++i));
                setAttr(row, 'aria-setsize', total);
              }
            });
        }}
      >
        <For each={shown} by={props.itemKey}>
          {(item) => {
            const row = props.children(item);
            if (selection && row instanceof Element) member(row, keyOf(item) as K);
            if (entering.size && row instanceof Element && entering.has(keyOf(item))) {
              row.setAttribute('data-reveal', '');
              grown.push(row);
            }
            return row;
          }}
        </For>
      </div>
    </ScrollArea>
  );
}

export { type FilteredNode, type FilterTreeOptions, filterTree } from './filter-tree.js';

/** A shown node of a tree, flattened: its depth (0 at the roots) and its place among its siblings. */
export interface FlatNode<N> {
  readonly node: N;
  readonly depth: number;
  /** Where it is among its siblings (1-based) and how many they are: `aria-posinset`, `aria-setsize`. */
  readonly posinset: number;
  readonly setsize: number;
}

/** A tree's shown nodes as a list (depth first, children of the expanded ones), each with its depth and place. */
export function flattenTree<N>(
  roots: readonly N[],
  children: (node: N) => readonly N[] | undefined,
  expanded: (node: N) => boolean,
): FlatNode<N>[] {
  const out: FlatNode<N>[] = [];
  const walk = (nodes: readonly N[], depth: number) => {
    for (let i = 0; i < nodes.length; i++) {
      const node = nodes[i];
      out.push({ node, depth, posinset: i + 1, setsize: nodes.length });
      const kids = children(node);
      if (kids?.length && expanded(node)) walk(kids, depth + 1);
    }
  };
  walk(roots, 0);
  return out;
}

/**
 * Keeps a flattened list's rows by key: a row the same as the one before it under its key (`same`) is that object
 * again, so a keyed list (`VirtualList`, `For`) keeps its nodes and scope and only the rows that changed render anew.
 * Call it on each new list; it remembers the last.
 */
export function keepRows<R>(key: (row: R) => unknown, same: (a: R, b: R) => boolean): (rows: readonly R[]) => R[] {
  let kept = new Map<unknown, R>();
  return (rows) => {
    const next = new Map<unknown, R>();
    const out = rows.map((row) => {
      const k = key(row);
      const old = kept.get(k);
      const r = old !== undefined && same(old, row) ? old : row;
      next.set(k, r);
      return r;
    });
    kept = next;
    return out;
  };
}

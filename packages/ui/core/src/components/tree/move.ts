/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

import { announce, DomHost, frames, on, requireScope } from '../../dom/index.js';
import type { MenuItem } from '../context-menu/context-menu.js';
import { placeFloat } from '../popover/place.js';
import { classes as tip } from '../tooltip/_generated/tooltip.module.css.js';
import { RowControls } from './row.js';
import type { TreeProps } from './tree.js';

// Rows moved between rows of a tree (tree §5): a drag with its marks, the keyboard's Move to… and Alt+↑ ↓.

/** Where rows go, by the target row: before it, after it (its siblings), or into it (its children). */
export type TreeDropWhere = 'before' | 'after' | 'into';

/** The words of a move (English by default). */
export interface TreeMoveLabels {
  /** The row menu's submenu of targets. */
  moveTo: string;
  before: string;
  into: string;
  after: string;
  /** Move to… greyed: no row takes the rows. */
  nowhere: string;
  /** Why it is greyed. */
  noTarget: string;
  /**
   * What a keyboard move says once it lands, by the moved rows' names and the target's ("Moved Page 2 after Page 3").
   */
  moved: (rows: readonly string[], target: string, where: TreeDropWhere) => string;
}

export const DefaultTreeMoveLabels: TreeMoveLabels = {
  moveTo: 'Move to…',
  before: 'Before',
  into: 'Into',
  after: 'After',
  nowhere: 'No place to move to',
  noTarget: 'No other row takes these rows',
  moved: (rows, target, where) => `Moved ${rows.length === 1 ? rows[0] : `${rows.length} rows`} ${where} ${target}`,
};

/** Rows moved between rows of a tree (tree §5): the app says where they may go and moves them. */
export interface TreeMove<R> {
  /** Why `rows` cannot go there (the refusal's reason, shown at the pointer), or undefined where they can. */
  can(rows: readonly R[], target: R, where: TreeDropWhere): string | undefined;
  /** Moves them: one call a drop (the host sets the rows). */
  move(rows: readonly R[], target: R, where: TreeDropWhere): void;
  /** A row's name in Move to… (default: the drawn row's label, else its key): a cheap read, never a row drawn. */
  labelOf?(row: R): string;
  labels?: Partial<TreeMoveLabels>;
}

/** What a tree adds to a row's menu (`onMenu`). */
export interface TreeMenuMore {
  /** Move to… (tree §5): a submenu of the rows that take the row, each of before, into and after. */
  readonly move?: MenuItem;
}

/** What the tree gives its move, beyond its props. */
export interface TreeMoveContext<R> {
  /** The rows as laid out (the window's list). */
  rows(): readonly R[];
  rowHeight(): number;
  /** A row's element as made now (its wrapper), if it is in the window. */
  elementOf(key: string): HTMLElement | undefined;
  /** Opens a folded row (a drag resting on it): the tree's toggle, its fold played. */
  open(row: R): void;
  /** Focuses the row at an index (a keyboard move's row, once the host moved it). */
  focus(index: number): void;
  /** A drag began: the scroll the press kept is no longer the press's (the edges scroll it). */
  began(): void;
}

/** How far a press moves before it is a drag, not a click (CSS pixels): the click slop. */
const SlopPx = 4;
/** How long a drag rests on a folded row before it opens (spring-loaded folders). */
export const OpenDelayMs = 600;
/** The band at the viewport's top and bottom that scrolls under a drag, and the most it scrolls a frame (px). */
const EdgePx = 24;
const EdgeStepPx = 12;
/** How long a keyboard move waits for the host's rows before its focus is no longer followed. */
const FollowMs = 1000;

/** A row's index after its subtree: its descendants are the rows after it deeper than it. */
function subtreeEnd<R>(rows: readonly R[], i: number, levelOf: (row: R) => number): number {
  const level = levelOf(rows[i]);
  let j = i + 1;
  while (j < rows.length && levelOf(rows[j]) > level) j++;
  return j;
}

/** The keys of the moving rows and everything under them among `rows`: no target (a row is not moved into itself). */
export function movingOut<R>(
  rows: readonly R[],
  moving: readonly R[],
  keyOf: (row: R) => string,
  levelOf: (row: R) => number,
): Set<string> {
  const keys = new Set(moving.map(keyOf));
  const out = new Set<string>();
  for (let i = 0; i < rows.length; i++) {
    if (!keys.has(keyOf(rows[i]))) continue;
    const end = subtreeEnd(rows, i, levelOf);
    for (let j = i; j < end; j++) out.add(keyOf(rows[j]));
    i = end - 1;
  }
  return out;
}

/**
 * Alt+↑ and Alt+↓ (tree §5): before the sibling above, after the sibling below (its subtree skipped); none at the ends
 * of the row's parent.
 */
export function siblingMove<R>(
  rows: readonly R[],
  i: number,
  dir: -1 | 1,
  levelOf: (row: R) => number,
): { index: number; where: TreeDropWhere } | undefined {
  const level = levelOf(rows[i]);
  if (dir < 0) {
    let j = i - 1;
    while (j >= 0 && levelOf(rows[j]) > level) j--;
    return j >= 0 && levelOf(rows[j]) === level ? { index: j, where: 'before' } : undefined;
  }
  const j = subtreeEnd(rows, i, levelOf);
  return j < rows.length && levelOf(rows[j]) === level ? { index: j, where: 'after' } : undefined;
}

/** A row's place: its parent's key ('' at the root) and its index among its siblings; undefined when not shown. */
function placeOf<R>(rows: readonly R[], key: string, keyOf: (row: R) => string, levelOf: (row: R) => number) {
  const i = rows.findIndex((r) => keyOf(r) === key);
  if (i < 0) return undefined;
  const level = levelOf(rows[i]);
  let index = 0;
  let j = i - 1;
  for (; j >= 0 && levelOf(rows[j]) >= level; j--) if (levelOf(rows[j]) === level) index++;
  return { i, parent: j >= 0 ? keyOf(rows[j]) : '', index };
}

/** The ancestors of the row at `i` among `rows`, from the root (the rows before it each one level up). */
function ancestors<R>(rows: readonly R[], i: number, levelOf: (row: R) => number): R[] {
  const out: R[] = [];
  let level = levelOf(rows[i]);
  for (let j = i - 1; j >= 0 && level > 0; j--) {
    const l = levelOf(rows[j]);
    if (l < level) {
      out.push(rows[j]);
      level = l;
    }
  }
  return out.reverse();
}

interface Target<R> {
  readonly row: R;
  readonly key: string;
  readonly where: TreeDropWhere;
  readonly reason: string | undefined;
}

interface Drag<R> {
  readonly rows: readonly R[];
  readonly keys: ReadonlySet<string>;
  readonly out: ReadonlySet<string>;
  target: Target<R> | undefined;
  marked: HTMLElement | undefined;
  dimmed: HTMLElement[];
  spring: { key: string; timer: unknown } | undefined;
}

interface Press {
  readonly key: string;
  readonly pointerId: number;
  readonly x0: number;
  readonly y0: number;
  x: number;
  y: number;
}

/** A tree's move (tree §5), made in the tree's scope. */
export interface TreeMoving<R> {
  /**
   * The rows' content (its box is the rows'), its viewport (whose edges scroll) and the row a key is for
   * (`TreeNavigation.keyRow`); in the tree's scope, before the navigation's keys (Alt+↑ ↓ are taken first).
   */
  attach(
    content: HTMLElement,
    viewport: () => HTMLElement | undefined,
    keyRow: (e: KeyboardEvent) => HTMLElement | undefined,
  ): void;
  /** A row's Move to…. */
  menuItem(row: R): MenuItem;
  /** The rows changed: a keyboard move's row takes the focus once the host moved it. */
  rowsChanged(): void;
}

/**
 * A tree's move (tree §5): a press on a row dragged past the slop moves it (or the selection's shown rows, when it is
 * in it): the row under the pointer, read from the rows each frame (virtualised: never cached), is marked where the
 * rows would go (`data-drop`: before, after, into), or refused (`data-drop-refused`, the reason in a tip at the
 * pointer); a folded row rested on opens; the viewport's edges scroll; a release is one call to `move`, Escape and every
 * other end leave the rows. The keyboard: Alt+↑ ↓ and a row's Move to…, the focus following the moved row.
 */
export function treeMove<R>(
  props: TreeProps<R> & { readonly move: TreeMove<R> },
  t: TreeMoveContext<R>,
): TreeMoving<R> {
  const labels: TreeMoveLabels = { ...DefaultTreeMoveLabels, ...props.move.labels };
  const scope = requireScope('treeMove');
  const c = {
    ...t,
    move: props.move,
    keyOf: props.rowKey,
    levelOf: props.level,
    expandable: props.expandable,
    expanded: props.expanded,
    /** A row's name: the host's, else the drawn row's label, else its key. */
    label: (row: R): string => {
      if (props.move.labelOf) return props.move.labelOf(row);
      const key = props.rowKey(row);
      const item = t.elementOf(key)?.querySelector('[role="treeitem"]');
      return item?.querySelector('[data-tip-part]')?.textContent || item?.getAttribute('aria-label') || key;
    },
    /**
     * The rows a press moves: the selection's shown rows when the row is in it (the top-most only: a member under
     * another moves with it), else the row.
     */
    moving: (key: string): readonly R[] => {
      const members = props.selection?.value.value;
      const rows = t.rows();
      if (!members?.has(key)) {
        const r = rows.find((x) => props.rowKey(x) === key);
        return r === undefined ? [] : [r];
      }
      const out: R[] = [];
      let under = Number.POSITIVE_INFINITY;
      for (const r of rows) {
        const level = props.level(r);
        if (level > under) continue;
        under = Number.POSITIVE_INFINITY;
        if (!members.has(props.rowKey(r))) continue;
        out.push(r);
        under = level;
      }
      return out;
    },
  };
  let content: HTMLElement | undefined;
  let viewportOf: () => HTMLElement | undefined = () => undefined;
  let press: Press | undefined;
  let drag: Drag<R> | undefined;
  let tipEl: HTMLElement | undefined;
  const frame = frames(() => step());

  // --- What the pointer is over, read from the rows ---
  const targetAt = (d: Drag<R>, x: number, y: number): Target<R> | undefined => {
    const rows = c.rows();
    if (!content || !rows.length) return undefined;
    // outside the viewport's box no row is under the pointer (a release there moves nothing)
    const v = viewportOf()?.getBoundingClientRect();
    if (v && v.bottom > v.top && (x < v.left || x > v.right || y < v.top || y > v.bottom)) return undefined;
    const rh = c.rowHeight();
    const off = y - content.getBoundingClientRect().top;
    if (off < 0 || rh <= 0) return undefined;
    let i = Math.floor(off / rh);
    const frac = off / rh - i;
    if (i >= rows.length) {
      // below the last row: after the last top-level row (an open last group's end is not its child's place)
      i = rows.length - 1;
      while (i > 0 && c.levelOf(rows[i]) > 0) i--;
      const last = rows[i];
      if (d.out.has(c.keyOf(last))) return undefined;
      return { row: last, key: c.keyOf(last), where: 'after', reason: c.move.can(d.rows, last, 'after') };
    }
    const row = rows[i];
    const key = c.keyOf(row);
    if (d.out.has(key)) return undefined;
    const can = c.expandable?.(row);
    const holds = can === true || can === 'empty';
    // an open row's lower band is into too: a line under it reads as its first child's place
    const open = can === true && !!c.expanded?.value.has(key);
    let where: TreeDropWhere;
    if (holds) where = frac < 0.25 ? 'before' : frac > 0.75 && !open ? 'after' : 'into';
    else where = frac < 0.5 ? 'before' : 'after';
    return { row, key, where, reason: c.move.can(d.rows, row, where) };
  };

  const hideTip = () => {
    if (!tipEl) return;
    tipEl.hidden = true;
    if (tipEl.matches?.(':popover-open')) tipEl.hidePopover?.();
  };
  const showTip = (reason: string, x: number, y: number) => {
    if (!tipEl) {
      // the tooltip layer's look, in the top layer as its tip is (its fixed place the viewport's)
      tipEl = document.createElement('div');
      tipEl.className = tip.tooltip;
      tipEl.setAttribute('role', 'tooltip');
      tipEl.setAttribute('popover', 'manual');
      tipEl.setAttribute('data-move-tip', '');
      // beside the tree, not in it (a tree holds its rows only)
      const at = content?.closest('[role="tree"]')?.parentElement ?? content;
      at?.append(tipEl);
    }
    if (tipEl.textContent !== reason || tipEl.hidden) {
      tipEl.textContent = reason;
      // said once as it shows (dom §7), from the tree: heard in its modal
      announce(reason, { from: content });
    }
    tipEl.hidden = false;
    if (typeof tipEl.showPopover === 'function' && tipEl.isConnected && !tipEl.matches(':popover-open'))
      tipEl.showPopover();
    // under the pointer and past it, clear of its arrow; above it or to its left at the window's edges (popover §2)
    const at = placeFloat({
      anchor: { left: x, right: x, top: y, bottom: y },
      bounds: { left: 0, top: 0, right: window.innerWidth, bottom: window.innerHeight },
      width: tipEl.offsetWidth,
      height: tipEl.offsetHeight,
      side: 'below',
      align: 'start',
      gap: 16,
      shift: -12,
    });
    tipEl.style.transform = `translate(${at.x}px, ${at.y}px)`;
  };

  const unmark = (d: Drag<R>) => {
    d.marked?.removeAttribute('data-drop');
    d.marked?.removeAttribute('data-drop-refused');
    d.marked = undefined;
    for (const e of d.dimmed) e.removeAttribute('data-dragging');
    d.dimmed = [];
  };
  const mark = (d: Drag<R>, p: Press) => {
    const t = d.target;
    const el = t ? c.elementOf(t.key) : undefined;
    if (el !== d.marked) {
      d.marked?.removeAttribute('data-drop');
      d.marked?.removeAttribute('data-drop-refused');
      d.marked = el;
    }
    if (el && t) {
      if (el.getAttribute('data-drop') !== t.where) el.setAttribute('data-drop', t.where);
      el.toggleAttribute('data-drop-refused', t.reason !== undefined);
    }
    // the rows moved dimmed, on the elements made now (a row made again lost its mark)
    for (const e of d.dimmed) e.removeAttribute('data-dragging');
    d.dimmed = [];
    for (const k of d.keys) {
      const e = c.elementOf(k);
      if (!e) continue;
      e.setAttribute('data-dragging', '');
      d.dimmed.push(e);
    }
    if (t?.reason !== undefined) showTip(t.reason, p.x, p.y);
    else hideTip();
  };

  const spring = (d: Drag<R>) => {
    const t = d.target;
    const folded = !!t && c.expandable?.(t.row) === true && !c.expanded?.value.has(t.key);
    if (d.spring && (!folded || d.spring.key !== t?.key)) {
      DomHost.clearTimeout(d.spring.timer);
      d.spring = undefined;
    }
    if (!folded || d.spring || !t) return;
    const key = t.key;
    d.spring = {
      key,
      timer: DomHost.setTimeout(() => {
        if (drag !== d || d.spring?.key !== key) return;
        d.spring = undefined;
        const row = c.rows().find((r) => c.keyOf(r) === key);
        if (row) c.open(row);
        frame.request();
      }, OpenDelayMs),
    };
  };

  /** One frame of a drag: the edges scroll, the target read from the row under the pointer, marked. */
  function step() {
    const d = drag;
    const p = press;
    if (!d || !p) return;
    let scrolling = false;
    const viewport = viewportOf();
    if (viewport) {
      const v = viewport.getBoundingClientRect();
      const up = p.y - v.top;
      const down = v.bottom - p.y;
      let by = 0;
      if (v.bottom > v.top && up < EdgePx) by = -Math.ceil(((EdgePx - Math.max(up, 0)) / EdgePx) * EdgeStepPx);
      else if (v.bottom > v.top && down < EdgePx) by = Math.ceil(((EdgePx - Math.max(down, 0)) / EdgePx) * EdgeStepPx);
      if (by) {
        const before = viewport.scrollTop;
        viewport.scrollTop = before + by;
        scrolling = viewport.scrollTop !== before;
      }
    }
    d.target = targetAt(d, p.x, p.y);
    mark(d, p);
    spring(d);
    // the rows go on moving under a still pointer at an edge
    if (scrolling) frame.request();
  }

  // --- The gesture's listeners: on the document, attached once with the scope (dom §6), acting while a press is on ---
  const onMove = (e: PointerEvent) => {
    const p = press;
    if (!p || e.pointerId !== p.pointerId) return;
    // no button held: the release went missing
    if (e.buttons === 0 && e.pointerType !== 'touch') return end(false);
    p.x = e.clientX;
    p.y = e.clientY;
    if (!drag) {
      if (Math.hypot(p.x - p.x0, p.y - p.y0) <= SlopPx) return;
      begin(p);
      if (!drag) return;
    }
    e.preventDefault();
    frame.request();
  };
  const onUp = (e: PointerEvent) => {
    if (press && e.pointerId === press.pointerId) end(true);
  };
  const onCancel = () => end(false);
  const onKey = (e: KeyboardEvent) => {
    if (!drag || e.key !== 'Escape') return;
    // Escape cancels the drag, and is not also the selection's clear or a layer's dismiss
    e.preventDefault();
    e.stopPropagation();
    end(false);
  };
  const begin = (p: Press) => {
    const rows = c.moving(p.key);
    if (!rows.length) return end(false);
    drag = {
      rows,
      keys: new Set(rows.map(c.keyOf)),
      out: movingOut(c.rows(), rows, c.keyOf, c.levelOf),
      target: undefined,
      marked: undefined,
      dimmed: [],
      spring: undefined,
    };
    content?.setAttribute('data-moving', '');
    // no text selected by the drag (`user-select: none` while it moves; what the press began is dropped)
    content?.ownerDocument.getSelection?.()?.removeAllRanges();
    c.began();
    try {
      content?.setPointerCapture?.(p.pointerId);
    } catch {
      // a synthetic pointer: the document's listeners still follow it
    }
  };

  function end(released: boolean) {
    const p = press;
    const d = drag;
    press = undefined;
    drag = undefined;
    frame.cancel();
    if (!d) return;
    if (d.spring) DomHost.clearTimeout(d.spring.timer);
    // the target where it was released, read once more (a move since the last frame)
    const t = released && p ? targetAt(d, p.x, p.y) : undefined;
    unmark(d);
    content?.removeAttribute('data-moving');
    if (tipEl) {
      hideTip();
      tipEl.remove();
      tipEl = undefined;
    }
    try {
      if (p && content?.hasPointerCapture?.(p.pointerId)) content.releasePointerCapture(p.pointerId);
    } catch {
      // gone already
    }
    if (!released) return;
    // the click the release makes is the drag's, not a press on a row: stopped, once, within this task
    const doc = content?.ownerDocument;
    if (doc) {
      unclick();
      const stop = (e: Event) => {
        e.stopPropagation();
        unclick();
      };
      doc.addEventListener('click', stop, true);
      unclick = () => {
        doc.removeEventListener('click', stop, true);
        unclick = () => {};
      };
      DomHost.setTimeout(() => unclick(), 0);
    }
    if (t && t.reason === undefined) c.move.move(d.rows, t.row, t.where);
  }
  let unclick = () => {};
  scope.onCleanup(() => {
    end(false);
    unclick();
  });
  scope.onActive((active) => {
    if (!active) end(false);
  });

  // --- The keyboard: a move's row followed by the focus once the host moved it ---
  let follow:
    | { key: string; at: number; rows: readonly R[]; said: string; place: ReturnType<typeof placeOf> }
    | undefined;
  const rowsChanged = () => {
    const f = follow;
    if (!f) return;
    if (DomHost.now() - f.at > FollowMs) {
      follow = undefined;
      return;
    }
    const rows = c.rows();
    // the rows as they were before the move: the host has not moved it yet
    if (rows === f.rows) return;
    // landed only where the row's place changed (its parent or its index among its siblings): rows changed with it in
    // its old place are another change (the host did not move it), which ends the wait; not shown yet, it waits on
    const now = placeOf(rows, f.key, c.keyOf, c.levelOf);
    if (!now) return;
    follow = undefined;
    if (f.place && now.parent === f.place.parent && now.index === f.place.index) return;
    c.focus(now.i);
    // said once the move lands (tree §5), in the tree's scope (the host may set its rows outside it)
    announce(f.said, { scope, from: content });
  };
  const act = (rows: readonly R[], target: R, where: TreeDropWhere, focusKey: string) => {
    // the names read before the move, while their rows are drawn
    const said = labels.moved(rows.map(c.label), c.label(target), where);
    const before = c.rows();
    follow = {
      key: focusKey,
      at: DomHost.now(),
      rows: before,
      said,
      place: placeOf(before, focusKey, c.keyOf, c.levelOf),
    };
    c.move.move(rows, target, where);
    // the host may set its rows at once, or a little later
    rowsChanged();
    DomHost.queueMicrotask(rowsChanged);
  };

  /** A press on a row: a move past the slop (its click stays a click under it). */
  function pointerdown(e: PointerEvent) {
    // a press while one is on: its release was lost, it ends first
    if (press) end(false);
    if (e.button !== 0 || !content || !(e.target instanceof Element)) return;
    const row = e.target.closest<HTMLElement>('[data-tree-key]');
    const item = row?.querySelector<HTMLElement>('[role="treeitem"]');
    if (!row || !item || !content.contains(row)) return;
    // a row's own control (its chevron, eye, ⋯) keeps its press; a link or a busy line is no thing to move
    const control = e.target.closest(RowControls);
    if (control && control !== item) return;
    if (e.target.closest('[data-tree-toggle]') || item.hasAttribute('data-link')) return;
    if (item.getAttribute('aria-busy') === 'true') return;
    const { clientX: x, clientY: y } = e;
    press = { key: row.dataset.treeKey!, pointerId: e.pointerId, x0: x, y0: y, x, y };
  }

  /** Alt+↑ ↓ on a row (tree §5): true when taken. */
  function key(e: KeyboardEvent, rowEl: HTMLElement): boolean {
    if (!e.altKey || e.shiftKey || e.ctrlKey || e.metaKey) return false;
    if (e.key !== 'ArrowUp' && e.key !== 'ArrowDown') return false;
    const key = rowEl.closest<HTMLElement>('[data-tree-key]')?.dataset.treeKey;
    if (key === undefined) return false;
    const rows = c.rows();
    let i = 0;
    while (i < rows.length && c.keyOf(rows[i]) !== key) i++;
    if (i === rows.length) return false;
    const dir = e.key === 'ArrowUp' ? -1 : 1;
    const moving = c.moving(key);
    // past the siblings that move too (and their rows): no row is moved beside itself
    const out = movingOut(rows, moving, c.keyOf, c.levelOf);
    let to = siblingMove(rows, i, dir, c.levelOf);
    while (to && out.has(c.keyOf(rows[to.index]))) to = siblingMove(rows, to.index, dir, c.levelOf);
    // at an end of its parent: taken, nothing moves (not a plain arrow's move of the focus)
    if (!to) return true;
    const target = rows[to.index];
    const reason = c.move.can(moving, target, to.where);
    if (reason !== undefined) announce(reason, { from: rowEl });
    else act(moving, target, to.where, key);
    return true;
  }

  return {
    attach(el, viewportEl, keyRow) {
      content = el;
      viewportOf = viewportEl;
      on<PointerEvent>(el, 'pointerdown', pointerdown);
      on<KeyboardEvent>(el, 'keydown', (e) => {
        const r = keyRow(e);
        if (!r || !key(e, r)) return;
        e.preventDefault();
        e.stopImmediatePropagation();
      });
      const doc = el.ownerDocument;
      on<PointerEvent>(doc, 'pointermove', onMove, { capture: true });
      on<PointerEvent>(doc, 'pointerup', onUp, { capture: true });
      on(doc, 'pointercancel', onCancel, { capture: true });
      on<KeyboardEvent>(doc, 'keydown', onKey, { capture: true });
      if (doc.defaultView) on(doc.defaultView, 'blur', onCancel);
    },
    menuItem(row) {
      const key = c.keyOf(row);
      // the targets built when the submenu opens, never for a menu only opened
      const items = (): MenuItem[] => {
        const rows = c.rows();
        const moving = c.moving(key);
        const out = movingOut(rows, moving, c.keyOf, c.levelOf);
        const found: { target: R; index: number; items: MenuItem[] }[] = [];
        for (let index = 0; index < rows.length; index++) {
          const target = rows[index];
          if (out.has(c.keyOf(target))) continue;
          const items: MenuItem[] = [];
          for (const where of ['before', 'into', 'after'] as const) {
            if (c.move.can(moving, target, where) !== undefined) continue;
            items.push({ id: where, label: labels[where], run: () => act(moving, target, where, key) });
          }
          if (items.length) found.push({ target, index, items });
        }
        if (!found.length) return [{ id: 'nowhere', label: labels.nowhere, reason: labels.noTarget }];
        // a label that repeats says its path (its ancestors' labels, from the root)
        const names = found.map((f) => c.label(f.target));
        const count = new Map<string, number>();
        for (const n of names) count.set(n, (count.get(n) ?? 0) + 1);
        return found.map((f, i) => ({
          id: `to:${c.keyOf(f.target)}`,
          label:
            count.get(names[i])! > 1
              ? [...ancestors(rows, f.index, c.levelOf).map(c.label), names[i]].join(' › ')
              : names[i],
          items: f.items,
        }));
      };
      return { id: 'msui-tree-move', label: labels.moveTo, items };
    },
    rowsChanged,
  };
}

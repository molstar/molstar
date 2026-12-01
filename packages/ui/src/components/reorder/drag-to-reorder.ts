/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

import { drag, on } from '../../dom/index.js';

/**
 * A list's rows for one drag: their midpoints read once (at the press, before any mark is written; again after a scroll
 * or a resize), so a move is a binary search over them, and the marks written only on the rows whose mark changes. Per
 * move, every row's rect read and every row's mark written was a drag across n rows n², with a layout read after
 * writes at each move (a move reads no layout).
 */
class Rows {
  readonly items: HTMLElement[];
  #mids: Float64Array | undefined;
  /** Where the row would land (an index of `items`, or its length: after the last); -1: nowhere yet. */
  target = -1;

  constructor(list: HTMLElement) {
    this.items = [...list.querySelectorAll<HTMLElement>(':scope > [data-id]')];
    this.#measure();
  }

  /** The rows moved on screen (a scroll, a resize): read again at the next move. */
  stale() {
    this.#mids = undefined;
  }

  #measure(): Float64Array {
    const { items } = this;
    const mids = new Float64Array(items.length);
    for (let i = 0; i < items.length; i++) {
      const r = items[i].getBoundingClientRect();
      mids[i] = r.top + r.height / 2;
    }
    this.#mids = mids;
    return mids;
  }

  /** The first row whose middle is below `y` (the rows go down the list); after the last: their count. */
  indexAt(y: number): number {
    const mids = this.#mids ?? this.#measure();
    let lo = 0;
    let hi = mids.length;
    while (lo < hi) {
      const mid = (lo + hi) >> 1;
      if (y < mids[mid]) hi = mid;
      else lo = mid + 1;
    }
    return lo;
  }

  /** The row the mark of `index` goes on: the row it lands before, or the last one (landing after it). */
  #marked(index: number): HTMLElement | undefined {
    const { items } = this;
    if (index < 0 || items.length === 0) return undefined;
    return index < items.length ? items[index] : items[items.length - 1];
  }

  /** Marks the row it would land before (`data-drop="before"`; the last one `"after"`); -1 clears the mark. */
  mark(index: number) {
    if (index === this.target) return;
    this.#marked(this.target)?.removeAttribute('data-drop');
    this.target = index;
    const el = this.#marked(index);
    if (el) el.setAttribute('data-drop', index < this.items.length ? 'before' : 'after');
  }

  /** Where `self` goes on a drop at `target` (an index of the list without it); undefined: it stays. */
  moveOf(self: HTMLElement | undefined): number | undefined {
    const from = self ? this.items.indexOf(self) : -1;
    const to = this.target;
    // Dropped above or below itself, it stays where it is.
    if (to < 0 || to === from || to === from + 1) return undefined;
    return to > from ? to - 1 : to;
  }
}

/**
 * Drags a row of a list by its handle (call it on the handle's pointerdown): the list's rows are its children with
 * `data-id`; the one being moved gets `data-dragging`, the row it would land before `data-drop="before"` (the last one
 * `"after"`), for the list's own styles; release moves it there. The document follows the pointer (not the handle), so
 * a release anywhere, a cancelled pointer or the window losing focus always ends the drag and clears the marks; only
 * the release moves the row.
 * For lists whose order is the user's (saved views, measurement points).
 *
 * It attaches on the press: a component uses `reorderRows` (attached once, with its scope) instead.
 */
export function dragToReorder(
  e: PointerEvent,
  list: HTMLElement | undefined,
  id: string,
  moveTo: (index: number) => void,
) {
  if (!list || e.button !== 0) return;
  e.preventDefault();
  e.stopPropagation();
  const rows = new Rows(list);
  const self = rows.items.find((el) => el.dataset.id === id);
  self?.setAttribute('data-dragging', '');
  const onMove = (ev: PointerEvent) => rows.mark(rows.indexAt(ev.clientY));
  const onMoved = () => rows.stale();
  const doc = list.ownerDocument;
  const view = doc.defaultView;
  let done = false;
  const end = (released: boolean) => {
    if (done) return;
    done = true;
    doc.removeEventListener('pointermove', onMove, true);
    doc.removeEventListener('pointerup', onUp, true);
    doc.removeEventListener('pointercancel', onCancel, true);
    doc.removeEventListener('scroll', onMoved, true);
    view?.removeEventListener('blur', onCancel);
    view?.removeEventListener('resize', onMoved);
    self?.removeAttribute('data-dragging');
    const to = rows.moveOf(self);
    rows.mark(-1);
    // Only a release moves it (a cancel leaves it).
    if (released && to !== undefined) moveTo(to);
  };
  const onUp = () => end(true);
  const onCancel = () => end(false);
  doc.addEventListener('pointermove', onMove, true);
  doc.addEventListener('pointerup', onUp, true);
  doc.addEventListener('pointercancel', onCancel, true);
  // Any scroll (captured: scrolls do not bubble) or resize moves the rows on screen.
  doc.addEventListener('scroll', onMoved, { capture: true, passive: true });
  view?.addEventListener('blur', onCancel);
  view?.addEventListener('resize', onMoved, { passive: true });
}

interface Reorder {
  readonly rows: Rows;
  readonly self: HTMLElement;
  /** Where the press was (a release within the slop is a click). */
  readonly x: number;
  readonly y: number;
  /** The whole row is the handle: a click on it is the row's (a grip's press is no click on its row). */
  readonly rowHandle: boolean;
  /** Past the slop: a drag, no longer a click. */
  moved: boolean;
}

/** How far a press moves before it is a drag, not a click (CSS pixels). */
const ClickSlopPx = 4;

/** What in a handle keeps its own press and click (a row's buttons, links, fields): never a drag's start. */
const Interactive =
  'button, a[href], input, select, textarea, [contenteditable]:not([contenteditable="false"]), [role="button"], [role="menuitem"], [role="checkbox"], [role="switch"], [role="slider"], [tabindex]';

/**
 * `dragToReorder`'s gesture attached once (`drag`, dom §6), in a component: a press
 * on an element matching `handle` in one of `list`'s rows (its children with `data-id`) drags that row, with the same
 * marks; a release moves it (`moveTo` with its id and the index it goes to). Its listeners are on the list, with the
 * current scope; the pointer is captured, and every way the drag ends (a release lost, the capture lost, the scope
 * paused or ended) clears the marks; only a release moves the row. A press on an interactive element inside the handle
 * (a row's button, link or field) starts no drag: it keeps its own press and click. Where the whole row is the handle,
 * a press released without moving past a slop (4 px) is the row's click (the capture sends the browser's click to the
 * list), with the release's modifiers, and the row takes the focus; a grip's press is never a click on its row. A grip
 * handle carries `data-grip` (pass
 * `'[data-grip]'`): the foundations show it as a row's action, on the row's hover or focus and while it is dragged
 * (styles §8.5); a handle that is the row's picture has no mark and always shows.
 */
export function reorderRows(list: HTMLElement, handle: string, moveTo: (id: string, index: number) => void): void {
  // The marks' look is the foundations' (`.msui-reorder`: the row moved dimmed, a line where it would land).
  list.classList.add('msui-reorder');
  let current: Reorder | undefined;
  drag<Reorder>(list, {
    start(e) {
      if (e.button !== 0) return undefined;
      const h = (e.target as Element).closest?.(handle);
      const self = h?.closest<HTMLElement>('[data-id]');
      if (!h || !self || self.parentElement !== list) return undefined;
      // a button, a link, a field in the handle keeps its own press and click (looked up within the handle only)
      const interactive = (e.target as Element).closest(Interactive);
      if (interactive && interactive !== h && h.contains(interactive)) return undefined;
      e.preventDefault();
      e.stopPropagation();
      // The rows read before the first mark is written.
      const rows = new Rows(list);
      self.setAttribute('data-dragging', '');
      current = { rows, self, x: e.clientX, y: e.clientY, rowHandle: h === self, moved: false };
      return current;
    },
    move(e, r) {
      if (!r.moved && Math.hypot(e.clientX - r.x, e.clientY - r.y) <= ClickSlopPx) return;
      r.moved = true;
      r.rows.mark(r.rows.indexAt(e.clientY));
    },
    end(r, how, e) {
      if (current === r) current = undefined;
      r.self.removeAttribute('data-dragging');
      const to = r.rows.moveOf(r.self);
      r.rows.mark(-1);
      // Released: a cancel never moves it (dom §6, `up` is the only commit).
      if (how === 'up' && to !== undefined) moveTo(r.self.dataset.id!, to);
      // The row released where it was pressed: its click, with the release's modifiers, and the focus (the press's
      // default was prevented for the drag)
      if (how === 'up' && !r.moved && r.rowHandle && r.self.isConnected) {
        r.self.focus({ preventScroll: true });
        r.self.dispatchEvent(
          new MouseEvent('click', {
            bubbles: true,
            cancelable: true,
            composed: true,
            detail: 1,
            button: 0,
            clientX: e?.clientX ?? r.x,
            clientY: e?.clientY ?? r.y,
            shiftKey: !!e?.shiftKey,
            ctrlKey: !!e?.ctrlKey,
            metaKey: !!e?.metaKey,
            altKey: !!e?.altKey,
          }),
        );
      }
    },
  });
  // Attached once with the scope, as the gesture is: any scroll (captured: scrolls do not bubble) or resize moves the
  // rows on screen; the drag on reads them again.
  const moved = () => current?.rows.stale();
  const doc = list.ownerDocument;
  on(doc, 'scroll', moved, { capture: true, passive: true });
  if (doc.defaultView) on(doc.defaultView, 'resize', moved, { passive: true });
}

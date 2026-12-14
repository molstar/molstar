/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

import {
  activeElement,
  announce,
  DomHost,
  drag,
  dragEscape,
  frames,
  isEditable,
  on,
  onCleanup,
} from '../../dom/index.js';

/** The way a list runs: its rows down it (`y`), or its items across it (`x`, a strip). */
export type ReorderAxis = 'x' | 'y';

/** A list's items: its children with `data-id`, in order. */
const itemsOf = (list: HTMLElement) => [...list.querySelectorAll<HTMLElement>(':scope > [data-id]')];

/**
 * A list's rows for one drag: their midpoints read once (at the press, before any mark is written; again after a scroll
 * or a resize), so a move is a binary search over them, and the marks written only on the rows whose mark changes. Per
 * move, every row's rect read and every row's mark written was a drag across n rows n², with a layout read after
 * writes at each move (a move reads no layout).
 */
class Rows {
  readonly items: HTMLElement[];
  readonly #axis: ReorderAxis;
  #mids: Float64Array | undefined;
  /** Where the row would land (an index of `items`, or its length: after the last); -1: nowhere yet. */
  target = -1;

  constructor(list: HTMLElement, axis: ReorderAxis = 'y') {
    this.items = itemsOf(list);
    this.#axis = axis;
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
      mids[i] = this.#axis === 'x' ? r.left + r.width / 2 : r.top + r.height / 2;
    }
    this.#mids = mids;
    return mids;
  }

  /** The first row whose middle is past `at` along the axis (the rows go down or across the list); after the last: their count. */
  indexAt(at: number): number {
    const mids = this.#mids ?? this.#measure();
    let lo = 0;
    let hi = mids.length;
    while (lo < hi) {
      const mid = (lo + hi) >> 1;
      if (at < mids[mid]) hi = mid;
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
  /** A finger on a whole row: the browser's (a scroll, a tap) until it was held (`HoldMs`). */
  readonly touch: boolean;
  /** Past the slop: a drag, no longer a click. */
  moved: boolean;
  /** The pointer along the axis, the last move's. */
  at: number;
}

/** How far a press moves before it is a drag, not a click (CSS pixels). */
const ClickSlopPx = 4;
/** How far a finger strays while it is held (CSS pixels): past it, it scrolls. */
const TouchSlopPx = 10;
/** How long a finger is held on a row before it drags it (ms): under a context menu's long press (500). */
const HoldMs = 350;
/** The scroller's edge that scrolls it under a drag (CSS pixels, at most a quarter of it), and the fastest (px a second). */
const ScrollEdgePx = 32;
const ScrollSpeed = 900;
/** How long a move may take to show in the list (a host that moves it later) before the focus is let be (ms). */
const ShownMs = 2000;

/** What in a handle keeps its own press and click (a row's buttons, links, fields): never a drag's start. */
const Interactive =
  'button, a[href], input, select, textarea, [contenteditable]:not([contenteditable="false"]), [role="button"], [role="menuitem"], [role="checkbox"], [role="switch"], [role="slider"], [tabindex]';

/** The nearest box around the list, or the list itself, that scrolls along the axis. */
function scrollerOf(list: HTMLElement, axis: ReorderAxis): HTMLElement | undefined {
  for (let el: HTMLElement | null = list; el; el = el.parentElement) {
    const more = axis === 'x' ? el.scrollWidth > el.clientWidth : el.scrollHeight > el.clientHeight;
    if (!more) continue;
    const { overflowX, overflowY } = getComputedStyle(el);
    if (/auto|scroll/.test(axis === 'x' ? overflowX : overflowY)) return el;
  }
  return undefined;
}

/** How fast (px a second, its sign the way) `at` scrolls a box between `from` and `to`: faster nearer an end, and past it. */
function scrollSpeed(at: number, from: number, to: number): number {
  const edge = Math.min(ScrollEdgePx, (to - from) / 4);
  if (edge <= 0) return 0;
  const into = at < from + edge ? at - from - edge : at > to - edge ? at - to + edge : 0;
  return (Math.max(-edge, Math.min(edge, into)) / edge) * ScrollSpeed;
}

/**
 * `dragToReorder`'s gesture attached once (`drag`, dom §6), in a component: a press
 * on an element matching `handle` in one of `list`'s rows (its children with `data-id`) drags that row, with the same
 * marks; a release moves it (`moveTo` with its id and the index it goes to). Its listeners are on the list, with the
 * current scope; the pointer is captured, and every way the drag ends (Escape, a release lost, the capture lost, the
 * scope paused or ended) clears the marks; only a release moves the row. A press on an interactive element inside the
 * handle (a row's button, link or field) starts no drag: it keeps its own press and click. Where the whole row is the
 * handle, a press released without moving past a slop (4 px) is the row's click (the capture sends the browser's click
 * to the list), with the release's modifiers, and the row takes the focus; a grip's press is never a click on its row. A
 * grip handle carries `data-grip` (pass `'[data-grip]'`): the foundations show it as a row's action, on the row's hover
 * or focus and while it is dragged (styles §8.5); a handle that is the row's picture has no mark and always shows.
 *
 * `axis: 'x'` (styles §5, reordering): items across a strip, their middles and the mark read along it, and Alt+← → on an
 * item moves it one place (down a list the keys are its grip's, `ReorderGrip`, or the list's own). On both: dragged past
 * the visible ends what scrolls around it scrolls; a finger on a whole row scrolls the list, or taps, until it was held
 * a moment; the row moved, shown in its place (`moveTo` may answer later), has the focus it had, or its grip, and the
 * place is said ("2 of 3").
 */
export function reorderRows(
  list: HTMLElement,
  handle: string,
  moveTo: (id: string, index: number) => unknown,
  options: { readonly axis?: ReorderAxis } = {},
): void {
  const axis = options.axis ?? 'y';
  const along = (e: { clientX: number; clientY: number }) => (axis === 'x' ? e.clientX : e.clientY);
  // The marks' look is the foundations' (`.msui-reorder`: the row moved dimmed, a line where it would land).
  list.classList.add('msui-reorder');
  list.classList.toggle('msui-reorder-x', axis === 'x');
  const doc = list.ownerDocument;
  const escape = dragEscape(doc);
  const shown = whenShown(list);
  let current: Reorder | undefined;
  // a finger not held long enough yet: what is held is the browser's still
  let hold: unknown;
  const unhold = () => {
    if (hold !== undefined) DomHost.clearTimeout(hold);
    hold = undefined;
  };
  const place = (r: Reorder) => r.rows.mark(r.rows.indexAt(r.at));

  // Past the visible ends what scrolls around the list scrolls, the mark following, while the pointer stays there.
  let scroller: HTMLElement | undefined;
  let scrolledAt = 0;
  const scrolling = frames((time) => {
    const r = current;
    if (!r?.moved || !scroller) return;
    const box = scroller.getBoundingClientRect();
    const speed = axis === 'x' ? scrollSpeed(r.at, box.left, box.right) : scrollSpeed(r.at, box.top, box.bottom);
    // only as far as the list's own end, where more than the list scrolls
    const own = scroller === list ? undefined : list.getBoundingClientRect();
    const room =
      !own ||
      (axis === 'x'
        ? speed < 0
          ? own.left < box.left
          : own.right > box.right
        : speed < 0
          ? own.top < box.top
          : own.bottom > box.bottom);
    if (!speed || !room) {
      scrolledAt = 0;
      return;
    }
    const by = speed * Math.min(0.05, scrolledAt ? (time - scrolledAt) / 1000 : 1 / 60);
    scrolledAt = time;
    const key = axis === 'x' ? 'scrollLeft' : 'scrollTop';
    const before = scroller[key];
    scroller[key] = before + (by < 0 ? Math.floor(by) : Math.ceil(by));
    if (scroller[key] === before) return;
    r.rows.stale();
    place(r);
    scrolling.request();
  });

  const begin = (r: Reorder) => {
    // the room between two items, which the line between them is in the middle of
    if (axis === 'x') {
      const [a, b] = r.rows.items;
      const gap = a && b ? b.getBoundingClientRect().left - a.getBoundingClientRect().right : 0;
      list.style.setProperty('--msui-reorder-gap', `${Math.max(0, Math.round(gap))}px`);
    }
    r.self.setAttribute('data-dragging', '');
    current = r;
    scrolledAt = 0;
    escape.hold(() => gesture.cancel());
  };

  /** Moves a row: the focus it or its grip has goes with it, and its place is said, once the list shows it there. */
  const move = (self: HTMLElement, to: number) => {
    const id = self.dataset.id!;
    const active = activeElement(list);
    const had =
      active === self
        ? 'row'
        : active && self.contains(active)
          ? active.closest('[data-grip]')
            ? 'grip'
            : 'in'
          : undefined;
    shown.wait(id, to, (row) => {
      announce(`${to + 1} of ${itemsOf(list).length}`, { from: row });
      // gone to the page with the element that was moved, or still in it; a focus the person moved on stays
      const now = activeElement(list);
      if (!had || (now && now !== doc.body && now !== active)) return;
      const at =
        had === 'row'
          ? row
          : had === 'grip'
            ? row.querySelector<HTMLElement>('[data-grip]')
            : row.contains(active)
              ? (active as HTMLElement)
              : row;
      at?.focus({ preventScroll: true });
      if (axis === 'x') row.scrollIntoView?.({ block: 'nearest', inline: 'nearest' });
    });
    void moveTo(id, to);
  };

  const gesture = drag<Reorder>(list, {
    start(e) {
      if (e.button !== 0) return undefined;
      const h = (e.target as Element).closest?.(handle);
      const self = h?.closest<HTMLElement>('[data-id]');
      if (!h || !self || self.parentElement !== list) return undefined;
      // a button, a link, a field in the handle keeps its own press and click (looked up within the handle only)
      const interactive = (e.target as Element).closest(Interactive);
      if (interactive && interactive !== h && h.contains(interactive)) return undefined;
      const rowHandle = h === self;
      const touch = rowHandle && e.pointerType === 'touch';
      // The rows read before the first mark is written.
      const r: Reorder = {
        rows: new Rows(list, axis),
        self,
        x: e.clientX,
        y: e.clientY,
        rowHandle,
        touch,
        moved: false,
        at: along(e),
      };
      scroller = scrollerOf(list, axis);
      if (touch) {
        hold = DomHost.setTimeout(() => {
          hold = undefined;
          begin(r);
        }, HoldMs);
        return r;
      }
      e.preventDefault();
      e.stopPropagation();
      begin(r);
      return r;
    },
    move(e, r) {
      const strayed = Math.hypot(e.clientX - r.x, e.clientY - r.y);
      if (current !== r) {
        // not held: the finger's own (the browser scrolls, or nothing)
        if (strayed > TouchSlopPx) gesture.cancel();
        return;
      }
      if (!r.moved && strayed <= ClickSlopPx) return;
      r.moved = true;
      r.at = along(e);
      place(r);
      if (scroller) scrolling.request();
    },
    end(r, how, e) {
      unhold();
      scrolling.cancel();
      if (current !== r) return;
      current = undefined;
      escape.release();
      r.self.removeAttribute('data-dragging');
      const to = r.rows.moveOf(r.self);
      r.rows.mark(-1);
      // Released: a cancel never moves it (dom §6, `up` is the only commit).
      if (how === 'up' && to !== undefined) move(r.self, to);
      // The row released where it was pressed: its click, with the release's modifiers, and the focus (the press's
      // default was prevented for the drag; a finger's was not: its tap is the browser's)
      if (how === 'up' && !r.moved && r.rowHandle && !r.touch && r.self.isConnected) {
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
  on(doc, 'scroll', moved, { capture: true, passive: true });
  if (doc.defaultView) on(doc.defaultView, 'resize', moved, { passive: true });
  // A finger's drag is not also the browser's pan (asked at each move: `touch-action` is read at the press, when it is
  // not a drag yet).
  on<TouchEvent>(
    list,
    'touchmove',
    (e) => {
      if (current && e.cancelable) e.preventDefault();
    },
    { passive: false },
  );
  // A finger held longer, unmoved, is the row's context menu where it has one: that, and no drag; moved, the drag's.
  on<MouseEvent>(
    list,
    'contextmenu',
    (e) => {
      const r = current;
      if (!r?.touch) return;
      if (r.moved) {
        e.preventDefault();
        e.stopPropagation();
        return;
      }
      DomHost.setTimeout(() => {
        if (e.defaultPrevented && current === r) gesture.cancel();
      }, 0);
    },
    { capture: true },
  );
  if (axis !== 'x') return;
  on<KeyboardEvent>(list, 'keydown', (e) => {
    if (!e.altKey || e.ctrlKey || e.metaKey || e.shiftKey || (e.key !== 'ArrowLeft' && e.key !== 'ArrowRight')) return;
    const target = e.target as HTMLElement;
    const items = itemsOf(list);
    const i = items.findIndex((el) => el.contains(target));
    // a field in an item keeps its own (a word back)
    if (i < 0 || isEditable(target)) return;
    // at an end too: the browser's own is Back
    e.preventDefault();
    e.stopPropagation();
    const to = i + (e.key === 'ArrowLeft' ? -1 : 1);
    // one at a time: a held key waits for the place it asked for to show
    if (to >= 0 && to < items.length && !current && !(e.repeat && shown.waiting)) move(items[i], to);
  });
}

/** Waits for a row to show at its new place: the list changes now, in a task or a frame, or when a host answers. */
function whenShown(list: HTMLElement) {
  let check: (() => void) | undefined;
  let timer: unknown;
  const stop = () => {
    check = undefined;
    if (timer !== undefined) DomHost.clearTimeout(timer);
    timer = undefined;
    observer?.disconnect();
  };
  const observer = typeof MutationObserver === 'undefined' ? undefined : new MutationObserver(() => check?.());
  onCleanup(stop);
  return {
    get waiting() {
      return check !== undefined;
    },
    wait(id: string, index: number, then: (row: HTMLElement) => void) {
      stop();
      // later changes only: the order is read after the move was asked for
      check = () => {
        const row = itemsOf(list)[index];
        if (row?.dataset.id !== id) return;
        stop();
        then(row);
      };
      observer?.observe(list, { childList: true });
      timer = DomHost.setTimeout(stop, ShownMs);
    },
  };
}

/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

import { cancelFrameCallback, requestFrameCallback } from './frame.js';
import { DomHost } from './host.js';
import { onCleanup } from './scope.js';
import { on } from './scoped.js';
import { flush } from './watch.js';

// The keyboard of an ARIA tree (dom §7, WAI-ARIA's tree pattern), over the tree's rows as a list (a
// virtualized tree has only the rows on screen in the DOM): Down and Up move, Right opens (open: enters), Left closes
// (closed: goes to the parent), Home and End jump, Enter and Space do what a click on the row does. A move scrolls the
// row into view (`scrollTo`, which renders it) and focuses it. Focus roves: the active row has `tabindex="0"`, the
// others `-1`; while the active row is not rendered (scrolled away), the tree itself is the tab stop and takes its
// keys. A row's open state is its `aria-expanded`; its open/close button is its `[data-tree-toggle]`, its click target
// `[data-tree-row]` (or `[data-tree-action]`). With `inFrame`, a key's move lands in the frame lane (dom §3): the row moved
// to is focused in the next frame's tick, once for every move of that frame.

const Item = '[role="treeitem"]';

/** The keys that move the focus from row to row by the rows' model alone (no row's own state read). */
const Moves = new Set(['ArrowDown', 'ArrowUp', 'Home', 'End']);
/** Keys that do nothing on their own: they wait for the key they modify. */
const Modifiers = new Set(['Shift', 'Control', 'Alt', 'Meta']);

export interface TreeNavigationOptions<R> {
  /** The tree's shown rows, flattened (expanded-aware), as they are now. */
  rows(): readonly R[];
  key(row: R): string;
  /** 1-based (`aria-level`). */
  level(row: R): number;
  /** Brings the row at `index` into view, rendered when it returns (`VirtualListHandle.scrollToIndex`). */
  scrollTo(index: number): void;
  /** The row Tab enters at when none was active yet (the picked one). */
  selected?(): string | undefined;
  /**
   * A key's move lands in the frame lane (dom §3): the row moved to is focused (made active, scrolled to) in the next
   * frame's tick, the last of that frame's moves only, so what a focus sets off (the pane's focus and raise, a tooltip's
   * keyboard show) runs once a frame, after the key's own handling. A later move goes on from the row moved to; any
   * other key lands it first and goes to it; a pointer press or a focus from elsewhere drops it.
   */
  inFrame?: boolean;
  /**
   * Shift+↑↓, Shift+Home and Shift+End (no other modifier) extend a selection: the move is made as the key's without
   * Shift, and `extend` is told, within the key, the keys of the row moved from (with a move not landed, the row moved
   * to) and of the row moved to; at an end, neither; `end` for a Shift+Home or Shift+End (its range says its count,
   * selection §1). Without it, they are moves.
   */
  extend?(from: string, to: string, end: boolean): void;
}

/**
 * A tree's keyboard and roving focus, by the rows' model rather than the DOM. The tree's element binds `tree`, and each
 * row's element `row(key)` (a treeitem, or an element holding one: an extension's row).
 */
export class TreeNavigation<R> {
  readonly #o: TreeNavigationOptions<R>;
  readonly #elements = new Map<string, HTMLElement>();
  #tree: HTMLElement | undefined;
  #active: string | undefined;
  /** The active row's index at its last move: where focus goes when its row leaves the list. */
  #index = 0;
  #parking = false;
  /**
   * The row a key moved to, not yet landed (`inFrame`): its key, resolved at the frame (rows may come or go above it
   * before), and its index then (where it lands if that row is gone); and the frame callback.
   */
  #want: string | undefined;
  #wantAt = 0;
  #frame: number | undefined;
  /**
   * Landing now, or the navigation's own refocus after a row left (`#leave`): the focus it moves is not one from
   * elsewhere, and keeps a move not landed.
   */
  #landing = false;
  /** A key `#onKeyFirst` handled: the bubbling handler leaves it. */
  #taken: KeyboardEvent | undefined;
  /** A key that landed a move: it goes on as it is, and is the row moved to's (`keyRow`). */
  #redirect: { readonly e: KeyboardEvent; readonly to: HTMLElement } | undefined;

  constructor(options: TreeNavigationOptions<R>) {
    this.#o = options;
  }

  /** The active row's key: the one with `tabindex="0"`. */
  get active(): string | undefined {
    return this.#active;
  }

  /** Ref for the tree element (`role="tree"`). */
  readonly tree = (el: HTMLElement): void => {
    this.#tree = el;
    // Scoped (dom §6): detached while the tree's scope is paused, gone with it.
    on(el, 'keydown', this.#onKey);
    on(el, 'focusin', this.#onFocusIn);
    if (this.#o.inFrame) {
      on(el, 'keydown', this.#onKeyFirst, { capture: true });
      on(el, 'pointerdown', this.#drop, { capture: true });
      // a focus that leaves the tree (a press, a Tab or a host's focus elsewhere, a blur to the page) drops a move not
      // landed: the frame never pulls the focus back
      on<FocusEvent>(el, 'focusout', (e) => {
        if (this.#landing || this.#parking) return;
        if (!(e.relatedTarget instanceof Node && el.contains(e.relatedTarget))) this.#drop();
      });
    }
    this.#sync();
    onCleanup(() => {
      this.#drop();
      this.#tree = undefined;
    });
  };

  /** Ref for a row's element, while it is rendered. */
  row(key: string): (el: HTMLElement) => void {
    return (el) => {
      el.dataset.treeKey = key;
      this.#elements.set(key, el);
      const item = target(el);
      if (item) item.tabIndex = key === this.#active ? 0 : -1;
      this.#sync();
      onCleanup(() => this.#leave(key, el));
    };
  }

  /**
   * For a recycled row (`RecycledList`'s `slot`): its element, which shows one row, then another. The setter moves it to
   * the row `key` (undefined: it shows none); a focus inside it goes as it goes when a row leaves the DOM (to the tree).
   */
  slot(el: HTMLElement): (key: string | undefined) => void {
    let shown: string | undefined;
    onCleanup(() => {
      if (shown !== undefined) this.#leave(shown, el);
    });
    return (key) => {
      if (key === shown) return;
      if (shown !== undefined) this.#leave(shown, el);
      shown = key;
      const item = target(el);
      if (key === undefined) {
        delete el.dataset.treeKey;
        if (item) item.tabIndex = -1;
        this.#sync();
        return;
      }
      el.dataset.treeKey = key;
      this.#elements.set(key, el);
      if (item) item.tabIndex = key === this.#active ? 0 : -1;
      this.#sync();
    };
  }

  /**
   * Runs the tree's own DOM work (a row moved into screen order or a fold's clip, its focus put back): a blur or focus
   * it makes (Chrome blurs a focused element it moves) is not one from elsewhere, so a move not landed stays.
   */
  own<T>(fn: () => T): T {
    const landing = this.#landing;
    this.#landing = true;
    try {
      return fn();
    } finally {
      this.#landing = landing;
    }
  }

  /** Focuses the row at `index` (clamped), scrolling it into view. */
  focusIndex(index: number): void {
    const rows = this.#o.rows();
    if (!rows.length) return;
    const i = Math.max(0, Math.min(rows.length - 1, index));
    this.#index = i;
    this.#setActive(this.#o.key(rows[i]));
    this.#o.scrollTo(i);
    this.#focusActive();
  }

  /** A key's move: focused now, or in the next frame's tick (`inFrame`), once for every move of that frame. */
  #move(index: number): void {
    if (!this.#o.inFrame) return this.focusIndex(index);
    const n = this.#o.rows().length;
    if (!n) return;
    this.#wantAt = Math.max(0, Math.min(n - 1, index));
    this.#want = this.#o.key(this.#o.rows()[this.#wantAt]);
    this.#frame ??= requestFrameCallback(this.#land);
  }

  /** Where the row moved to is now: by its key, else (gone) the index it had. */
  #wantIndex(): number {
    const i = this.#indexOf(this.#want);
    return i >= 0 ? i : this.#wantAt;
  }

  readonly #land = (): void => {
    this.#frame = undefined;
    if (this.#want === undefined) return;
    const i = this.#wantIndex();
    this.#want = undefined;
    this.#landing = true;
    try {
      this.focusIndex(i);
    } finally {
      this.#landing = false;
    }
  };

  /** A move not landed yet is dropped (a pointer press, a focus from elsewhere, the tree gone). */
  readonly #drop = (): void => {
    this.#want = undefined;
    this.#redirect = undefined;
    if (this.#frame !== undefined) cancelFrameCallback(this.#frame);
    this.#frame = undefined;
  };

  /**
   * Before a key reaches its row (`inFrame`, capture): with a move not landed yet, a move goes on from the row moved to;
   * any other key lands it now and goes to that row (a key acts on the row the person moved to, never on the one the
   * focus has not left yet), Tab lands it and moves on from it.
   */
  readonly #onKeyFirst = (e: KeyboardEvent): void => {
    if (this.#want === undefined || Modifiers.has(e.key)) return;
    if (Moves.has(e.key)) {
      e.preventDefault();
      this.#taken = e;
      const want = this.#wantIndex();
      const last = this.#o.rows().length - 1;
      const to = e.key === 'ArrowDown' ? want + 1 : e.key === 'ArrowUp' ? want - 1 : e.key === 'Home' ? 0 : last;
      this.#extend(e, want, to);
      this.#move(to);
      return;
    }
    const from = e.target;
    if (this.#frame !== undefined) cancelFrameCallback(this.#frame);
    this.#land();
    if (e.key === 'Tab') return;
    const to = target(this.#active !== undefined ? this.#elements.get(this.#active) : undefined);
    // The key goes on as it is (every listener sees it once), read as the row moved to's by the tree and its rows
    // (`keyRow`), not as the row's the focus had not left.
    this.#redirect = to && to !== from ? { e, to } : undefined;
  };

  /**
   * The row a key on the tree is for: the row moved to, for a key that landed a move (`inFrame`); else the key's target
   * when it is a row itself (a key on a control in a row is the control's).
   */
  keyRow(e: KeyboardEvent): HTMLElement | undefined {
    if (this.#redirect?.e === e) return this.#redirect.to;
    const t = e.target as HTMLElement | null;
    return t?.matches?.(Item) ? t : undefined;
  }

  /**
   * A Shift+↑↓, Home or End from the row at `from` to the one at `to` (`extend`): told when both are rows, and for ↑↓
   * when they differ; a Shift+Home or End is told with the focus already at that end too (it ranges from the anchor).
   */
  #extend(e: KeyboardEvent, from: number, to: number): void {
    const extend = this.#o.extend;
    if (!extend || !e.shiftKey || e.altKey || e.ctrlKey || e.metaKey || !Moves.has(e.key)) return;
    const rows = this.#o.rows();
    const end = e.key === 'Home' || e.key === 'End';
    if ((from === to && !end) || from < 0 || to < 0 || from >= rows.length || to >= rows.length) return;
    extend(this.#o.key(rows[from]), this.#o.key(rows[to]), end);
  }

  /** The last index first (the active row, where every arrow key starts), then its neighbors, then a scan. */
  #indexOf(key: string | undefined): number {
    if (key === undefined) return -1;
    const rows = this.#o.rows();
    const last = this.#index;
    for (let i = Math.max(0, last - 1); i <= last + 1 && i < rows.length; i++) {
      if (this.#o.key(rows[i]) === key) return i;
    }
    for (let i = 0; i < rows.length; i++) if (this.#o.key(rows[i]) === key) return i;
    return -1;
  }

  #setActive(key: string | undefined): void {
    if (key === this.#active) return;
    const old = this.#active !== undefined ? this.#elements.get(this.#active) : undefined;
    const oldItem = old && target(old);
    if (oldItem) oldItem.tabIndex = -1;
    this.#active = key;
    const now = key !== undefined ? this.#elements.get(key) : undefined;
    const item = now && target(now);
    if (item) item.tabIndex = 0;
    this.#sync();
  }

  #focusActive(): void {
    const el = this.#active !== undefined ? this.#elements.get(this.#active) : undefined;
    target(el)?.focus({ preventScroll: true });
  }

  /** The tree is the tab stop while the active row is not rendered. */
  #sync(): void {
    if (!this.#tree) return;
    const rendered = this.#active !== undefined && this.#elements.has(this.#active);
    this.#tree.tabIndex = rendered ? -1 : 0;
  }

  /** A row leaves the DOM (scrolled away, closed, removed): if it had the focus, the tree keeps it. */
  #leave(key: string, el: HTMLElement): void {
    // a key read as this row's holds no element that left
    if (this.#redirect && el.contains(this.#redirect.to)) this.#redirect = undefined;
    const current = this.#elements.get(key);
    if (current === el) {
      this.#elements.delete(key);
      this.#sync();
    }
    const tree = this.#tree;
    if (!tree) return;
    const root = el.getRootNode() as Document | ShadowRoot;
    const focused = root.activeElement;
    if (!focused || !el.contains(focused)) return;
    this.#parking = true;
    tree.focus({ preventScroll: true });
    this.#parking = false;
    // Rendered anew (its record replaced, the window moved back), or gone (Show all, a parent closed): the focus goes
    // back to it, or to the row now in its place, once the list has settled (the new element is in the DOM).
    DomHost.queueMicrotask(() => {
      if ((tree.getRootNode() as Document | ShadowRoot).activeElement !== tree) return;
      const landing = this.#landing;
      this.#landing = true;
      try {
        const at = this.#indexOf(key);
        if (at >= 0) {
          target(this.#elements.get(key))?.focus({ preventScroll: true });
          return;
        }
        const rows = this.#o.rows();
        if (!rows.length) return;
        const i = Math.min(this.#index, rows.length - 1);
        const next = this.#o.key(rows[i]);
        this.#index = i;
        this.#setActive(next);
        this.#focusActive();
      } finally {
        this.#landing = landing;
      }
    });
  }

  readonly #onFocusIn = (e: FocusEvent): void => {
    const tree = e.currentTarget as HTMLElement;
    // A focus from elsewhere (a press, a host's own, a control in the row) before a move landed drops the move; the focus
    // put back on the row it was on, the treeitem itself (that row made again for a new record, the tree's own
    // refocus), keeps it.
    if (this.#want !== undefined && !this.#landing && !this.#parking) {
      const on = (e.target as HTMLElement).closest<HTMLElement>('[data-tree-key]');
      const kept = !!on && tree.contains(on) && on.dataset.treeKey === this.#active && e.target === target(on);
      if (!kept) this.#drop();
    }
    if (e.target === tree) {
      // Tab into the tree with no active row on screen: the active row, else the picked one, else the first.
      if (this.#parking || (e.relatedTarget instanceof Node && tree.contains(e.relatedTarget))) return;
      let i = this.#indexOf(this.#active);
      if (i < 0) i = this.#indexOf(this.#o.selected?.());
      this.focusIndex(Math.max(i, 0));
      return;
    }
    // Focus on a row (a click, a button in it): it is the active one.
    const owner = (e.target as HTMLElement).closest<HTMLElement>('[data-tree-key]');
    const key = owner?.dataset.treeKey;
    if (key === undefined || !tree.contains(owner)) return;
    const i = this.#indexOf(key);
    if (i >= 0) this.#index = i;
    this.#setActive(key);
  };

  readonly #onKey = (e: KeyboardEvent): void => {
    if (e === this.#taken) {
      this.#taken = undefined;
      return;
    }
    // a key a row's own handler took (a control of the host's on the row) is not the tree's
    if (e.defaultPrevented) return;
    // The rows' DOM as their state is now (a row's `aria-expanded` is read below; `watch` renders in a microtask).
    flush();
    const tree = e.currentTarget as HTMLElement;
    const rows = this.#o.rows();
    const redirected = this.#redirect?.e === e;
    if (e.target === tree && !redirected) {
      // The tree itself has the focus (the active row scrolled away): the keys move from the active row.
      const at = this.#indexOf(this.#active);
      const from = at >= 0 ? at : this.#index;
      const to: Record<string, number> = {
        ArrowDown: at >= 0 ? from + 1 : from,
        ArrowUp: at >= 0 ? from - 1 : from,
        Home: 0,
        End: rows.length - 1,
      };
      if (e.key in to) {
        e.preventDefault();
        if (at >= 0) this.#extend(e, at, to[e.key]);
        this.#move(to[e.key]);
      }
      return;
    }
    // Keys on a button inside a row (the eye, the menu) are the button's.
    const item = this.keyRow(e);
    if (!item) return;
    const key = item.closest<HTMLElement>('[data-tree-key]')?.dataset.treeKey;
    const at = this.#indexOf(key);
    if (at < 0) return;
    const level = this.#o.level(rows[at]);
    const expanded = item.getAttribute('aria-expanded');
    const toggle = item.querySelector<HTMLElement>('[data-tree-toggle]');
    let handled = true;
    switch (e.key) {
      case 'ArrowDown':
        if (at + 1 < rows.length) {
          this.#extend(e, at, at + 1);
          this.#move(at + 1);
        }
        break;
      case 'ArrowUp':
        if (at > 0) {
          this.#extend(e, at, at - 1);
          this.#move(at - 1);
        }
        break;
      case 'Home':
        this.#extend(e, at, 0);
        this.#move(0);
        break;
      case 'End':
        this.#extend(e, at, rows.length - 1);
        this.#move(rows.length - 1);
        break;
      case 'ArrowRight':
        if (expanded === 'false') toggle?.click();
        else if (expanded === 'true' && at + 1 < rows.length && this.#o.level(rows[at + 1]) > level) this.#move(at + 1);
        break;
      case 'ArrowLeft':
        if (expanded === 'true') toggle?.click();
        else
          for (let i = at - 1; i >= 0; i--) {
            if (this.#o.level(rows[i]) < level) {
              this.#move(i);
              break;
            }
          }
        break;
      case 'Enter':
      case ' ':
        item.querySelector<HTMLElement>('[data-tree-row], [data-tree-action]')?.click();
        break;
      default:
        handled = false;
    }
    if (handled) e.preventDefault();
  };
}

/** The focusable treeitem of a row's element: the element itself, or the one it holds. */
function target(el: HTMLElement | undefined): HTMLElement | undefined {
  if (!el) return undefined;
  return el.matches(Item) ? el : (el.querySelector<HTMLElement>(Item) ?? undefined);
}

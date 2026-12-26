/** @jsxImportSource @molstar/ui/dom */

/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

import { derive, type ReadonlyState, type State } from '@molstar/core/reactive';
import {
  bind,
  type Child,
  DomHost,
  deepActiveElement,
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
import { ListSelection } from '../selection/list-selection.js';
import { state } from '../../state.js';
import { milliseconds } from '../../styles/transitions.js';
import type { IconOrNode } from '../icon/icon.js';
import { ScrollArea } from '../scroll-area/scroll-area.js';
import type { MenuAt } from '../context-menu/context-menu.js';
import { type ListRange, listWindow, type VirtualListHandle, viewHeight } from '../virtual-list/list-window.js';
import { classes } from './_generated/tree.module.css.js';
import { type Fold, foldOf } from './fold.js';
import { RowHover } from './hover.js';
import { type TreeMenuMore, type TreeMove, type TreeMoving, treeMove } from './move.js';
import { type FocusAt, focusIn, RowControls, type RowContext, refocus, rowView } from './row.js';

export { type CascadePress, type CascadeShown, cascadeShown } from './cascade.js';
export { type Fold, foldOf } from './fold.js';
export { DefaultPaintLabels, type PaintLabels, type PaintTogglesOptions, paintToggles } from '../paint/paint.js';
export {
  DefaultTreeMoveLabels,
  type TreeDropWhere,
  type TreeMenuMore,
  type TreeMove,
  type TreeMoveLabels,
} from './move.js';

/** What a row shows (tree §2): a `ViewRow`'s parts (styles §8.5), so a tree row and a list row match. */
export interface TreeRowView {
  /** The kind icon: a leaf's. A row that opens shows its chevron in the slot instead (one slot). */
  readonly icon?: IconOrNode;
  readonly label: MaybeReactive<string>;
  readonly description?: MaybeReactive<string>;
  /** What trails (the eye, "…", a status): its buttons stop their clicks, or they pick the row too. */
  readonly trailing?: Child;
  /** Content of the host's own in place of the label and description (`ViewRow`'s `content`: a playback row). */
  readonly content?: Child;
  /** Dimmed: what it stands for is hidden. */
  readonly muted?: MaybeReactive<boolean>;
  /**
   * Lit from elsewhere (a member of a selected parent the app reports): the hover step's fill, never an edge (tree §1,
   * styles §8.5).
   */
  readonly lit?: MaybeReactive<boolean>;
  /** A line that is not an item to pick (Loading…): `aria-busy`, a click picks nothing. */
  readonly busy?: boolean;
  /**
   * A link (tree §2): a row that acts on the tree's own rows, never on data (a pager: Show all): drawn in the action's
   * color, underlined on hover; the host gives it no eye and no menu.
   */
  readonly link?: boolean;
  /**
   * Work the row's control started runs (styles §8.5, a row's async state: `Pending`): `aria-busy` while it does, the
   * row still an item to pick; its control shows the spinner (`Button`'s `busy`).
   */
  readonly working?: ReadonlyState<boolean>;
  /** On its way out (its removal sent, not done; commands §4.8): dimmed, and nothing in it pressed until it goes or is back. */
  readonly removed?: ReadonlyState<boolean>;
}

export interface TreeProps<R> {
  /** The shown rows, flattened by what is open (`flattenTree`); kept by key (`keepRows`) so a row keeps its element. */
  readonly rows: ReadonlyState<readonly R[]>;
  readonly rowKey: (row: R) => string;
  /** 0 at the roots (`aria-level` is one more). */
  readonly level: (row: R) => number;
  /**
   * Whether the row opens (it has children, or may: a lazy one). `'empty'`: it can open and holds nothing: it opens and
   * closes as any group, its chevron dimmed (tree §2).
   */
  readonly expandable?: (row: R) => boolean | 'empty';
  /** The open rows' keys: the host's state, which the chevrons and `aria-expanded` follow. */
  readonly expanded?: ReadonlyState<ReadonlySet<string>>;
  /** The person opened or closed the row: set `expanded` (and the rows); the tree plays the fold (tree §3). */
  readonly onToggle?: (row: R, open: boolean) => void;
  /** What the row shows; called once per row element (a row follows its own record by key for changes). */
  readonly render: (row: R) => TreeRowView;
  /**
   * The selection the rows show and the grammar a press and the list's keys go through (tree §1, selection §1): each
   * member `aria-selected`; a press is `fromPointer` (Shift extends, Mod toggles, else a click), Mod+A and Escape are
   * `fromKey` on the tree. One picked row is a selection of one (`selectionOfOne`): not multiselectable, its keys not
   * taken.
   */
  readonly selection?: ListSelection<string>;
  /**
   * The hovered row, the app's (tree §1): the tree writes the row under the pointer (delegated, only when it changes)
   * and lights the row it names (a hover elsewhere: the canvas's) with the hover step.
   */
  readonly hovered?: State<string | undefined>;
  /**
   * The host's own press, in place of the selection's grammar: a click on the row, Space; Enter too without
   * `onActivate`. The event, for its modifiers. A host with its own rule (a second click unpicks, after a wait) takes
   * the press here and may still call `selection.fromPointer` itself.
   */
  readonly onPick?: (row: R, e: MouseEvent | KeyboardEvent) => void;
  /**
   * Space: shows or hides the row (its eye), where it can be; false where it cannot (a row with no eye): Space then picks
   * it, as without this.
   */
  readonly onShowHide?: (row: R) => boolean | void;
  /**
   * Enter and a double-click: what the row opens (a view of its own). With `onShowHide`, Enter picks the row first and
   * Shift+Enter only picks it (tree §1).
   */
  readonly onActivate?: (row: R) => void;
  /**
   * Its menu: a right-click (at the pointer), Shift+F10 or the menu key (by the row):
   * `at` as `openMenu` takes it. With `move`, `more.move` is the row's Move to… (tree §5), for the host to put among its rows.
   */
  readonly onMenu?: (row: R, at: MenuAt, anchor: HTMLElement, more?: TreeMenuMore) => void;
  /**
   * Rows moved between rows (tree §5): a row, or the selection's shown rows, dragged onto another; Alt+↑ ↓ and the menu's
   * Move to… from the keyboard. The app says where they may go (`can`) and moves them (`move`, one call a move).
   */
  readonly move?: TreeMove<R>;
  /** Its place among its siblings (`aria-posinset`, `aria-setsize`; `flattenTree` gives both). */
  readonly place?: (row: R) => readonly [posinset: number, setsize: number];
  readonly 'aria-label'?: string;
  readonly class?: string;
  /** Reaches into its parent's side padding (`ScrollArea`'s `edge`): a tree that fills a panel. */
  readonly edge?: boolean;
  /** A row's height (px) until the first row lays out (default 24, `--msui-row`); measured from then on. */
  readonly rowHeight?: number;
  readonly overscan?: number;
  readonly ref?: (tree: VirtualListHandle) => void;
}

interface Entry<R> {
  readonly key: string;
  readonly item: R;
  readonly el: HTMLElement;
  readonly scope: ViewScope;
  /** Its offset as last written (px). */
  y: number;
}

/** A fold playing (tree §3): the block's clip, the animations, what the list is once it ends. */
interface Motion {
  readonly key: string;
  readonly fold: Fold;
  readonly wrap: HTMLElement;
  readonly block: HTMLElement[];
  readonly anims: Animation[];
}

/** How long a toggle waits for its rows (a host that sets them a little later): past this, a change is not its fold. */
const ToggleMs = 300;
/** What opens over a tree and gives the focus back (tree §1). */
const Layers = '[popover], [role="menu"], [role="dialog"], [role="alertdialog"], dialog';

/**
 * A tree (tree §1): the shown rows of a tree, flattened, virtualized (`listWindow`, a row's height each, placed by
 * transform), each a `ViewRow` with its indent, its chevron (the row's toggle) or kind icon, label, description and
 * what trails; the keyboard of a tree (`TreeNavigation`), the selection drawn and its grammar, a menu. Opening or closing a node by hand
 * plays the fold (tree §3): its rows come out of, or go back under, their parent as one block, the rows below moving
 * with it; anything else (a first render, a scroll, a filter, an expand-all) is instant.
 */
export function Tree<R>(props: TreeProps<R>) {
  const owner = requireScope('Tree');
  const keyOf = props.rowKey;
  const levelOf = props.level;
  // The rows laid out: the host's, as of the last change taken (a fold sets them as it starts).
  const laid = state<readonly R[]>([], (a, b) => a === b);
  let content: HTMLElement | undefined;
  let entries = new Map<string, Entry<R>>();
  let motion: Motion | undefined;
  // While a fold is set up: the list is the new one, the rows are placed by the fold, not the layout.
  let holding = false;
  let pending: { key: string; open: boolean; at: number } | undefined;
  const list = listWindow({
    items: laid.asReadonly,
    rowHeight: props.rowHeight,
    overscan: props.overscan,
    onScroll: () => settle(),
  });
  const { rowHeight } = list;

  const nav = new TreeNavigation<R>({
    rows: () => laid.value,
    key: keyOf,
    level: (r) => levelOf(r) + 1,
    scrollTo: (i) => list.handle.scrollToIndex(i),
    // Tab with no row active enters at the last member, else the first (tree §1)
    selected: () => lastOf(props.selection?.value.value),
    // A key's move is one frame write (tree §1): what its focus sets off runs once a frame, after the key
    inFrame: true,
    // Shift+↑↓ ranges to the row moved to (tree §1, selection §1); a single pick's is a move
    extend:
      props.selection && !(props.selection instanceof SingleSelection)
        ? (from, to, end) => props.selection!.extendFrom(from, to, end)
        : undefined,
  });

  // A pointer press under way: the focus it moves is the pressed row's, its ring hidden until a key (tree §1).
  let pressing = false;
  let viewport: HTMLElement | undefined;
  // The scroll where the press began, until its click is handled (tree §1), or a drag begins (§5): its focus keeps it.
  let pressTop: number | undefined;
  const press = () => {
    pressing = true;
    content?.setAttribute('data-pressed', '');
  };
  /**
   * The press keeps the scroll where it was (tree §1): a focus the press moved (the browser's own on the press, ours on
   * the click) or its pick a frame later scrolled the list (a row cut at an edge brought whole, the first row scrolled
   * out of view), so it goes back while the focused row still shows at the old place (its element's own box: a fold
   * that plays moves it); a row out of view there keeps the new scroll.
   */
  const keepScroll = () => {
    const top = pressTop;
    if (top === undefined || !viewport || viewport.scrollTop === top) return;
    const row = deepActiveElement(viewport.ownerDocument)?.closest<HTMLElement>('[data-tree-key]');
    if (!row || !viewport.contains(row)) return;
    const box = row.getBoundingClientRect();
    const y = box.top - viewport.getBoundingClientRect().top + viewport.scrollTop;
    const h = box.height || rowHeight.value;
    if (y + h > top && y < top + viewport.clientHeight) viewport.scrollTop = top;
  };
  /** The press ended: its click is handled now, its pick's frame next; then the scroll is the person's again. */
  let ending = false;
  const endPress = () => {
    if (pressTop === undefined || ending) return;
    ending = true;
    DomHost.setTimeout(
      () =>
        DomHost.requestAnimationFrame(() => {
          keepScroll();
          pressTop = undefined;
          ending = false;
        }),
      0,
    );
  };
  // The focus left the tree for a layer over it (a menu, a popup): it comes back where it was.
  let toLayer = false;
  // The Tab pressed last, until its task is over: the browser moves the focus right after the key's handlers. A focus
  // given during them is a layer's, closed by that key.
  let tab: KeyboardEvent | undefined;
  const tabbed = () => !!tab && !tab.defaultPrevented && tab.eventPhase === 0;
  const inLayer = (to: EventTarget | null, tree: HTMLElement) => {
    const layer = to instanceof Element ? to.closest(Layers) : null;
    return !!layer && !layer.contains(tree);
  };
  /**
   * Tab into the tree (not a press, not a move inside it, not a layer giving the focus back: a layer closing over a tree
   * scrolled away from its members scrolls nothing) rings the last member, when one is shown; else the
   * navigation's own row (the active one, else the first). Taken before `TreeNavigation`'s focusin.
   */
  const enter = (e: FocusEvent) => {
    const el = e.currentTarget as HTMLElement;
    const from = e.relatedTarget;
    if (from instanceof Node && el.contains(from)) return;
    if (pressing) {
      pressing = false;
      return;
    }
    el.removeAttribute('data-pressed');
    // from the layer itself, or from nothing (the layer was gone before it gave the focus back); a Tab out of a layer
    // that stays (a dialog), or long after one closed elsewhere, is a Tab
    if (!tabbed() && (inLayer(from, el) || (toLayer && !from))) return;
    const last = lastOf(props.selection?.value.value);
    if (last === undefined) return;
    const at = (e.target as HTMLElement).closest<HTMLElement>('[data-tree-key]')?.dataset.treeKey;
    if (at === last) return;
    const rows = laid.value;
    let i = 0;
    while (i < rows.length && keyOf(rows[i]) !== last) i++;
    if (i === rows.length) return;
    e.stopImmediatePropagation();
    nav.focusIndex(i);
  };

  /** A press, Space or Enter on a row: the host's (`onPick`), else the selection's grammar. */
  const pick = (item: R, e: MouseEvent | KeyboardEvent) => {
    if (props.onPick) props.onPick(item, e);
    else props.selection?.fromPointer(e, keyOf(item));
  };

  // --- A row ---
  const toggle = (item: R, open: boolean) => {
    pending = { key: keyOf(item), open, at: performance.now() };
    props.onToggle?.(item, open);
  };
  // The rows' keys, by row key: the tree calls the one of the row a key is for (`TreeNavigation.keyRow`)
  const rowKeys = new Map<string, (e: KeyboardEvent, row: HTMLElement) => void>();
  // Rows moved (tree §5)
  const mover: TreeMoving<R> | undefined = props.move
    ? treeMove<R>(props as TreeProps<R> & { move: TreeMove<R> }, {
        rows: () => laid.value,
        rowHeight: () => rowHeight.value,
        elementOf: (key) => entries.get(key)?.el,
        open: (item) => toggle(item, true),
        focus: (i) => nav.focusIndex(i),
        began: () => {
          pressTop = undefined;
        },
      })
    : undefined;
  if (mover) bind(laid.asReadonly, () => DomHost.queueMicrotask(mover.rowsChanged));
  const row: RowContext<R> = {
    props,
    toggle,
    pick,
    moveItem: mover ? (item) => mover.menuItem(item) : undefined,
    pressRow: (el) => {
      press();
      el.focus({ preventScroll: true });
      pressing = false;
    },
    keepScroll: () => keepScroll(),
    keys: (key, fn) => {
      rowKeys.set(key, fn);
      onCleanup(() => {
        if (rowKeys.get(key) === fn) rowKeys.delete(key);
      });
    },
  };

  // --- The rows in the DOM ---
  let measured: HTMLElement | undefined;
  const sizes = observeResize(undefined, (es) => {
    if (motion) return;
    list.setRowHeight(es[es.length - 1].contentRect.height);
  });
  const make = (key: string, item: R, parent: HTMLElement): Entry<R> => {
    const scope = owner.child();
    const el = document.createElement('div');
    el.className = classes.row;
    runInScope(scope, () => {
      insert(el, rowView(item, row), null);
      nav.row(key)(el);
    });
    parent.append(el);
    if (!measured && sizes) {
      measured = el;
      sizes.observe(el);
    }
    return { key, item, el, scope, y: Number.NaN };
  };
  const drop = (entry: Entry<R>) => {
    entry.scope.dispose();
    entry.el.remove();
    if (measured === entry.el) {
      sizes?.unobserve(entry.el);
      measured = undefined;
    }
  };
  const put = (entry: Entry<R>, y: number) => {
    if (entry.y === y) return;
    entry.y = y;
    entry.el.style.transform = `translateY(${y}px)`;
  };
  /** The entry of `item` in `next`: the one it had (the same value), else made in `parent`. */
  const take = (next: Map<string, Entry<R>>, item: R, parent: HTMLElement): Entry<R> => {
    const key = keyOf(item);
    let entry = next.get(key);
    if (entry) return entry;
    entry = entries.get(key);
    // the same row made again for a new value (its node changed: a layer turned on): the focus in it is kept on the
    // same control of the new one (tree §1), never dropped to the page's body
    let focus: FocusAt | undefined;
    if (entry && entry.item !== item) {
      focus = focusIn(entry.el);
      entries.delete(key);
      drop(entry);
      entry = undefined;
    }
    if (entry) {
      if (entry.el.parentElement !== parent) {
        // a move takes the focus out of a row (a fold's clip and back): put back where it was
        const at = focusIn(entry.el);
        const el = entry.el;
        // the tree's own move (Chrome blurs a focused element it moves): a pending key move stays (tree §1)
        nav.own(() => {
          parent.append(el);
          if (at && !el.contains(deepActiveElement(el.ownerDocument) ?? null)) refocus(el, at);
        });
      }
    } else {
      entry = make(key, item, parent);
      if (focus) refocus(entry.el, focus);
    }
    next.set(key, entry);
    return entry;
  };
  const keep = (next: Map<string, Entry<R>>) => {
    for (const [key, entry] of entries) if (next.get(key) !== entry) drop(entry);
    entries = next;
    lightHover();
    markBlocks();
  };

  // --- Members as one block (tree §1): each member's place in its run of members among the rows as shown, on its
  // element (`data-block`: first, middle, last; none alone), so a run holds across a fold's clip and a filter ---
  let indexed: readonly R[] | undefined;
  let indexOfKey = new Map<string, number>();
  const indexOf = (key: string) => {
    const rows = laid.value;
    if (indexed !== rows) {
      indexed = rows;
      indexOfKey = new Map();
      for (let i = 0; i < rows.length; i++) indexOfKey.set(keyOf(rows[i]), i);
    }
    return indexOfKey.get(key);
  };
  function markBlocks() {
    const members = props.selection?.value.value;
    if (!members) return;
    const rows = laid.value;
    for (const [key, entry] of entries) {
      const item = entry.el.firstElementChild;
      if (!item) continue;
      let at: string | null = null;
      if (members.has(key)) {
        const i = indexOf(key);
        if (i !== undefined) {
          const up = i > 0 && members.has(keyOf(rows[i - 1]));
          const down = i + 1 < rows.length && members.has(keyOf(rows[i + 1]));
          at = up && down ? 'middle' : up ? 'last' : down ? 'first' : null;
        }
      }
      if (item.getAttribute('data-block') === at) continue;
      if (at === null) item.removeAttribute('data-block');
      else item.setAttribute('data-block', at);
    }
  }
  if (props.selection) bind(props.selection.value, () => markBlocks());

  // --- The hovered row (tree §1): the one `hovered` names lit, set on its element in place (no row made again) ---
  let lit: Element | undefined;
  function lightHover() {
    const key = props.hovered?.value;
    const el = (key === undefined ? undefined : entries.get(key)?.el.firstElementChild) ?? undefined;
    if (el === lit) return;
    lit?.removeAttribute('data-hover');
    el?.setAttribute('data-hover', '');
    lit = el;
  }
  if (props.hovered) bind(props.hovered, () => lightHover());
  // What this tree wrote to `hovered`: cleared when its row leaves the rows, and when the tree goes (tree §1)
  const hover = props.hovered ? new RowHover(props.hovered) : undefined;
  if (hover) {
    bind(laid.asReadonly, (rows) =>
      hover.keepIf((key) => {
        for (const r of rows) if (keyOf(r) === key) return true;
        return false;
      }),
    );
    onCleanup(() => hover.release());
  }

  /**
   * The window laid out as the list is (no fold playing). Not re-entered: a row being made can change what the list
   * follows (its render reads a state that settles), and a layout inside a layout would make that row twice; it runs
   * again once the first is done.
   */
  let laying = false;
  let again = false;
  const layout = () => {
    if (!content || motion || holding) return;
    if (laying) {
      again = true;
      return;
    }
    laying = true;
    try {
      do {
        again = false;
        layoutOnce(content);
      } while (again && !motion);
    } finally {
      laying = false;
    }
  };
  const layoutOnce = (box: HTMLElement) => {
    const items = laid.value;
    const rh = rowHeight.value;
    const w = list.range.value;
    const last = Math.min(w.last, items.length);
    box.style.height = `${items.length * rh}px`;
    const next = new Map<string, Entry<R>>();
    for (let i = Math.min(w.first, last); i < last; i++) put(take(next, items[i], box), i * rh);
    keep(next);
    // In screen order in the DOM too (what a screen reader walks; `next` is in it): only a row out of place moves (a
    // block just made).
    // A move takes the focus out of the row (a row just made for a new value, its focus put back in `take`): kept.
    const focused = [...next.values()].find((e) => focusIn(e.el));
    const was = focused && focusIn(focused.el);
    nav.own(() => {
      let at: Node | null = box.firstChild;
      for (const entry of next.values()) {
        if (entry.el === at) at = at.nextSibling;
        else box.insertBefore(entry.el, at);
      }
      if (focused && was && !focusIn(focused.el)) refocus(focused.el, was);
    });
  };
  bind(
    derive([laid.asReadonly, list.range, rowHeight], (items, w, rh) => ({ items, w, rh })),
    () => layout(),
  );

  // --- The fold (tree §3) ---
  function settle() {
    if (motion) end(motion);
  }
  function end(m: Motion) {
    if (motion !== m) return;
    motion = undefined;
    for (const a of m.anims) a.cancel();
    // The block's rows (an opening's, a closing's played back) go back among the others; a closing's leave with the
    // layout. The tree's own move, as the move in (`take`): a focused row keeps the focus (dom §7), Chrome blurring it.
    const focused = m.block.find((el) => focusIn(el));
    const was = focused && focusIn(focused);
    nav.own(() => {
      for (const el of m.block) if (el.isConnected) content!.append(el);
      if (focused && was && !focusIn(focused)) refocus(focused, was);
    });
    m.wrap.remove();
    layout();
  }
  const timing = (open: boolean) => {
    const style = content && typeof getComputedStyle === 'function' ? getComputedStyle(content) : undefined;
    const token = (name: string) => style?.getPropertyValue(name).trim() ?? '';
    // Opening enters (base, eased out); closing exits (fast, eased in): styles §7.1. No token (no styles): the defaults.
    const d = token(open ? '--msui-motion-base' : '--msui-motion-fast');
    const duration = d ? milliseconds(d) : open ? 200 : 100;
    const easing = token(open ? '--msui-ease' : '--msui-ease-in') || (open ? 'ease-out' : 'ease-in');
    return { duration, easing };
  };
  /** Plays `fold` from `prev` to `next`; false when nothing plays (no motion, the block not on screen). */
  const play = (key: string, fold: Fold, prev: readonly R[], next: readonly R[]): boolean => {
    if (!content || typeof content.animate !== 'function') return false;
    const { duration, easing } = timing(fold.open);
    if (!duration) return false;
    const rh = rowHeight.value;
    const top = list.top.value;
    const bottom = top + viewHeight(list.height.value);
    const blockTop = (fold.at + 1) * rh;
    // The node itself on screen (it was pressed): else nothing to watch.
    if (blockTop <= top || blockTop >= bottom) return false;
    const H = fold.count * rh;
    // How far the rows move: the block's height, or past the screen's end in whole rows (a block taller than the screen
    // moves only what shows: its rows past that, and the rows below, are off screen from end to end).
    const L = Math.min(H, Math.ceil((bottom - blockTop) / rh) * rh);
    const before = list.range.value;
    holding = true;
    try {
      laid.set(next);
      motion = setUp(key, fold, prev, next, before, L, duration, easing);
    } finally {
      holding = false;
    }
    const m = motion;
    m.anims[0].finished.then(
      () => end(m),
      () => {},
    );
    return true;
  };
  const setUp = (
    key: string,
    fold: Fold,
    prev: readonly R[],
    next: readonly R[],
    before: ListRange,
    L: number,
    duration: number,
    easing: string,
  ): Motion => {
    // Set while `play` holds the layout (`holding`): `content` is there.
    const box = content!;
    const rh = rowHeight.value;
    const { at, count, open } = fold;
    const H = count * rh;
    const blockTop = (at + 1) * rh;
    const after = list.range.value;
    const long = open ? next : prev;

    const wrap = document.createElement('div');
    wrap.className = classes.fold;
    wrap.style.transform = `translateY(${blockTop}px)`;
    wrap.style.height = `${L}px`;
    const inner = document.createElement('div');
    inner.className = classes.foldInner;
    wrap.append(inner);
    box.append(wrap);

    const next_ = new Map<string, Entry<R>>();
    // Above the block (the node included): where they are, in either window.
    const aboveTo = Math.min(at + 1, Math.max(before.last, after.last));
    for (let i = Math.min(before.first, after.first); i < aboveTo; i++) {
      const inBefore = i >= before.first && i < before.last;
      const inAfter = i >= after.first && i < after.last;
      if (inBefore || inAfter) put(take(next_, next[i], box), i * rh);
    }
    // The block: what shows of it, in its clip.
    const block: HTMLElement[] = [];
    for (let j = 0; j < count && j * rh < L; j++) {
      const e = take(next_, long[at + 1 + j], inner);
      put(e, j * rh);
      block.push(e.el);
    }
    // Below the block: those on screen before and after, at the end of their move (the list `next`'s indices).
    const below = new Set<number>();
    const prevBelow = open ? 0 : count;
    const shift = open ? count : -count;
    for (let p = Math.max(before.first, at + 1 + prevBelow); p < before.last; p++) below.add(p + shift);
    for (let i = Math.max(after.first, at + 1 + (open ? count : 0)); i < after.last; i++) below.add(i);
    const moved: HTMLElement[] = [];
    for (const i of below) {
      if (i < 0 || i >= next.length) continue;
      const e = take(next_, next[i], box);
      put(e, open ? i * rh - H + L : i * rh);
      moved.push(e.el);
    }
    keep(next_);
    box.style.height = `${Math.max(prev.length, next.length) * rh}px`;

    const options: KeyframeAnimationOptions = { duration, easing };
    const from = open ? -L : L;
    const anims: Animation[] = [];
    anims.push(
      inner.animate(
        open ? [{ translate: `0 ${-L}px` }, { translate: '0 0' }] : [{ translate: '0 0' }, { translate: `0 ${-L}px` }],
        options,
      ),
    );
    for (const el of moved) anims.push(el.animate([{ translate: `0 ${from}px` }, { translate: '0 0' }], options));
    return { key, fold, wrap, block, anims };
  };

  const sameItems = (a: readonly R[], b: readonly R[]) => a.length === b.length && a.every((x, i) => x === b[i]);
  bind(props.rows, (next) => {
    const prev = laid.value;
    const p = pending;
    pending = undefined;
    const asked = p && performance.now() - p.at < ToggleMs ? p : undefined;
    const fold = asked && prev.length ? foldOf(prev, next, asked.key, keyOf, levelOf) : undefined;
    const m = motion;
    if (m) {
      if (sameItems(prev, next)) {
        laid.set(next);
        return;
      }
      // The same node toggled back mid-fold: the fold plays back from where it is, and ends as the list now is.
      if (
        fold &&
        asked!.key === m.key &&
        fold.open !== m.fold.open &&
        fold.at === m.fold.at &&
        fold.count === m.fold.count
      ) {
        for (const a of m.anims) a.reverse();
        laid.set(next);
        return;
      }
      end(m);
    }
    if (fold && fold.open === asked!.open && play(asked!.key, fold, prev, next)) return;
    laid.set(next);
    layout();
  });
  // The rows' scopes are the tree's children: they go with it.
  onCleanup(() => {
    if (motion) for (const a of motion.anims) a.cancel();
    motion = undefined;
  });
  props.ref?.(list.handle);

  return (
    <ScrollArea
      class={props.class ? `${classes.tree} ${props.class}` : classes.tree}
      contentClass={classes.content}
      edge={props.edge}
      fade={false}
      viewportRef={(el) => {
        viewport = el;
        list.attach(el);
      }}
      role="tree"
      aria-label={props['aria-label']}
      aria-multiselectable={props.selection && !(props.selection instanceof SingleSelection) ? 'true' : undefined}
      ref={(el: HTMLElement) => {
        content = el;
        // Mod+A and Escape are the selection's (selection §1); an Escape with nothing selected goes on (keys K2)
        const selection = props.selection;
        on<KeyboardEvent>(el, 'keydown', (e) => {
          el.removeAttribute('data-pressed');
          if (!selection?.fromKey(e)) return;
          e.preventDefault();
          e.stopPropagation();
        });
        // before the navigation's keys: Alt+↑ ↓ moves the row (tree §5)
        mover?.attach(
          el,
          () => viewport,
          (e) => nav.keyRow(e),
        );
        on<PointerEvent>(el, 'pointerdown', (e) => {
          press();
          // a press on a row only: one on the scrollbar or between rows drags or does nothing to the focus
          const onRow = e.target instanceof Element && !!e.target.closest('[data-tree-key]');
          pressTop = onRow && !ending ? viewport?.scrollTop : undefined;
        });
        // a Shift press on a row extends the selection, not the page's text (tree §1): the browser's own extend of
        // the text selection on Shift+mousedown is not done (the row's click still focuses it)
        on<MouseEvent>(el, 'mousedown', (e) => {
          if (!e.shiftKey || e.button !== 0 || !(e.target instanceof Element)) return;
          // on the row itself or its words, not a control in it (a field keeps its caret, a button its focus)
          const row = e.target.closest('[role="treeitem"]');
          if (row && e.target.closest(RowControls) === row) e.preventDefault();
        });
        // the browser's focus on the press may scroll its row into view (tree §1, `keepScroll`)
        on(el, 'focusin', () => keepScroll());
        // a press ends wherever it is released (outside the tree too), or when the focus leaves the tree: a later Tab
        // is a Tab again
        const released = () => {
          pressing = false;
          // forgotten once the release's click and its pick's frame are handled (`endPress`)
          endPress();
        };
        on(el.ownerDocument, 'pointerup', released, { capture: true });
        on(
          el.ownerDocument,
          'pointercancel',
          () => {
            pressing = false;
            if (!ending) pressTop = undefined;
          },
          { capture: true },
        );
        on<FocusEvent>(el, 'focusout', (e) => {
          if (e.relatedTarget instanceof Node && el.contains(e.relatedTarget)) return;
          released();
          toLayer = inLayer(e.relatedTarget, el);
        });
        on<KeyboardEvent>(
          el.ownerDocument,
          'keydown',
          (e) => {
            if (e.key !== 'Tab') return;
            tab = e;
            DomHost.setTimeout(() => {
              if (tab === e) tab = undefined;
            }, 0);
          },
          { capture: true },
        );
        on(el, 'focusin', enter);
        if (hover) {
          on<PointerEvent>(el, 'pointerover', (e) => hover.over(e.target as Element | null));
          on(el, 'pointerleave', () => hover.leave());
        }
        nav.tree(el);
        // a row's own keys (Enter, Space, its menu), after the navigation's: for the row the key is for, the row moved
        // to when the key landed a move (one delivery of the key, never a copy)
        on<KeyboardEvent>(el, 'keydown', (e) => {
          const row = nav.keyRow(e);
          const key = row?.closest<HTMLElement>('[data-tree-key]')?.dataset.treeKey;
          if (row && key !== undefined && el.contains(row)) rowKeys.get(key)?.(e, row);
        });
        layout();
      }}
    />
  );
}

/** The last member of a selection (the last added), if any. */
function lastOf<K>(keys: ReadonlySet<K> | undefined): K | undefined {
  let last: K | undefined;
  if (keys) for (const k of keys) last = k;
  return last;
}

const NoneSelected: ReadonlySet<string> = new Set();

/**
 * A selection of at most one (tree §1): drawn as any, its press the grammar's, but it takes no list key (Mod+A and
 * Escape reach what handled them before: a host's Escape that unpicks, the next rung) and its tree is not
 * `aria-multiselectable`.
 */
class SingleSelection extends ListSelection<string> {
  override fromKey(): boolean {
    return false;
  }
}

/**
 * One picked row as a selection (tree §1, `SingleSelection`): its members the picked key or none; a selection of one
 * key picks it, a clear unpicks, a set of many changes nothing.
 */
export function selectionOfOne(
  picked: ReadonlyState<string | undefined>,
  options: {
    /** The rows' keys as shown, in order. */
    readonly rows: () => readonly string[];
    readonly pick: (key: string) => void;
    readonly unpick: () => void;
  },
): ListSelection<string> {
  return new SingleSelection({
    port: {
      value: derive(picked, (p) => (p === undefined ? NoneSelected : new Set([p]))),
      set: (keys) => {
        if (keys.length === 1) options.pick(keys[0]);
      },
      clear: () => options.unpick(),
    },
    rows: options.rows,
  });
}

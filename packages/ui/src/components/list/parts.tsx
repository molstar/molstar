/** @jsxImportSource @molstar/ui/dom */

/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

// A grouped list's smaller parts: a group's head, a row, a fold's chevron (list §1), the hovered row's
// writer (list §3).

import { derive, type ReadonlyState, type State } from '@molstar/core/reactive';
import { type Child, type MaybeReactive, on, type ViewScope } from '../../dom/index.js';
import type { ListSelection } from '../../selection/list-selection.js';
import { ViewRow } from '../../shell/view-frame.js';
import { held } from '../../state.js';
import { Icon, type IconRef } from '../icon/icon.js';
import { classes } from './_generated/grouped-list.module.css.js';
import type { ListGroup } from './grouped-list.js';

/** A group in the window: its element (as tall as the group), its head, the clip its rows sit in. */
export interface Box<R> {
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
export interface Entry<R> {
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

/**
 * A group's head (list §1): a treeitem of level 1, its label, its count after a gap, its fold chevron at the end as
 * `Expandable`'s (the toggle `TreeNavigation` clicks for → and ←); a press anywhere on it, Enter and Space fold it.
 */
export function ListHead(props: {
  label: ReadonlyState<string>;
  count: ReadonlyState<string>;
  open: ReadonlyState<boolean>;
  /** Its place among the drawn groups, from 0, and their number. */
  at: ReadonlyState<number>;
  of: ReadonlyState<number>;
  onToggle(): void;
}) {
  return (
    <div
      role="treeitem"
      class={classes.head}
      aria-level="1"
      aria-expanded={derive(props.open, String)}
      aria-posinset={derive(props.at, (i) => String(i + 1))}
      aria-setsize={derive(props.of, String)}
      onClick={(e: MouseEvent) => {
        (e.currentTarget as HTMLElement).focus({ preventScroll: true });
        props.onToggle();
      }}
      onKeyDown={(e: KeyboardEvent) => {
        if (e.target !== e.currentTarget || (e.key !== 'Enter' && e.key !== ' ')) return;
        e.preventDefault();
        props.onToggle();
      }}
    >
      <span class={classes.headLabel}>{props.label}</span>
      <span class={classes.count}>{props.count}</span>
      <FoldChevron onToggle={props.onToggle} />
    </div>
  );
}

/** A fold's chevron (list §1): one `chevron-down` turned by its row's `aria-expanded`; a press toggles, the row's own
 * press not taken. */
export function FoldChevron(props: { onToggle(): void }) {
  return (
    <span
      class={classes.toggle}
      data-tree-toggle=""
      aria-hidden="true"
      onClick={(e: MouseEvent) => {
        e.stopPropagation();
        props.onToggle();
      }}
    >
      <Icon name="chevron-down" class={classes.chevron} />
    </span>
  );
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

const RowControls = 'button, [tabindex], input, select, textarea, a[href], [contenteditable]';

/**
 * A row (list §1, §3): a `ViewRow` treeitem of level 2, its chevron at its end when it opens (the toggle `TreeNavigation`
 * clicks for → and ←; a press on it opens or closes without pressing the row), the selection's member, a press, Enter
 * (`onActivate`, else the press), Space (the press), a double-click (`onActivate`, else the toggle), the menu.
 */
export function ListRow(props: {
  view: ListRowView;
  open?: ReadonlyState<boolean>;
  selected?: ReadonlyState<boolean>;
  onToggle(): void;
  onPress(e: MouseEvent | KeyboardEvent): void;
  onActivate?(): void;
  onMenu?(at: { x: number; y: number }, anchor: HTMLElement): void;
}) {
  const v = props.view;
  const menu = (e: Event, at?: { x: number; y: number }) => {
    if (!props.onMenu) return;
    e.preventDefault();
    const el = e.currentTarget as HTMLElement;
    const r = el.getBoundingClientRect();
    props.onMenu(at ?? { x: r.left, y: r.bottom }, el);
  };
  const chevron = props.open ? <FoldChevron onToggle={props.onToggle} /> : null;
  return (
    <ViewRow
      role="treeitem"
      class={classes.item}
      aria-level="2"
      aria-expanded={props.open ? derive(props.open, String) : undefined}
      aria-selected={props.selected ? derive(props.selected, String) : undefined}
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
        props.onPress(e);
      }}
      onDblClick={() => {
        if (props.onActivate) props.onActivate();
        else if (props.open) props.onToggle();
      }}
      onContextMenu={(e: MouseEvent) => menu(e, { x: e.clientX, y: e.clientY })}
      onKeyDown={(e: KeyboardEvent) => {
        if (e.target !== e.currentTarget) return;
        if (e.key === 'Enter') {
          e.preventDefault();
          if (props.onActivate) props.onActivate();
          else props.onPress(e);
        } else if (e.key === ' ') {
          e.preventDefault();
          props.onPress(e);
        } else if (e.key === 'ContextMenu' || (e.key === 'F10' && e.shiftKey)) menu(e);
      }}
    />
  );
}

/** A Shift move in a list (list §3): a row down or up, or to the first or last row. */
export type ListStep = 1 | -1 | 'first' | 'last';

const Steps: Readonly<Record<string, ListStep | undefined>> = {
  ArrowDown: 1,
  ArrowUp: -1,
  Home: 'first',
  End: 'last',
};

/**
 * The list's own listeners on its content (list §3): Shift+↑↓, Shift+Home, Shift+End, Mod+A and Escape the selection's, from the list, a head
 * or a row itself only (from a body, or a control in it or in a row, they are theirs); a pointer press hides the ring
 * until a key; a Shift press selects no page text; Tab into the list (not a press, not a move inside it) rings
 * `ring()`'s entry; the hovered row written.
 */
export function listEvents(
  el: HTMLElement,
  o: {
    selection?: ListSelection<string>;
    hover?: HoverWriter;
    /**
     * A Shift+↑↓ from the head or row `from` (`step` 1 down, -1 up), a Shift+Home or Shift+End (`first`, `last`): the
     * focus to the next row that way, or the first or last row, and the selection extended to it (list §3).
     */
    extend?(from: HTMLElement, step: ListStep): void;
    /** The entry Tab rings (the last member, when shown), by its key. */
    ring(): string | undefined;
    focus(key: string): void;
  },
): void {
  // an Escape with nothing selected goes on (keys K2)
  on<KeyboardEvent>(el, 'keydown', (e) => {
    el.removeAttribute('data-pressed');
    const at = e.target as Element;
    if (at !== el && (at.getAttribute('role') !== 'treeitem' || at.hasAttribute('data-detail'))) return;
    const step = Steps[e.key];
    if (
      step &&
      e.shiftKey &&
      !(e.altKey || e.ctrlKey || e.metaKey || e.defaultPrevented) &&
      // from the list itself (its focused row gone): Shift+Home and Shift+End range; Shift+↑↓ has no row to step from
      (at !== el || typeof step === 'string') &&
      o.selection &&
      o.extend
    ) {
      // the move is the selection's, not the tree's plain one (a listener on this element after this one)
      e.preventDefault();
      e.stopImmediatePropagation();
      o.extend(at as HTMLElement, step);
      return;
    }
    if (!o.selection?.fromKey(e)) return;
    e.preventDefault();
    e.stopPropagation();
  });
  // A press under way, until its click (a touch sends its mousedown and focus after its pointerup), a key, a cancel or
  // the focus leaving the list: the focus it moves is the pressed row's, never sent on to the last member.
  let pressing = false;
  const released = () => (pressing = false);
  on(el, 'pointerdown', () => {
    pressing = true;
    el.setAttribute('data-pressed', '');
  });
  on(el.ownerDocument, 'click', released, { capture: true });
  on(el, 'keydown', released, { capture: true });
  on(el.ownerDocument, 'pointercancel', released, { capture: true });
  on<FocusEvent>(el, 'focusout', (e) => {
    if (!(e.relatedTarget instanceof Node && el.contains(e.relatedTarget))) released();
  });
  on<MouseEvent>(el, 'mousedown', (e) => {
    if (!e.shiftKey || e.button !== 0 || !(e.target instanceof Element)) return;
    const row = e.target.closest('[role="treeitem"]');
    if (row && e.target.closest(RowControls) === row) e.preventDefault();
  });
  on<FocusEvent>(el, 'focusin', (e) => {
    const from = e.relatedTarget;
    if ((from instanceof Node && el.contains(from)) || pressing) return;
    el.removeAttribute('data-pressed');
    const to = o.ring();
    const at = (e.target as HTMLElement).closest<HTMLElement>('[data-tree-key]')?.dataset.treeKey;
    if (to === undefined || at === undefined || at === to) return;
    e.stopImmediatePropagation();
    o.focus(to);
  });
  const hover = o.hover;
  if (hover) {
    on<PointerEvent>(el, 'pointerover', (e) => hover.over(e.target as Element | null));
    on(el, 'pointerleave', () => hover.leave());
  }
}

/** The last member of a selection (the last added), if any. */
export function lastOf<K>(keys: ReadonlySet<K> | undefined): K | undefined {
  let last: K | undefined;
  if (keys) for (const k of keys) last = k;
  return last;
}

/**
 * Writes the row under the pointer into the app's `hovered` (list §3), only when it changes; clears only what it wrote
 * (a hover another writer set is never its to clear).
 */
export class HoverWriter {
  readonly #hovered: State<string | undefined>;
  #wrote: string | undefined = undefined;

  constructor(hovered: State<string | undefined>) {
    this.#hovered = hovered;
  }

  /** A pointer over `target` (a `pointerover`'s): the row it is in, none elsewhere. */
  over(target: Element | null): void {
    const key = target?.closest<HTMLElement>('[data-row-key]')?.dataset.rowKey;
    this.#wrote = key;
    if (key !== this.#hovered.value) this.#hovered.set(key);
  }

  /** The pointer left the list. */
  leave(): void {
    this.#wrote = undefined;
    if (this.#hovered.value !== undefined) this.#hovered.set(undefined);
  }

  /** The list goes: the hover it wrote, if still current, is cleared. */
  release(): void {
    const key = this.#wrote;
    this.#wrote = undefined;
    if (key !== undefined && this.#hovered.value === key) this.#hovered.set(undefined);
  }

  /** The rows changed (a filter, a fold): the hover it wrote is cleared when its row is no longer shown. */
  keepIf(shown: (key: string) => boolean): void {
    const key = this.#wrote;
    if (key !== undefined && this.#hovered.value === key && !shown(key)) this.release();
  }
}

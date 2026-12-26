/** @jsxImportSource @molstar/ui/dom */

/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

import { derive } from '@molstar/core/reactive';
import { isMenuKey } from '../../keys/keys.js';
import { deepActiveElement } from '../../dom/index.js';
import { ViewRow } from '../view/row.js';
import { held } from '../../state.js';
import type { MenuItem } from '../context-menu/context-menu.js';
import { IconOnDemand as Icon } from '../icon/icon-on-demand.js';
import { lucideChevronDown } from '../icon/_generated/lucide/chevron-down.js';
import { classes } from './_generated/tree.module.css.js';
import { inSameRow } from './same-row.js';
import type { TreeProps } from './tree.js';

// A tree's row (tree §2): its `ViewRow`, its toggle, its press and keys; and a row's focus kept when its element is made
// again or moved (tree §1).

/** A row's focused control, by what names it (its accessible name), else its place among the row's controls. */
export interface FocusAt {
  readonly label: string | null;
  readonly index: number;
}

export const RowControls = 'button, [tabindex], input, select, textarea, a[href]';

/** The focused control in a row (the row itself: index -1), if the focus is in it. */
export function focusIn(row: HTMLElement): FocusAt | undefined {
  const active = deepActiveElement(row.ownerDocument);
  if (!active || !row.contains(active)) return undefined;
  const controls = [...row.querySelectorAll<HTMLElement>(RowControls)];
  return { label: active.getAttribute('aria-label'), index: controls.indexOf(active as HTMLElement) };
}

/** The focus back on the same control of a row made again: by its name, else its place, else the row. */
export function refocus(row: HTMLElement, at: FocusAt) {
  const controls = [...row.querySelectorAll<HTMLElement>(RowControls)];
  const to =
    (at.label !== null ? controls.find((c) => c.getAttribute('aria-label') === at.label) : undefined) ??
    controls[at.index] ??
    controls[0];
  to?.focus({ preventScroll: true });
}

/** What a row takes from its tree. */
export interface RowContext<R> {
  readonly props: TreeProps<R>;
  /** The person opened or closed the row (its chevron, Right, Left). */
  toggle(item: R, open: boolean): void;
  /** A press, Space or Enter on the row: the host's, else the selection's grammar. */
  pick(item: R, e: MouseEvent | KeyboardEvent): void;
  /** A pointer press on the row itself, the focus not in it: the row focused, its ring hidden (tree §1). */
  pressRow(row: HTMLElement): void;
  /** The row's Move to… for its menu (tree §5), with a `move`. */
  readonly moveItem?: (item: R) => MenuItem;
  /** The scroll kept where the press began (tree §1). */
  keepScroll(): void;
  /**
   * The row's keys, for the tree to call with the row a key is for (`TreeNavigation.keyRow`: the row moved to, for a
   * key that landed a move); kept while the row's scope lives.
   */
  keys(key: string, fn: (e: KeyboardEvent, row: HTMLElement) => void): void;
}

/** A row's view (tree §2): a `ViewRow` with its level, its chevron (the toggle) or kind icon, its press and its keys. */
export function rowView<R>(item: R, ctx: RowContext<R>) {
  const { props, toggle, pick } = ctx;
  const key = props.rowKey(item);
  const level = props.level(item);
  const v = props.render(item);
  const can = props.expandable?.(item);
  const empty = can === 'empty';
  // an empty row opens and closes as any group, holding nothing (tree §2)
  const opens = !!props.expanded && (can === true || empty);
  const open = opens ? derive(props.expanded!, (s) => s.has(key)) : undefined;
  const place = props.place?.(item);
  const menu = (e: Event, el: HTMLElement, at?: { x: number; y: number }) => {
    if (!props.onMenu) return;
    e.preventDefault();
    const move = ctx.moveItem?.(item);
    props.onMenu(item, at ?? { below: inSameRow(el, '[role="treeitem"]') }, el, move ? { move } : undefined);
  };
  ctx.keys(key, (e, row) => {
    if (v.removed?.value) return;
    if (e.key === 'Enter') {
      e.preventDefault();
      // where Space is the eye (`onShowHide`), Enter is the keyboard's pick, as a click: it picks the row, Shift+Enter
      // adds it; opening (focusing) stays the double-click's and the row's actions'; elsewhere Enter opens, else picks
      // (tree §1)
      if (props.onShowHide) {
        if (!v.busy) pick(item, e);
      } else if (props.onActivate) props.onActivate(item);
      else pick(item, e);
    } else if (e.key === ' ') {
      e.preventDefault();
      if (v.busy) return;
      if (props.onShowHide && props.onShowHide(item) !== false) return;
      pick(item, e);
    } else if (isMenuKey(e)) menu(e, row);
  });
  return (
    <ViewRow
      role="treeitem"
      class={classes.item}
      level={level}
      aria-level={String(level + 1)}
      aria-expanded={open ? derive(open, String) : undefined}
      aria-selected={props.selection ? derive(props.selection.value, (s) => String(s.has(key))) : undefined}
      aria-posinset={place ? String(place[0]) : undefined}
      aria-setsize={place ? String(place[1]) : undefined}
      aria-busy={v.busy ? 'true' : v.working ? derive(v.working, (b) => (b ? 'true' : undefined)) : undefined}
      data-muted={v.muted === undefined ? undefined : derive(held(v.muted, false), (m) => (m ? '' : undefined))}
      data-lit={v.lit === undefined ? undefined : derive(held(v.lit, false), (m) => (m ? '' : undefined))}
      data-link={v.link ? '' : undefined}
      icon={
        open ? (
          // One chevron, turned by the row's `aria-expanded` (tree.module.css), the row's toggle (`TreeNavigation`
          // clicks it for Right and Left); a press on it opens or closes without picking the row. An empty row's
          // dimmed (tree §2).
          <span
            class={classes.toggle}
            data-tree-toggle=""
            data-tree-empty={empty ? '' : undefined}
            aria-hidden="true"
            onClick={(e: MouseEvent) => {
              e.stopPropagation();
              toggle(item, !open.value);
            }}
          >
            <Icon name={lucideChevronDown} class={classes.chevron} />
          </span>
        ) : empty ? (
          // An empty row with no open state to follow: the chevron's slot kept, dimmed and inert (tree §2).
          <span class={classes.toggle} data-tree-empty="" aria-hidden="true">
            <Icon name={lucideChevronDown} class={classes.chevron} />
          </span>
        ) : (
          v.icon
        )
      }
      label={v.label}
      description={v.description}
      trailing={v.trailing}
      content={v.content}
      removed={v.removed}
      onClick={(e: MouseEvent) => {
        // the cursor stays on the pressed row (the arrows move from it), its ring hidden (tree §1); a press on a
        // control in it (a trailing button that lets its click through) leaves the focus to that control
        const row = e.currentTarget as HTMLElement;
        const on = e.target instanceof Element ? e.target.closest(RowControls) : row;
        if (on === row && !row.contains(deepActiveElement(row.ownerDocument) ?? null)) ctx.pressRow(row);
        if (!v.busy) pick(item, e);
        ctx.keepScroll();
      }}
      onDblClick={() => props.onActivate?.(item)}
      onContextMenu={(e: MouseEvent) => menu(e, e.currentTarget as HTMLElement, { x: e.clientX, y: e.clientY })}
    />
  );
}

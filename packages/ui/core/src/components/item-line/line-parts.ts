/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

import { isState } from '@molstar/core/reactive';
import { on } from '../../dom/index.js';
import { measureText } from '../../styles/measure.js';
import type { Live } from '../action/action.js';
import type { MenuItem } from '../context-menu/menu-level.js';
import { itemAction, toolRow, type ToolbarGroup, type ToolbarItem, withOwnAction } from '../toolbar/toolbar.js';
import { DefaultLineSizes, type LineForm } from './line-fit.js';
import type { LineAction, LineContent, LineItem } from './line-types.js';

// The parts of a line of items (item-line §3): what its fits show and hide, the focus handed on as they change, an
// item's forms and its row in a menu.

export const valueOf = <T>(v: Live<T>): T => (isState(v) ? (v.value as T) : (v as T));

export const isContent = (item: LineItem): item is LineContent =>
  typeof item.view === 'function' || typeof item.row === 'function';

const ActionForms: readonly LineForm[] = ['full', 'icon', 'menu'];
const FieldForms: readonly LineForm[] = ['full', 'menu'];
const FullOnly: readonly LineForm[] = ['full'];
const MenuOnly: readonly LineForm[] = ['menu'];

/** An item's forms: its own, else its kind's. */
export function formsOf(item: LineItem): readonly LineForm[] {
  if (item.forms) return item.forms;
  if (!isContent(item)) return ActionForms;
  return item.view ? (item.row ? FieldForms : FullOnly) : MenuOnly;
}

/** A button's width (px) on a line: square, its caption's words beside the icon (measured, `measureText`). */
export const lineButtonWidth = (caption: string | undefined, at?: Element, button = DefaultLineSizes.button) =>
  button + (caption ? measureText(caption, 'xs', at) + 2 * DefaultLineSizes.itemGap : 0);

/** The buttons a part shows, in order. */
const shownButtons = (at: Element) => [...at.querySelectorAll('button')].filter((b) => !b.closest('[hidden]'));

/**
 * The line's parts in one write (item-line §3): each (`data-fit-part`) shown or hidden (and inert), and a focus in one
 * that goes handed on, never left on the page's body.
 */
export function showFit(line: HTMLElement, shown: ReadonlySet<string>): void {
  const active = line.ownerDocument.activeElement;
  const from = active && line.contains(active) ? active : null;
  for (const part of line.querySelectorAll<HTMLElement>('[data-fit-part]')) {
    const on = shown.has(part.dataset.fitPart!);
    part.hidden = !on;
    part.inert = !on;
  }
  // once the buttons their toolbars show and hide in the same change are written too (parents render before children)
  if (from) queueMicrotask(() => from.ownerDocument.activeElement === from && handOff(line, from));
}

/**
 * A focus on what went, to what replaces it: its block's first button, else the line's menu, a block's, the line's
 * first; from the line's menu, the line's first.
 */
function handOff(line: HTMLElement, from: Element): void {
  if (!from.closest('[hidden]')) return;
  const menu = line.querySelector('[data-fit-part="menu"]');
  const order = menu?.contains(from)
    ? [line]
    : [from.closest('[data-line-block]'), menu, ...line.querySelectorAll('[data-line-menu]'), line];
  for (const at of order) {
    const to = at && shownButtons(at)[0];
    if (to) return to.focus();
  }
}

/**
 * A focused button that leaves the line (its item gone from the list) hands the focus to its neighbour in its block (the
 * button now at its place, else the one before it), else the line's first button: never to the page's body. Checked after
 * each change of the line's items. Returns that check.
 */
export function keepFocus(line: HTMLElement): () => void {
  let held: { el: Element; block: Element | null; at: number } | undefined;
  on(line, 'focusin', (e: FocusEvent) => {
    const el = e.target as Element;
    const block = el.closest('[data-line-block]');
    held = { el, block, at: block ? shownButtons(block).indexOf(el as HTMLButtonElement) : 0 };
  });
  on(line, 'focusout', (e: FocusEvent) => {
    if (e.relatedTarget && !line.contains(e.relatedTarget as Node)) held = undefined;
  });
  return () =>
    queueMicrotask(() => {
      const h = held;
      const now = line.ownerDocument.activeElement;
      if (!h || h.el.isConnected || !line.isConnected || (now && now !== line.ownerDocument.body)) return;
      const near = h.block?.isConnected ? shownButtons(h.block) : [];
      (near[Math.min(h.at, near.length - 1)] ?? shownButtons(line)[0])?.focus();
    });
}

/**
 * A toolbar's blocks, one an item (item-line §4), each made once for its item and kept while the item is in the list: an
 * item that stays keeps its button (and the focus on it) as others come and go. The first of a group carries its name,
 * and only it draws the separator before it (the line's styles).
 */
export function itemBlocks(make: (item: LineAction) => ToolbarItem) {
  const kept = new WeakMap<LineAction, ToolbarGroup>();
  return (list: readonly LineAction[], label = ''): ToolbarGroup[] =>
    list.map((item, i) => {
      const first = i === 0 || list[i - 1].group?.id !== item.group?.id;
      const name = first ? item.group?.label || label || undefined : undefined;
      let block = kept.get(item);
      if (!block || block.label !== name)
        kept.set(item, (block = { id: item.id, items: [make(item)], ...(name ? { label: name } : {}) }));
      return block;
    });
}

/** An item as a menu's row, as it is now (rows are built as the menu opens); none for an action that is not shown. */
export function lineRow(item: LineItem, anchor: () => HTMLElement): MenuItem | undefined {
  const group = `\u0000${item.block ?? ''}/${item.group?.id ?? ''}`;
  if (isContent(item)) return item.row && { group, ...item.row() };
  const row = toolRow(item, group, anchor);
  if (!row || !item.choice) return row;
  // one of a set: a radio; its menu a submenu led by the item itself, the radio there too
  const menu = item.menu === undefined ? undefined : valueOf(item.menu);
  const items = menu?.length
    ? withOwnAction(item, menu, anchor).map((r) => (r.id === `${item.id}:run` ? { ...r, choice: true } : r))
    : undefined;
  return { ...itemAction(item, anchor), id: item.id, group, choice: true, ...(items ? { items } : {}) } as MenuItem;
}

/** The items' rows in the line's order, a section's heading over each group of a block that has several with a name. */
export function lineRows(items: readonly LineItem[], anchor: () => HTMLElement): MenuItem[] {
  const names = new Map<string | undefined, Set<string>>();
  for (const { block, group } of items)
    if (group?.label) names.set(block, (names.get(block) ?? new Set()).add(group.id));
  const rows: MenuItem[] = [];
  let before: string | undefined;
  for (const item of items) {
    const row = lineRow(item, anchor);
    if (!row) continue;
    const { block, group } = item;
    const headed = group?.label && names.get(block)!.size > 1 && row.group !== before;
    before = row.group;
    rows.push(headed ? { ...row, heading: group.label } : row);
  }
  return rows;
}

/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

import { isState, type ReadonlyState, State } from '@molstar/core/reactive';
import type { IconRef } from '../components/icon/icon.js';
import type { ToolbarGroup, ToolbarItem } from '../components/toolbar/toolbar.js';
import { bind, on, requireScope, runInScope, setAttr } from '../dom/index.js';
import { measureText } from '../styles/measure.js';
import {
  type LineForm,
  type LineItem,
  type LineLayout,
  LineSizes,
  type ToolbarLineModel,
} from './toolbar-line-model.js';

// The toolbar line's parts (stage §3.2): what its fits show and hide, the focus handed on as they change, the idle
// hide, the plan of its items for the fit and the blocks of its toolbars (`ToolbarLine`, `toolbar-line.tsx`).

export const stateOr = <T>(v: T | ReadonlyState<T> | undefined, fallback: T): ReadonlyState<T> =>
  isState(v) ? (v as ReadonlyState<T>) : new State((v as T | undefined) ?? fallback);

/**
 * The idle hide (stage §3.2): a pointer move, a press or a key over the stage brings the segments back and restarts the
 * wait (`ToolbarLineModel.activity`: nothing made a move); reduced motion, followed as it changes, keeps them shown.
 * The stage is found once the line is in the page.
 */
export function idleHide(line: HTMLElement, model: ToolbarLineModel) {
  bind(model.idle, (i) => setAttr(line, 'data-idle', i));
  const scope = requireScope('ToolbarLine');
  const wake = () => model.activity();
  queueMicrotask(() => {
    if (scope.disposed) return;
    const stage = line.closest('[data-msui-stage]') ?? line.parentElement ?? line;
    runInScope(scope, () => {
      on(stage, 'pointermove', wake, { passive: true });
      on(stage, 'pointerdown', wake, { passive: true });
      on(stage, 'keydown', wake);
      on(line, 'focusin', wake);
      const query = typeof matchMedia === 'function' ? matchMedia('(prefers-reduced-motion: reduce)') : undefined;
      if (query) {
        model.setReducedMotion(!!query.matches);
        if (typeof query.addEventListener === 'function')
          on(query, 'change', () => model.setReducedMotion(!!query.matches));
      }
    });
  });
}

/** The parts of the line a fit shows or hides (`data-fit-part`). */
export type FitPart =
  | 'tools'
  | 'one'
  | 'options'
  | 'fields'
  | 'view-buttons'
  | 'view-menu'
  | 'activity-full'
  | 'activity-narrow'
  | 'subject-full'
  | 'subject-icon';

/**
 * The line's parts in one write (stage §3.2): each shown or hidden (and inert), and a focus in a part that goes handed
 * to the first button of what replaces it (its segment's other part, else the one menu, the View menu, the tools), never
 * left on the page's body.
 */
export function showFit(line: HTMLElement, shown: ReadonlySet<FitPart>): void {
  const active = line.ownerDocument.activeElement;
  const from = active && line.contains(active) ? active : null;
  for (const part of line.querySelectorAll<HTMLElement>('[data-fit-part]')) {
    const on = shown.has(part.dataset.fitPart as FitPart);
    part.hidden = !on;
    part.inert = !on;
  }
  handOff(line, from);
  // a button its toolbar hides in the same change (compact keeps the active tool alone) is hidden after this write
  if (from && !from.closest('[hidden]'))
    queueMicrotask(() => from.ownerDocument.activeElement === from && handOff(line, from));
}

/**
 * A focus in a part that went, or on a button its toolbar hid, to what replaces it: the one menu's to the tools;
 * another's to its segment's other part (the View menu for the view's buttons, the activity's or the subject's other
 * form), else the one menu, the View menu, the tools.
 */
function handOff(line: HTMLElement, from: Element | null): void {
  if (!from?.closest('[hidden]')) return;
  const tools = line.querySelector('[data-line-segment="tools"]');
  const order =
    from.closest<HTMLElement>('[data-fit-part]')?.dataset.fitPart === 'one'
      ? [tools]
      : [
          from.closest('[data-line-segment]'),
          line.querySelector('[data-line-segment="one"]'),
          line.querySelector('[data-fit-part="view-menu"]'),
          tools,
        ];
  for (const at of order) if (at && focusFirst(at)) return;
}

/** Focuses the first button `at` shows; whether there was one. */
function focusFirst(at: Element): boolean {
  const target = [...at.querySelectorAll('button')].find((b) => !b.closest('[hidden]'));
  target?.focus();
  return !!target;
}

/** The buttons a part shows, in order. */
const shownButtons = (at: Element) => [...at.querySelectorAll('button')].filter((b) => !b.closest('[hidden]'));

/**
 * A focused button that leaves the line (its item unregistered, the activity ended, the subject cleared) hands the focus
 * to its neighbour in its segment (the button now at its place, else the one before it), else the line's first button:
 * never to the page's body. Checked after each change of the line's items. Returns that check.
 */
export function keepFocus(line: HTMLElement): () => void {
  let held: { el: Element; seg: Element | null; at: number } | undefined;
  on(line, 'focusin', (e: FocusEvent) => {
    const el = e.target as Element;
    const seg = el.closest('[data-line-segment]');
    held = { el, seg, at: seg ? shownButtons(seg).indexOf(el as HTMLButtonElement) : 0 };
  });
  on(line, 'focusout', (e: FocusEvent) => {
    if (e.relatedTarget && !line.contains(e.relatedTarget as Node)) held = undefined;
  });
  return () =>
    queueMicrotask(() => {
      const h = held;
      const now = line.ownerDocument.activeElement;
      if (!h || h.el.isConnected || !line.isConnected || (now && now !== line.ownerDocument.body)) return;
      const near = h.seg?.isConnected ? shownButtons(h.seg) : [];
      (near[Math.min(h.at, near.length - 1)] ?? shownButtons(line)[0])?.focus();
    });
}

/** The one menu's face while no tool is on. */
export const OneMenuIcon: IconRef = 'sliders-horizontal';

/** What the line holds now: its items for the fit, and where each kind starts among them (-1: none). */
export interface LinePlan {
  readonly items: readonly LineItem[];
  readonly tools: number;
  readonly activity: number;
  readonly subject: number;
  readonly fields: number;
  readonly view: number;
}

export const ToolForms: readonly LineForm[] = ['full', 'menu'];
export const ActivityForms: readonly LineForm[] = ['full', 'narrow'];
export const SubjectForms: readonly LineForm[] = ['full', 'min', 'icon'];
export const FieldForms: readonly LineForm[] = ['full', 'menu'];
export const ViewForms: readonly LineForm[] = ['full', 'icon', 'menu'];
export const MenuOnly: readonly LineForm[] = ['menu'];

/** A button's width (px) on the line: square, its caption's words beside the icon (measured, `measureText`). */
export const lineButtonWidth = (caption: string | undefined, at?: Element) =>
  LineSizes.button + (caption ? measureText(caption, 'xs', at) + 2 * LineSizes.fieldGap : 0);
export const captionOf = (item: ToolbarItem) => (isState(item.caption) ? item.caption.value : item.caption);
/** An item's form now (none for an item the plan does not hold). */
export const formOf = (l: LineLayout, p: LinePlan, i: number) => (i < 0 ? undefined : p.items[i]?.forms[l.steps[i]]);
export const onLine = (l: LineLayout, p: LinePlan, i: number) => {
  const f = formOf(l, p, i);
  return f !== undefined && f !== 'menu';
};
/**
 * A toolbar's blocks, one an item (stage §3.2, Contributions that come and go), each made once for its item and kept
 * while the item is in the list: an item that stays keeps its button (and the focus on it) as others come and go. The
 * first block of a group carries its name, and only it draws the separator before it (the line's styles).
 */
export function itemBlocks<T extends { readonly id: string }>(make: (item: T) => ToolbarItem) {
  const kept = new WeakMap<T, ToolbarGroup>();
  return (list: readonly T[], label?: string): ToolbarGroup[] =>
    list.map((item, i) => {
      const name = i === 0 ? label : undefined;
      let block = kept.get(item);
      if (!block || block.label !== name)
        kept.set(item, (block = { id: item.id, items: [make(item)], ...(name ? { label: name } : {}) }));
      return block;
    });
}

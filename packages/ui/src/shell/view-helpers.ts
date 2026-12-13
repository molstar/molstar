/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

import {
  type GroupNode,
  type LayoutIndex,
  type LayoutNode,
  layoutIndex,
  type Rect,
  type ShellLayout,
  type ViewRef,
} from './layout.js';
import { type RailEntry } from './rail.js';
import { type ShellModel } from './shell-model.js';

/** Whether a node is a pane (`content` or a group's id) or holds it (up the pane's parents: no walk of the subtree). */
export function holds(ix: LayoutIndex, n: LayoutNode, pane: string): boolean {
  for (let id: string | undefined = pane; id !== undefined; id = ix.parents.get(id)?.id) {
    if (id === n.id) return true;
  }
  return false;
}

export function menuRoot(el: Element): HTMLElement {
  return el.closest<HTMLElement>('.msui-root') ?? (el.ownerDocument.body as HTMLElement);
}

/** A rectangle of `el` relative to the shell's main area (where a window opens beside it). */
export function anchorIn(el: Element | undefined, shell: ShellModel, main: HTMLElement): Rect | undefined {
  if (!el) return undefined;
  const a = main.getBoundingClientRect();
  const r = el.getBoundingClientRect();
  const area = shell.area.value;
  return { x: Math.min(r.left - a.left, area.width), y: Math.max(0, r.top - a.top), width: r.width, height: r.height };
}

// ---------------------------------------------------------------------------------------------------------------------
// Desktop: the docked tree and the rail

/** The views of a group that show (registered, not hidden, their flag not false). */
export function shownViews(shell: ShellModel, g: GroupNode | undefined): ViewRef[] {
  return g ? g.views.filter((v) => shell.shows(v)) : [];
}

/** Whether a group has a view that shows (no list made: asked per node while the tree's state is written). */
export function hasShown(shell: ShellModel, g: GroupNode): boolean {
  for (const v of g.views) if (shell.shows(v)) return true;
  return false;
}

/** The view a group shows: its active one if it shows, else its first that does. */
export function activeOf(shell: ShellModel, g: GroupNode | undefined): ViewRef | undefined {
  const shown = shownViews(shell, g);
  return g?.active && shown.includes(g.active) ? g.active : shown[0];
}

/** Whether two lists of rail entries are the same buttons (ids, and the def or item each shows). */
export function sameEntries(a: readonly RailEntry[], b: readonly RailEntry[]): boolean {
  return (
    a.length === b.length &&
    a.every(
      (e, i) =>
        e.id === b[i].id &&
        e.view?.def === b[i].view?.def &&
        e.view?.group === b[i].view?.group &&
        e.item === b[i].item,
    )
  );
}

/** Whether two layouts place the same views (wherever). */
export function samePlaced(a: ShellLayout, b: ShellLayout): boolean {
  if (a === b) return true;
  const x = layoutIndex(a).views;
  const y = layoutIndex(b).views;
  if (x.size !== y.size) return false;
  for (const ref of x.keys()) if (!y.has(ref)) return false;
  return true;
}

export function sameList(a: readonly string[], b: readonly string[]): boolean {
  if (a === b) return true;
  if (a.length !== b.length) return false;
  for (let i = 0; i < a.length; i++) if (a[i] !== b[i]) return false;
  return true;
}

/** Whether two values of a group read the same (its views, the one shown, its fold, its size). */
export function sameGroup(a: GroupNode | undefined, b: GroupNode | undefined): boolean {
  return (
    a === b ||
    (!!a &&
      !!b &&
      a.id === b.id &&
      a.active === b.active &&
      a.fold?.by === b.fold?.by &&
      a.size === b.size &&
      sameList(a.views, b.views))
  );
}

/** Whether the person may remove a view (`ShellViewDef.removable` is not false; docking L2). */
export function isRemovable(shell: ShellModel, ref: ViewRef | undefined): boolean {
  return !ref || shell.view(ref)?.removable !== false;
}

/** A group's views closed by the person's ✕ (a window's, a pane's): one act, one undo step (docking L2). */
export function closeViews(shell: ShellModel, views: readonly ViewRef[]): void {
  const commit = shell.layoutStep();
  try {
    for (const v of views) shell.close(v, { by: 'person' });
  } finally {
    commit();
  }
}

/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

// What a press is on (shell §3.10): a tab, a header, a rail button, a folded edge's button, read through the frame's data
// attributes and its tabs' roles; nothing here writes it. In the shell view's own chunk: a press needs it before the
// drag's slop, while the drag's parts (`dock-session.tsx`) load by `import()` from the first press on a source.

import { findGroup, findView, type ViewRef } from './layout.js';
import type { ShellModel } from './shell-model.js';
import type { DockDragged } from './dock-targets.js';
import { ViewHandleAttr } from './view-handle.js';

/** What a press is on: what it drags, the element pressed, and whether it is a window's header. */
export interface DockSource {
  readonly dragged: DockDragged;
  readonly el: HTMLElement;
  /** A window's header: it moves the window, and docks it only on a guide (docking L4). */
  readonly window?: string;
  /** A header's empty part (not a tab, not a rail button). */
  readonly header: boolean;
  /** A view's handle the app draws (shell §2.1, A view's handle): its view may be in no place of the layout yet. */
  readonly handle?: boolean;
}

/** What a press on these is theirs, never a drag (a header's buttons, a field, a link, a splitter). */
const Controls = 'button, a, input, select, textarea, [role="button"], [role="separator"], [contenteditable="true"]';

/** The placements a frame drags from: docked, a window, a pane of the region (not a card, a page, a modal). */
const Dragged = new Set(['docked', 'window', 'stage']);

/** The group (or window) an element of the frame is in. */
function groupOf(el: Element): { id: string; window: boolean } | undefined {
  const w = el.closest('[data-window]');
  if (w) return { id: w.getAttribute('data-window')!, window: true };
  const g = el.closest('[data-group]');
  return g ? { id: g.getAttribute('data-group')!, window: false } : undefined;
}

/** The shell's own (not a shell nested in one of its views). */
export const ownedBy = (root: Element, el: Element) => el.closest('[data-msui-shell]') === root;

/** The view a tab, a rail button or a folded edge's button shows (its `data-ref`), when it is one of the layout's. */
export function refOf(shell: ShellModel, el: Element): ViewRef | undefined {
  const ref = el.getAttribute('data-ref');
  return ref !== null && findView(shell.layout.value, ref) ? ref : undefined;
}

/**
 * What a press at `target` drags (docking L4), or nothing: a view's handle its view; a band's end its view; a rail button its view; a tab its view; a header's empty
 * part its view, or its group when it shows tabs, or its window (a window's header).
 */
export function dockSource(shell: ShellModel, root: Element, target: Element): DockSource | undefined {
  if (!ownedBy(root, target)) return undefined;
  // A view's handle (shell §2.1): its view, registered, wherever it is (over the content, off, in a column)
  const handle = target.closest<HTMLElement>(`[${ViewHandleAttr}]`);
  if (handle && ownedBy(root, handle)) {
    const ref = handle.getAttribute(ViewHandleAttr)!;
    return shell.view(ref) ? { dragged: { kind: 'view', ref }, el: handle, header: false, handle: true } : undefined;
  }
  const button = target.closest<HTMLElement>('[data-rail-button]');
  if (button) {
    // A view's button (its head, its strip, its foot): not a tool's, not More, not Hide.
    if (!button.closest('[data-rail-section="head"], [data-rail-section="strip"], [data-rail-section="foot"]'))
      return undefined;
    const ref = refOf(shell, button);
    return ref ? { dragged: { kind: 'view', ref }, el: button, header: false } : undefined;
  }
  // A folded edge's button (docking L4: it drags its view as the rail's does).
  const edge = target.closest<HTMLElement>('[data-edge-button]');
  if (edge) {
    const ref = refOf(shell, edge);
    return ref ? { dragged: { kind: 'view', ref }, el: edge, header: false } : undefined;
  }
  // A band's end (shell D10: no header, no title): its fold is its handle (the ⋯ is the menu's: it opens on the press), a press
  // moved past the slop drags the band's view.
  const end = target.closest<HTMLElement>('[data-band-end]');
  if (end) {
    // not the ⋯ (it opens its menu on the press: the row it is released on is that gesture's)
    if (target.closest('[aria-haspopup]')) return undefined;
    const ref = end.closest('[data-band]')?.getAttribute('data-band');
    return ref && findView(shell.layout.value, ref)
      ? { dragged: { kind: 'view', ref }, el: end, header: false }
      : undefined;
  }
  const tab = target.closest<HTMLElement>('[role="tab"]');
  if (tab) {
    if (!groupOf(tab) || !tab.closest('[role="tablist"]')) return undefined;
    const ref = refOf(shell, tab);
    return ref ? { dragged: { kind: 'view', ref }, el: tab, header: false } : undefined;
  }
  const header = target.closest<HTMLElement>('header');
  const frame = header?.parentElement;
  if (!header || !frame?.hasAttribute('data-msui-view')) return undefined;
  if (!Dragged.has(frame.getAttribute('data-placement') ?? '')) return undefined;
  if (target.closest(Controls)) return undefined;
  const g = groupOf(header);
  if (!g) return undefined;
  if (g.window) return { dragged: { kind: 'group', id: g.id }, el: header, window: g.id, header: true };
  if (header.querySelector('[role="tablist"]'))
    return { dragged: { kind: 'group', id: g.id }, el: header, header: true };
  return { dragged: { kind: 'view', ref: frame.getAttribute('data-msui-view')! }, el: header, header: true };
}

/** The views a drag moves: its view, or the views of its group. */
export const viewsOf = (shell: ShellModel, d: DockDragged): readonly ViewRef[] =>
  d.kind === 'view' ? [d.ref] : (findGroup(shell.layout.value, d.id)?.group.views ?? []);

/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

// What a drag reads of the frame (shell §3.10): what a press is on (a tab, a header, a rail button) and the boxes the
// targets are made from, once at the drag's start. The frame is read through its data attributes (`data-group`,
// `data-window`, `data-node`, `data-pane`, `data-msui-view`, `data-rail-button`, `data-rail-section`, `data-edge-group`,
// `data-bottom-fold`) and its tabs' roles; nothing here writes it.

import type { DockBoxes, DockDragged, DockGroupBox, DockStrip } from './dock-targets.js';
import { edgeHead } from './folds.js';
import { edgeNodes, findGroup, type Rect, railGroup, type ViewRef } from './layout.js';
import type { ShellModel } from './shell-model.js';
import { shownViews } from './view-helpers.js';

/** What a press is on: what it drags, the element pressed, and whether it is a window's header. */
export interface DockSource {
  readonly dragged: DockDragged;
  readonly el: HTMLElement;
  /** A window's header: it moves the window, and docks it only on a guide (docking L4). */
  readonly window?: string;
  /** A header's empty part (not a tab, not a rail button). */
  readonly header: boolean;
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
const ownedBy = (root: Element, el: Element) => el.closest('[data-msui-shell]') === root;

/** The rail's view buttons on screen (its head's and its strip's, not under More) and the view each shows. */
function railViews(shell: ShellModel, root: Element): { buttons: HTMLElement[]; refs: ViewRef[] } {
  const rail = railGroup(shell.layout.value);
  const buttons: HTMLElement[] = [];
  const refs: ViewRef[] = [];
  if (!rail) return { buttons, refs };
  const sel = '[data-rail-section="head"] [data-rail-button], [data-rail-section="strip"] [data-rail-button]';
  for (const b of root.querySelectorAll<HTMLElement>(sel)) {
    if (!ownedBy(root, b) || b.hidden) continue;
    const ref = railRef(shell, b);
    if (ref) {
      buttons.push(b);
      refs.push(ref);
    }
  }
  return { buttons, refs };
}

/** The view a rail button shows: the rail group's view of its title (the button names it). */
function railRef(shell: ShellModel, button: Element): ViewRef | undefined {
  const rail = railGroup(shell.layout.value);
  const label = button.getAttribute('aria-label');
  return rail?.views.find((v) => shell.view(v)?.title === label);
}

/**
 * What a press at `target` drags (docking L4), or nothing: a rail button its view; a tab its view; a header's empty
 * part its view, or its group when it shows tabs, or its window (a window's header).
 */
export function dockSource(shell: ShellModel, root: Element, target: Element): DockSource | undefined {
  if (!ownedBy(root, target)) return undefined;
  const button = target.closest<HTMLElement>('[data-rail-button]');
  if (button) {
    // A view's button (its head, its strip, its foot): not a tool's, not More, not Hide.
    if (!button.closest('[data-rail-section="head"], [data-rail-section="strip"], [data-rail-section="foot"]'))
      return undefined;
    const ref = railRef(shell, button);
    return ref ? { dragged: { kind: 'view', ref }, el: button, header: false } : undefined;
  }
  const tab = target.closest<HTMLElement>('[role="tab"]');
  if (tab) {
    const g = groupOf(tab);
    const list = tab.closest('[role="tablist"]');
    if (!g || !list) return undefined;
    const index = Array.prototype.indexOf.call(list.querySelectorAll('[role="tab"]'), tab);
    const ref = shownViews(shell, findGroup(shell.layout.value, g.id)?.group)[index];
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

/** The shell's element with an attribute of a value (ids are the layout's: no selector built from one). */
function byAttr(root: HTMLElement, attr: string, value: string): HTMLElement | undefined {
  for (const el of root.querySelectorAll<HTMLElement>(`[${attr}]`))
    if (el.getAttribute(attr) === value && ownedBy(root, el)) return el;
  return undefined;
}

/** An element's box (client px). */
export function box(el: Element): Rect {
  const r = el.getBoundingClientRect();
  return { x: r.left, y: r.top, width: r.width, height: r.height };
}

function strip(shell: ShellModel, el: Element, id: string): DockStrip | undefined {
  const list = el.querySelector('header [role="tablist"]');
  if (!list) return undefined;
  const tabs = [...list.querySelectorAll('[role="tab"]')].map(box);
  return { box: box(list), tabs, refs: shownViews(shell, findGroup(shell.layout.value, id)?.group) };
}

/**
 * The boxes the targets are made from (docking L3), read once at a drag's start: the shell, the main area and its
 * content, every group that shows (docked, the region's panes, windows by stacking order) with its tabs, the rail's
 * view buttons, the edge containers.
 */
export function dockBoxes(shell: ShellModel, root: HTMLElement): DockBoxes {
  const l = shell.layout.value;
  const groups: DockGroupBox[] = [];
  for (const el of root.querySelectorAll<HTMLElement>('[data-group]')) {
    if (!ownedBy(root, el)) continue;
    const id = el.getAttribute('data-group')!;
    if (!findGroup(l, id)) continue;
    const b = box(el);
    if (b.width <= 0 || b.height <= 0) continue;
    groups.push({ id, box: b, strip: strip(shell, el, id) });
  }
  for (const w of [...l.windows].sort((a, b) => a.z - b.z)) {
    const el = byAttr(root, 'data-window', w.group.id);
    if (!el || el.hidden || !ownedBy(root, el)) continue;
    groups.push({ id: w.group.id, box: box(el), strip: strip(shell, el, w.group.id) });
  }
  const mainEl = root.querySelector('[data-msui-shell-main]');
  const main = mainEl ? box(mainEl) : box(root);
  const contentEl = root.querySelector('[data-pane="content"]');
  const nodeBox = (id: string | undefined) => {
    const el = id === undefined ? undefined : byAttr(root, 'data-node', id);
    return el ? box(el) : undefined;
  };
  const e = edgeNodes(l.root);
  const nav = [...root.querySelectorAll('nav')].find((n) => ownedBy(root, n) && n.querySelector('[data-rail-button]'));
  const rv = railViews(shell, root);
  // The folded parts' marks: the left edge strip's groups, the bottom's button (in the rail's foot or its handle).
  const folds: { id: string; box: Rect }[] = [];
  for (const el of root.querySelectorAll<HTMLElement>('[data-edge-group]'))
    if (ownedBy(root, el)) folds.push({ id: el.getAttribute('data-edge-group')!, box: box(el) });
  const bottom = edgeHead(l, 'bottom');
  for (const el of root.querySelectorAll<HTMLElement>('[data-bottom-fold]'))
    if (bottom && ownedBy(root, el) && !el.hidden) folds.push({ id: bottom.id, box: box(el) });
  return {
    shell: box(root),
    main,
    content: contentEl ? box(contentEl) : main,
    groups,
    rail: nav ? { box: box(nav), tabs: rv.buttons.map(box), refs: rv.refs } : undefined,
    edges: { left: nodeBox(e.left?.id), right: nodeBox(e.right?.id), bottom: nodeBox(e.bottom?.id) },
    folds,
  };
}

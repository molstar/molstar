/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

// What a drag reads of the frame (shell §3.10): what a press is on (a tab, a header, a rail button) and the boxes the
// targets are made from, once at the drag's start. The frame is read through its data attributes (`data-group`,
// `data-window`, `data-node`, `data-pane`, `data-msui-view`, `data-ref`, `data-rail-button`, `data-rail-section`,
// `data-edge-group`, `data-edge-button`, `data-bottom-fold`) and its tabs' roles; nothing here writes it.

import {
  type DockBoxes,
  type DockDragged,
  type DockGroupBox,
  type DockStrip,
  type DockZone,
  dockTargets,
} from './dock-targets.js';
import { edgeHead } from './folds.js';
import { allGroups, edgeNodes, findGroup, findView, type Rect, type ViewRef } from './layout.js';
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

/** The view a tab, a rail button or a folded edge's button shows (its `data-ref`), when it is one of the layout's. */
function refOf(shell: ShellModel, el: Element): ViewRef | undefined {
  const ref = el.getAttribute('data-ref');
  return ref !== null && findView(shell.layout.value, ref) ? ref : undefined;
}

/** The rail's view buttons on screen (its head's and its strip's, not under More) and the view each shows. */
function railViews(shell: ShellModel, root: Element): { buttons: HTMLElement[]; refs: ViewRef[] } {
  const buttons: HTMLElement[] = [];
  const refs: ViewRef[] = [];
  const sel = '[data-rail-section="head"] [data-rail-button], [data-rail-section="strip"] [data-rail-button]';
  for (const b of root.querySelectorAll<HTMLElement>(sel)) {
    if (!ownedBy(root, b) || b.hidden) continue;
    const ref = refOf(shell, b);
    if (ref) {
      buttons.push(b);
      refs.push(ref);
    }
  }
  return { buttons, refs };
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
    const ref = refOf(shell, button);
    return ref ? { dragged: { kind: 'view', ref }, el: button, header: false } : undefined;
  }
  // A folded edge's button (docking L4: it drags its view as the rail's does).
  const edge = target.closest<HTMLElement>('[data-edge-button]');
  if (edge) {
    const ref = refOf(shell, edge);
    return ref ? { dragged: { kind: 'view', ref }, el: edge, header: false } : undefined;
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

function strip(shell: ShellModel, el: Element): DockStrip | undefined {
  const list = el.querySelector('header [role="tablist"]');
  if (!list) return undefined;
  const tabs: Rect[] = [];
  const refs: ViewRef[] = [];
  for (const t of list.querySelectorAll('[role="tab"]')) {
    const ref = refOf(shell, t);
    if (ref === undefined) continue;
    tabs.push(box(t));
    refs.push(ref);
  }
  return { box: box(list), tabs, refs };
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
    groups.push({ id, box: b, strip: strip(shell, el) });
  }
  for (const w of [...l.windows].sort((a, b) => a.z - b.z)) {
    const el = byAttr(root, 'data-window', w.group.id);
    if (!el || el.hidden || !ownedBy(root, el)) continue;
    groups.push({ id: w.group.id, box: box(el), strip: strip(shell, el) });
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

/**
 * The targets of a drag (or of Move to, docking L5), from the frame as it is now: the boxes read once, the zones made with
 * the shell's rules, words and titles. The one source of places.
 */
export function dockPlaces(
  shell: ShellModel,
  root: HTMLElement,
  dragged: DockDragged,
  options: { by?: 'person' | 'app'; unboxed?: boolean } = {},
): { boxes: DockBoxes; zones: DockZone[] } {
  const by = options.by ?? 'person';
  let boxes = dockBoxes(shell, root);
  // Move to lists the groups that draw nothing (a folded column): a drag reaches them by resting on their fold
  if (options.unboxed) {
    const l = shell.layout.value;
    const known = new Set(boxes.groups.map((g) => g.id));
    const folded = allGroups(l)
      .filter((g) => !known.has(g.id) && !l.windows.some((w) => w.group.id === g.id) && shownViews(shell, g).length)
      .map((g): DockGroupBox => ({ id: g.id, box: { x: 0, y: 0, width: 0, height: 0 }, unboxed: true }));
    boxes = { ...boxes, groups: [...boxes.groups, ...folded] };
  }
  // the person's rules (chosen, locked), or the app's (the view's own `moves`)
  const zones = dockTargets(shell.layout.value, dragged, boxes, {
    rules:
      by === 'person'
        ? { locked: shell.locked.value, chosen: (r) => shell.mayMove(r), moves: (r) => shell.view(r)?.moves }
        : { moves: (r) => shell.view(r)?.moves },
    labels: shell.labels,
    title: (r) => shell.paneTitle(r).value,
    windowSize: (r) => shell.view(r)?.size,
  });
  return { boxes, zones };
}

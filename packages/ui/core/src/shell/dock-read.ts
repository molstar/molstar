/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

// What a drag reads of the frame (shell §3.10): the boxes the targets are made from, once at the drag's start (what a
// press is on is `dock-source.ts`, in the shell's own chunk). The frame is read through its data attributes (`data-group`,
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
import { ownedBy, refOf } from './dock-source.js';
import { edgeHead } from './folds.js';
import { allGroups, edgeNodes, findGroup, type Rect, type ViewRef } from './layout.js';
import type { ShellModel } from './shell-model.js';
import { shownViews } from './view-helpers.js';
import { offEdge } from './view-placement.js';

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

/** The shell's element with an attribute of a value (ids are the layout's: no selector built from one). */
function byAttr(root: HTMLElement, attr: string, value: string): HTMLElement | undefined {
  for (const el of root.querySelectorAll<HTMLElement>(`[${attr}]`))
    if (el.getAttribute(attr) === value && ownedBy(root, el)) return el;
  return undefined;
}

/** The part of `r` inside `within` (an empty box at its nearest edge when they do not meet). */
function clip(r: Rect, within: Rect): Rect {
  const x = Math.min(Math.max(r.x, within.x), within.x + within.width);
  const y = Math.min(Math.max(r.y, within.y), within.y + within.height);
  const right = Math.max(x, Math.min(r.x + r.width, within.x + within.width));
  const bottom = Math.max(y, Math.min(r.y + r.height, within.y + within.height));
  return { x, y, width: right - x, height: bottom - y };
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
 * The stage's chrome the guides keep clear of (docking L3): what each of its slots holds, as drawn now: not in a hidden
 * or inert subtree, not empty, not under a window (a box whose middle a window covers is not seen).
 */
function chrome(root: HTMLElement, covers: readonly Rect[]): Rect[] {
  const out: Rect[] = [];
  for (const el of root.querySelectorAll<HTMLElement>('[data-stage-chrome] > *, [data-band-stack] > *')) {
    if (!ownedBy(root, el) || el.closest('[hidden], [inert]')) continue;
    const b = box(el);
    if (b.width <= 0 || b.height <= 0) continue;
    const x = b.x + b.width / 2;
    const y = b.y + b.height / 2;
    if (covers.some((c) => x >= c.x && x < c.x + c.width && y >= c.y && y < c.y + c.height)) continue;
    out.push(b);
  }
  return out;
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
  // `over` (shell §2.1): the part of the main area no docked part covers, from the model (never measured)
  const f = shell.docking === 'over' && shell.mode.value !== 'compact' ? shell.free.value : undefined;
  const free = f && { x: main.x + f.x, y: main.y + f.y, width: f.width, height: f.height };
  const contentEl = root.querySelector('[data-pane="content"]');
  const contentBox = contentEl ? box(contentEl) : main;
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
    content: free ? clip(contentBox, free) : contentBox,
    free,
    groups,
    rail: nav ? { box: box(nav), tabs: rv.buttons.map(box), refs: rv.refs } : undefined,
    avoid: chrome(
      root,
      l.windows.flatMap((w) => groups.filter((g) => g.id === w.group.id).map((g) => g.box)),
    ),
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
  const hasPart = (id: string) => shell.hasPart(id);
  const placed = shell.hasPart('placements') ? shell.placements : undefined;
  const zones = dockTargets(shell.layout.value, dragged, boxes, {
    rules:
      by === 'person'
        ? { locked: shell.locked.value, chosen: (r) => shell.mayMove(r), moves: (r) => shell.view(r)?.moves, hasPart }
        : { moves: (r) => shell.view(r)?.moves, hasPart },
    labels: shell.labels,
    title: (r) => shell.paneTitle(r).value,
    windowSize: (r) => shell.view(r)?.size,
    // the view's own refusal of an edge (shell §2.1, Bands); the lock and the rules are the zone's own
    bandRefusal: (r, edge) => {
      const def = shell.view(r);
      return placed ? placed.refusal(r, 'band', edge, 'app') : def && offEdge(def, edge, shell.labels);
    },
    // over the content and in its place (shell §3.10): under the same rules, the view's own reasons first
    stageRefusal: (r, placement) => placed?.refusal(r, placement, undefined, by),
    stageDrop: (r) => !!placed && shell.view(r)?.placements?.drop === 'stage',
    held: (r) => !!placed?.holds(r),
    placementOf: (r) => placed?.placementOf(r) ?? 'off',
  });
  return { boxes, zones };
}

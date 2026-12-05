/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

// The free rectangle (shell §2.1, Docking): the part of the main area no docked part covers, computed from the main
// area's size and the layout's sizes and folds, never measured. In `beside` the main area ends where the parts begin,
// so it is the whole main area; in `over` the main area fills the shell's box and the parts lie over its margins.

import { derive, type ReadonlyState, State } from '@molstar/core/reactive';
import { columnFolded } from './folds.js';
import { foldPlace } from './fold-place.js';
import {
  DefaultGroupSize,
  edgeNodes,
  type GroupNode,
  type LayoutIndex,
  type LayoutNode,
  layoutIndex,
  RailWidth,
  type Rect,
  type ShellLayout,
} from './layout.js';
import { type Docking, type Insets, type ShellMode, UnmeasuredArea } from './shell-types.js';

/** A column folded to its edge (px; `--msui-shell-edge`, shell §3.3): the left strip of its views' buttons. */
export const EdgeWidth = 28;

/** No inset: the free rectangle is the whole main area (`beside`, or nothing docked). */
export const NoFreeInsets: Insets = Object.freeze({ top: 0, right: 0, bottom: 0, left: 0 });

type Area = { readonly width: number; readonly height: number };

/**
 * What the parts docked over the main area cover of each of its edges in `over` (shell §2.1): along the path from the
 * tree's root to the main area, each sibling that shows at its size (a column, the bottom group, a group beside the
 * main area); a left column folded whole as its edge strip, the bottom group folded as nothing (its button is the
 * rail's, or a handle over the main area), the rail at the right (the right column's fold). What shows is what the
 * docked tree draws (`dock-tree.tsx`'s `nodeShows`), `groupShows` the model's (a group with a view that shows).
 */
export function overInsets(l: ShellLayout, groupShows: (g: GroupNode) => boolean): Insets {
  const ix = layoutIndex(l);
  let top = 0;
  let right = 0;
  let bottom = 0;
  let left = 0;
  let n: LayoutNode = l.root;
  while (n.kind === 'split') {
    const at = n.children.findIndex((c) => holdsMain(c));
    if (at < 0) break;
    const row = n.dir === 'row';
    for (let i = 0; i < n.children.length; i++) {
      const c = n.children[i];
      if (i === at || !shows(l, ix, c, groupShows)) continue;
      const size = (c as GroupNode).size ?? DefaultGroupSize;
      if (row) {
        if (i < at) left += size;
        else right += size;
      } else if (i < at) top += size;
      else bottom += size;
    }
    n = n.children[at];
  }
  const e = edgeNodes(l.root);
  if (e.left && !shows(l, ix, e.left, groupShows) && anyShown(e.left, groupShows)) left += EdgeWidth;
  if (ix.rail && l.rail) right += RailWidth;
  return top || right || bottom || left ? { top, right, bottom, left } : NoFreeInsets;
}

/** Whether a node holds the shell's main area (`main`). */
function holdsMain(n: LayoutNode): boolean {
  if (n.kind === 'main') return true;
  if (n.kind !== 'split') return false;
  for (const c of n.children) if (holdsMain(c)) return true;
  return false;
}

/** Whether a node of the shell's tree draws (`nodeShows`, pure on the layout). */
function shows(l: ShellLayout, ix: LayoutIndex, n: LayoutNode, groupShows: (g: GroupNode) => boolean): boolean {
  if (n.kind === 'main' || n.kind === 'content') return true;
  if (n.kind === 'group') {
    if (!groupShows(n)) return false;
    if (!l.rail && ix.rightGroups.has(n.id)) return false;
    const place = foldPlace(l, n.id);
    if (!place) return true;
    if (place.head.fold) return false;
    return place.home === 'bottom' || !columnFolded(l, place.home, (g) => !g.fold && groupShows(g));
  }
  for (const c of n.children) if (shows(l, ix, c, groupShows)) return true;
  return false;
}

/** Whether a container has a group with a view that shows (its folded part draws buttons). */
function anyShown(n: LayoutNode, groupShows: (g: GroupNode) => boolean): boolean {
  if (n.kind === 'group') return groupShows(n);
  if (n.kind !== 'split') return false;
  for (const c of n.children) if (anyShown(c, groupShows)) return true;
  return false;
}

const sameInsets = (a: Insets, b: Insets) =>
  a === b || (a.top === b.top && a.right === b.right && a.bottom === b.bottom && a.left === b.left);

const sameRect = (a: Rect, b: Rect) =>
  a === b || (a.x === b.x && a.y === b.y && a.width === b.width && a.height === b.height);

/** The free rectangle: the main area (the unmeasured one before `setArea`) less `insets`, never negative. */
export function freeRectOf(area: Area, insets: Insets): Rect {
  const width = area.width > 0 ? area.width : UnmeasuredArea.width;
  const height = area.height > 0 ? area.height : UnmeasuredArea.height;
  const x = Math.min(insets.left, width);
  const y = Math.min(insets.top, height);
  return { x, y, width: Math.max(0, width - x - insets.right), height: Math.max(0, height - y - insets.bottom) };
}

/** What the free rectangle reads of the model's chrome (`ShellChrome`) and registry (`ViewRegistry`). */
export interface FreeSources {
  readonly areaState: ReadonlyState<Area>;
  readonly expandedState: ReadonlyState<boolean>;
  readonly modeState: ReadonlyState<ShellMode>;
}

/**
 * The free rectangle as states (shell §2.1), a collaborator of `ShellModel`: a new value only at a write that moves an
 * edge (an unrelated write, a drag's frame keep the same object). Expanded or compact, nothing is docked over the main
 * area. A group shows by `groupShows` (the model's), read again as the views registered and those flagged off change.
 */
export class FreeRect {
  readonly insets: ReadonlyState<Insets>;
  readonly free: ReadonlyState<Rect>;

  constructor(
    docking: Docking,
    layout: ReadonlyState<ShellLayout>,
    chrome: FreeSources,
    registry: { readonly views: ReadonlyState<unknown>; readonly absent: ReadonlyState<unknown> },
    groupShows: (g: GroupNode) => boolean,
  ) {
    const away = derive([chrome.expandedState, chrome.modeState], (e, m) => e || m === 'compact');
    this.insets =
      docking === 'over'
        ? derive(
            [layout, registry.views, registry.absent, away],
            (l, _v, _a, a) => (a ? NoFreeInsets : overInsets(l, groupShows)),
            sameInsets,
          )
        : new State(NoFreeInsets).asReadonly;
    this.free = derive([chrome.areaState, this.insets], freeRectOf, sameRect);
  }
}

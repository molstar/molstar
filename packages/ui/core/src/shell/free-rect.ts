/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

// The free rectangle (shell §2.1, Docking): the part of the main area no docked part covers, computed from the main
// area's size and the layout's sizes and folds, never measured. In `beside` the main area ends where the parts begin,
// so it is the whole main area; in `over` the main area fills the shell's box and the parts lie over its margins.

import { derive, type ReadonlyState, State } from '@molstar/core/reactive';
import {
  containsLeaf,
  DefaultGroupSize,
  type GroupNode,
  type Home,
  type LayoutNode,
  mainNode,
  RailWidth,
  type Rect,
  type ShellLayout,
  type SplitNode,
  type ViewRef,
} from './layout.js';
import { foldsContainer } from './fold-place.js';
import { paneNodeIn } from './region-sizes.js';
import { type Docking, type Insets, type ShellMode, type ShellViewDef, UnmeasuredArea } from './shell-types.js';
import { type PaneRects, paneRectsOf, samePaneRects } from './pane-rects.js';
import { insetRect, NoInsets, NoPartInsets, type PartInsets, sumInsets } from './part-insets.js';

/** A column folded to its edge (px; `--msui-shell-edge`, shell §3.3): the left strip of its views' buttons. */
export const EdgeWidth = 28;

/** No inset: the free rectangle is the whole main area (`beside`, or nothing docked). */
export const NoFreeInsets: Insets = NoInsets;

type Area = { readonly width: number; readonly height: number };

/**
 * Whether a group has a view that shows (`ShellModel`'s: registered, not absent, not hidden), in the layout asked about:
 * a write asks it of the layout it makes, before that is the one shown.
 */
export type GroupShows = (g: GroupNode, l?: ShellLayout) => boolean;

/**
 * What the parts docked over the main area cover of each of its edges in `over` (shell §2.1): along the path from the
 * tree's root to the main area, each sibling that shows at its size (a column, the bottom group, a group beside the
 * main area); a left column folded whole as its edge strip, the bottom group folded as nothing (its button is the
 * rail's, or a handle over the main area), the rail at the right (the right column's fold; without it, `rail`, its edge
 * strip, as the left's). `rtl`: the docked tree lies mirrored (a right-to-left page), so the left column covers the right
 * edge. What shows is what the docked tree draws (`dock-tree.tsx`'s `nodeShows`), `groupShows` the model's (a group with a view that shows). Read
 * from the tree's places, nothing made but the result: a splitter drag writes the layout every frame.
 */
export function overInsets(l: ShellLayout, groupShows: GroupShows, rail = true, rtl = false): Insets {
  let top = 0;
  let right = 0;
  let bottom = 0;
  let left = 0;
  const root = l.root;
  const rootRow = root.kind === 'split' && root.dir === 'row';
  // the edge containers (shell §2): the root row's first and last children, the bottom of the node holding main
  const middle = rootRow ? root.children[mainIndex(root)] : root;
  let n: LayoutNode = root;
  while (n.kind === 'split') {
    const at = mainIndex(n);
    if (at < 0) break;
    const row = n.dir === 'row';
    const last = n.children.length - 1;
    for (let i = 0; i <= last; i++) {
      if (i === at) continue;
      const c = n.children[i];
      let home: Home | undefined;
      if (n === root && rootRow) home = i === 0 ? 'left' : i === last ? 'right' : undefined;
      else if (n === middle && !row && i === last) home = 'bottom';
      if (!(home ? containerShows(l, c, home, groupShows) : anyShown(c, groupShows, l))) {
        if (hasEdge(home, rail) && anyShown(c, groupShows, l)) {
          if (home === 'left') left += EdgeWidth;
          else right += EdgeWidth;
        }
        continue;
      }
      const size = (c as GroupNode).size ?? DefaultGroupSize;
      if (row) {
        if (i < at) left += size;
        else right += size;
      } else if (i < at) top += size;
      else bottom += size;
    }
    n = n.children[at];
  }
  if (rail && l.rail && rootRow && headOf(root.children[root.children.length - 1], 'right')) right += RailWidth;
  if (!(top || right || bottom || left)) return NoFreeInsets;
  return rtl ? { top, right: left, bottom, left: right } : { top, right, bottom, left };
}

/** Whether an edge container folded whole draws a strip of its views' buttons (shell §3.3): the left's, the right's without a rail. */
export function hasEdge(home: Home | undefined, rail: boolean): boolean {
  return home === 'left' || (home === 'right' && !rail);
}

/** The child of a split that holds the main area, or -1. */
function mainIndex(n: SplitNode): number {
  for (let i = 0; i < n.children.length; i++) if (holdsMain(n.children[i])) return i;
  return -1;
}

/** Whether a node holds the shell's main area (`main`). */
function holdsMain(n: LayoutNode): boolean {
  if (n.kind === 'main') return true;
  if (n.kind !== 'split') return false;
  for (const c of n.children) if (holdsMain(c)) return true;
  return false;
}

/** An edge container's head (`containerFolded`'s: the right column's toward the shell's edge, else its first group). */
function headOf(c: LayoutNode | undefined, home: Home): GroupNode | undefined {
  let h = c;
  while (h?.kind === 'split')
    h = home === 'right' && h.dir === 'row' ? h.children[h.children.length - 1] : h.children[0];
  return h?.kind === 'group' ? h : undefined;
}

/**
 * Whether an edge container draws in the tree (`nodeShows` over its groups): a side column unless its head is folded
 * whole (the person's fold or the shell's) or none of its groups is open (the right one not while the rail is hidden); the bottom unless every group that shows is
 * its folded head.
 */
export function containerShows(l: ShellLayout, c: LayoutNode, home: Home, groupShows: GroupShows): boolean {
  const head = headOf(c, home);
  if (home === 'bottom') return anyShownBut(c, head?.fold ? head : undefined, groupShows, l);
  if (home === 'right' && !l.rail) return false;
  return !foldsContainer(head, home) && anyOpen(c, groupShows, l);
}

/** Whether a container has a group with a view that shows (its folded part draws buttons). */
export function anyShown(n: LayoutNode, groupShows: GroupShows, l: ShellLayout): boolean {
  return anyShownBut(n, undefined, groupShows, l);
}

function anyShownBut(n: LayoutNode, skip: GroupNode | undefined, groupShows: GroupShows, l: ShellLayout): boolean {
  if (n.kind === 'group') return n !== skip && groupShows(n, l);
  if (n.kind !== 'split') return false;
  for (const c of n.children) if (anyShownBut(c, skip, groupShows, l)) return true;
  return false;
}

/** Whether a container has an open group (not folded) with a view that shows. */
function anyOpen(n: LayoutNode, groupShows: GroupShows, l: ShellLayout): boolean {
  if (n.kind === 'group') return !n.fold && groupShows(n, l);
  if (n.kind !== 'split') return false;
  for (const c of n.children) if (anyOpen(c, groupShows, l)) return true;
  return false;
}

export const sameInsets = (a: Insets, b: Insets) =>
  a === b || (a.top === b.top && a.right === b.right && a.bottom === b.bottom && a.left === b.left);

export const sameRect = (a: Rect, b: Rect) =>
  a === b || (a.x === b.x && a.y === b.y && a.width === b.width && a.height === b.height);

/** The free rectangle: the main area (the unmeasured one before `setArea`) less `insets`, never negative. */
export function freeRectOf(area: Area, insets: Insets): Rect {
  const width = area.width > 0 ? area.width : UnmeasuredArea.width;
  const height = area.height > 0 ? area.height : UnmeasuredArea.height;
  const x = Math.min(insets.left, width);
  const y = Math.min(insets.top, height);
  return { x, y, width: Math.max(0, width - x - insets.right), height: Math.max(0, height - y - insets.bottom) };
}

/**
 * What the panes beside the app's content take of the free rectangle (shell §2.1): along the path from the region's
 * root to the content, each sibling that shows at its size (a pane of only hidden or absent views takes none). None
 * while nothing is beside the content: the same object, so the content's share stays `free` itself.
 */
export function regionInsets(l: ShellLayout, groupShows: GroupShows): Insets {
  let top = 0;
  let right = 0;
  let bottom = 0;
  let left = 0;
  let n: LayoutNode | undefined = mainNode(l).root;
  while (n?.kind === 'split') {
    const at = n.children.findIndex((c) => containsLeaf(c, 'content'));
    if (at < 0) break;
    for (let i = 0; i < n.children.length; i++) {
      const c = n.children[i];
      if (i === at || !anyShown(c, groupShows, l)) continue;
      const size = (c as GroupNode).size ?? DefaultGroupSize;
      if (n.dir === 'row') {
        if (i < at) left += size;
        else right += size;
      } else if (i < at) top += size;
      else bottom += size;
    }
    n = n.children[at];
  }
  return top || right || bottom || left ? { top, right, bottom, left } : NoFreeInsets;
}

/** The content's share (`contentRect`): `free` less what the panes beside it take, never negative; `free` itself when none. */
export function contentRectOf(free: Rect, insets: Insets): Rect {
  if (insets === NoFreeInsets) return free;
  const x = free.x + Math.min(insets.left, free.width);
  const y = free.y + Math.min(insets.top, free.height);
  const width = Math.max(0, free.width - (x - free.x) - insets.right);
  const height = Math.max(0, free.height - (y - free.y) - insets.bottom);
  return { x, y, width, height };
}

/** What the free rectangle reads of the model's chrome (`ShellChrome`) and registry (`ViewRegistry`). */
export interface FreeSources {
  readonly areaState: ReadonlyState<Area>;
  readonly rtlState: ReadonlyState<boolean>;
  readonly expandedState: ReadonlyState<boolean>;
  readonly modeState: ReadonlyState<ShellMode>;
}

/**
 * The free rectangle as states (shell §2.1), a collaborator of `ShellModel`: a new value only at a write that moves an
 * edge (an unrelated write, a drag's frame keep the same object), the content's share likewise. Expanded or compact,
 * nothing is docked over the main area. A group shows by `groupShows` (the model's), read again as the views registered
 * and those flagged off change. The bands (shell §2.1, Bands) lie in the part no docked part covers (`docked`): the
 * pushing ones take its edges (`frame`: the region's box, every pane inside them), the ones over the content lie on its
 * pane (`free`: what is left).
 */
export class FreeRect {
  readonly insets: ReadonlyState<Insets>;
  readonly free: ReadonlyState<Rect>;
  /** The content's share of `free` (shell §2.1): less the panes placed beside it in the region; `free` under a maximize. */
  readonly contentRect: ReadonlyState<Rect>;
  /** The part of the main area no docked part covers, and its insets (the bands lie in it). */
  readonly docked: ReadonlyState<Rect>;
  readonly dockedInsets: ReadonlyState<Insets>;
  /** The region's box (shell §2.1, Bands): `docked` inside the pushing bands. */
  readonly frame: ReadonlyState<Rect>;
  /** Each pane's rectangle in it (`paneRectsOf`). */
  readonly paneRects: ReadonlyState<PaneRects>;
  /** What the parts along the content's edges take of it, together (`PartModel.insets`: the bands). */
  readonly parts: ReadonlyState<PartInsets>;
  /**
   * The content's rectangle from the content's own box (shell §2.1, The content share's insets): the box the app's
   * content fills (in `beside` its pane, in `over` the main area inside the pushing bands), to the content's share
   * (the panes beside it and the docked parts in `over`, the bands over it). Under a maximize, as without it.
   */
  readonly contentBoxInsets: ReadonlyState<Insets>;

  /**
   * `options`: where the main area ends (`docking`, default `beside`), whether there is a `rail` (default yes). `along`: starts the parts, given where they lie,
   * and returns what each takes of the content's edges.
   */
  constructor(
    options: { readonly docking?: Docking; readonly rail?: boolean },
    layout: ReadonlyState<ShellLayout>,
    chrome: FreeSources,
    registry: {
      readonly views: ReadonlyState<ReadonlyMap<string, ShellViewDef>>;
      readonly absent: ReadonlyState<ReadonlySet<string>>;
    },
    groupShows: GroupShows,
    maximized: ReadonlyState<string | undefined>,
    paneOf: (g: GroupNode) => ViewRef | undefined,
    along: (within: Pick<FreeRect, 'docked' | 'dockedInsets'>) => readonly ReadonlyState<PartInsets>[],
  ) {
    const docking = options.docking ?? 'beside';
    const away = derive([chrome.expandedState, chrome.modeState], (e, m) => e || m === 'compact');
    this.dockedInsets =
      docking === 'over'
        ? derive(
            [layout, registry.views, registry.absent, away, chrome.rtlState],
            (l, _v, _a, a, rtl) => (a ? NoFreeInsets : overInsets(l, groupShows, options.rail, rtl)),
            sameInsets,
          )
        : new State(NoFreeInsets).asReadonly;
    this.docked = derive([chrome.areaState, this.dockedInsets], freeRectOf, sameRect);
    const { views, absent } = registry;
    const docked = this.docked;
    // the panes beside the content (its box in the region), and a pane other than the content maximized (`replace`)
    const beside = derive([layout, views, absent], (l) => regionInsets(l, groupShows), sameInsets);
    const alone = derive(maximized, (m) => !!m && m !== 'content');
    const taken = along(this);
    this.parts =
      taken.length === 0
        ? new State(NoPartInsets).asReadonly
        : taken.length === 1
          ? taken[0]
          : derive([...taken], (...all: PartInsets[]) => ({
              push: sumInsets(...all.map((x) => x.push)),
              over: sumInsets(...all.map((x) => x.over)),
            }));
    this.frame = derive([docked, this.parts], (d, g) => insetRect(d, g.push), sameRect);
    // the region's tree and what is hidden kept while unchanged: a write that moves no pane computes nothing
    const root = derive(layout, (l) => mainNode(l).root);
    const hidden = derive(layout, (l) => l.hidden);
    this.paneRects = derive(
      [root, this.frame, maximized, hidden, views, absent],
      (r, box, m) => paneRectsOf(r, box, groupShows, paneOf, m && paneNodeIn(layout.value, m)),
      samePaneRects,
    );
    // the free rectangle: the frame less what lies over the content
    this.free = derive([this.frame, this.parts], (f, g) => insetRect(f, g.over), sameRect);
    this.insets = derive(
      [this.dockedInsets, this.parts],
      (di, g) => (g.push === NoInsets && g.over === NoInsets ? di : sumInsets(di, g.push, g.over)),
      sameInsets,
    );
    // the content's share: its pane less the bands over it; under a `replace`, the free rectangle
    this.contentRect = derive(
      [this.free, this.frame, beside, alone, this.parts],
      (f, box, b, a, g) => (a ? f : insetRect(contentRectOf(box, b), g.over)),
      sameRect,
    );
    // The content share's insets (shell §2.1): `beside`, the bands over the content (its pane is its box); `over`, the
    // content fills the main area: the distance from each edge to its share, an edge with a pushing band from its
    // inner edge (the region's box ends there).
    this.contentBoxInsets =
      docking === 'over'
        ? derive(
            [docked, this.frame, beside, this.parts, chrome.areaState],
            (d, f, b, g, area) => {
              const width = area.width > 0 ? area.width : UnmeasuredArea.width;
              const height = area.height > 0 ? area.height : UnmeasuredArea.height;
              const c = insetRect(contentRectOf(f, b), g.over);
              const { push } = g;
              const top = c.y - (push.top && d.y + push.top);
              const left = c.x - (push.left && d.x + push.left);
              const right = Math.max(0, (push.right ? f.x + f.width : width) - c.x - c.width);
              const bottom = Math.max(0, (push.bottom ? f.y + f.height : height) - c.y - c.height);
              return top || right || bottom || left ? { top, right, bottom, left } : NoFreeInsets;
            },
            sameInsets,
          )
        : derive(this.parts, (g) => g.over, sameInsets);
  }
}

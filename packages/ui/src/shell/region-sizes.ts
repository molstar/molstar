/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

import { eachColumn } from './crowded.js';
import {
  clampRect,
  findView,
  type GroupNode,
  gridPeers,
  inRegion,
  type LayoutIndex,
  type LayoutNode,
  MinGroupSize,
  MinMainSize,
  MinPaneSize,
  RailWidth,
  type Rect,
  resizeNode,
  type ShellLayout,
  type SplitNode,
  setSizes,
  setWindowRect,
  type ViewRef,
  mainNode,
} from './layout.js';

/** The main area's size, as the model keeps it (0 while it is not measured). */
type Area = { readonly width: number; readonly height: number };

/**
 * A pane id after a layout write (shell §2.1): itself, the view its region group shows now (a tab switch), or
 * undefined when it is no pane (a pane: a view in a window or in the region, its top included; the content). The
 * maximized one (`maximized`) is a pane that can show alone: not the top group's, not the content without a region;
 * a view shown in the region outside it (`reveal`) ends it.
 */
export function followPane(ix: LayoutIndex, pane: string, maximized: boolean, reveal?: ViewRef): string | undefined {
  let group: string | undefined;
  let next = pane;
  if (pane === 'content') {
    if (maximized && !ix.main.root) return undefined;
  } else {
    const place = ix.views.get(pane);
    if (!place) return undefined;
    // A window's maximized view is held by its ref (out of its window); its active pane follows its tabs.
    if (place.window) return maximized ? pane : (place.group.active ?? pane);
    if (!(maximized ? ix.regionNodes : ix.regionGroups).has(place.group.id)) return undefined;
    group = place.group.id;
    next = place.group.active ?? pane;
  }
  if (reveal === undefined) return next;
  const shown = ix.views.get(reveal);
  if (!shown || shown.window || !ix.regionGroups.has(shown.group.id)) return next;
  return shown.group.id === group ? next : undefined;
}

/**
 * The windows as a layout write leaves them (shell §2): each at least its views' least size (`minSize`), inside the
 * main area when it is measured. The same layout when every window is.
 */
export function fitWindows(
  l: ShellLayout,
  area: Area,
  minSizeOf: (ref: ViewRef) => { readonly width: number; readonly height: number } | undefined,
): ShellLayout {
  let next = l;
  for (const w of l.windows) {
    let { width, height } = w.rect;
    for (const v of w.group.views) {
      const min = minSizeOf(v);
      if (min) {
        width = Math.max(width, min.width);
        height = Math.max(height, min.height);
      }
    }
    let r: Rect = width === w.rect.width && height === w.rect.height ? w.rect : { ...w.rect, width, height };
    if (area.width && area.height) r = clampRect(r, area);
    const same = r.x === w.rect.x && r.y === w.rect.y && r.width === w.rect.width && r.height === w.rect.height;
    if (!same) next = setWindowRect(next, w.group.id, r);
  }
  return next;
}

/** How many panes of the main area's region show (the content and the groups with a view that shows), up to `max`. */
export function regionPanes(root: LayoutNode | undefined, max: number, groupShows: (g: GroupNode) => boolean): number {
  if (!root) return 1;
  let count = 0;
  const walk = (n: LayoutNode) => {
    if (count >= max) return;
    if (n.kind === 'content' || (n.kind === 'group' && groupShows(n))) count++;
    else if (n.kind === 'split') for (const c of n.children) walk(c);
  };
  walk(root);
  return count;
}

/**
 * The panes in the main area's bottom corners, of those that show: down the last child of each column, the first or
 * last of each row.
 */
export function cornerPanes(
  root: LayoutNode | undefined,
  groupShows: (g: GroupNode) => boolean,
): { left?: string; right?: string } {
  if (!root) return { left: 'content', right: 'content' };
  const shows = (n: LayoutNode): boolean =>
    n.kind === 'content' || (n.kind === 'group' ? groupShows(n) : n.kind === 'split' && n.children.some(shows));
  const walk = (n: LayoutNode, side: 'left' | 'right'): string | undefined => {
    if (n.kind === 'content') return 'content';
    if (n.kind === 'group') return n.active ?? n.views[0];
    if (n.kind !== 'split') return undefined;
    const fromEnd = n.dir === 'column' || side === 'right';
    let c: LayoutNode | undefined;
    if (!fromEnd) c = n.children.find(shows);
    else for (let i = n.children.length - 1; i >= 0 && !c; i--) if (shows(n.children[i])) c = n.children[i];
    return c && walk(c, side);
  };
  return { left: walk(root, 'left'), right: walk(root, 'right') };
}

export function paneNodeIn(l: ShellLayout, pane: string): string | undefined {
  if (pane === 'content') return pane;
  const place = findView(l, pane);
  return place && !place.window && inRegion(l, place.group.id) ? place.group.id : undefined;
}

/**
 * The region's sizes kept within the main area (shell §2.1): in each split, its sized children leave the child that
 * takes the rest its least size (its even share of the room, at most `MinMainSize`); over that, `prefer` (the node
 * being resized, with its grid peers) gives way first, then the rest shrink in proportion, each at least
 * `MinPaneSize`. Nothing while the main area's size is not known. Why: a main area made smaller (a window, a panel
 * opened beside it) must not squeeze the content to nothing.
 */
export function clampRegion(l: ShellLayout, area: Area, prefer?: string): ShellLayout {
  const root = mainNode(l).root;
  if (!area.width || !area.height || root?.kind !== 'split') return l;
  const preferred = prefer ? new Set([prefer, ...gridPeers(l, prefer)]) : undefined;
  const sizes = new Map<string, number>();
  const walk = (n: LayoutNode, width: number, height: number) => {
    if (n.kind !== 'split') return;
    const row = n.dir === 'row';
    const room = row ? width : height;
    const now = new Map<string, number>();
    let total = 0;
    for (const c of n.children) {
      if ((c.kind === 'group' || c.kind === 'split') && c.size !== undefined) {
        now.set(c.id, c.size);
        total += c.size;
      }
    }
    const flex = n.children.length - now.size;
    const least = Math.min(MinMainSize, Math.max(MinPaneSize, Math.round(room / n.children.length)));
    let over = total - (room - flex * least);
    if (over > 0) {
      for (const [id, s] of now) {
        if (!preferred?.has(id) || over <= 0) continue;
        const to = Math.max(MinPaneSize, s - over);
        over -= s - to;
        now.set(id, to);
      }
      if (over > 0) {
        let rest = 0;
        for (const [id, s] of now) if (!preferred?.has(id)) rest += s;
        const k = rest > 0 ? Math.max(0, rest - over) / rest : 0;
        for (const [id, s] of now) if (!preferred?.has(id)) now.set(id, Math.max(MinPaneSize, Math.floor(s * k)));
      }
      for (const c of n.children) {
        const s = now.get(c.id);
        if (s !== undefined && s !== (c as GroupNode | SplitNode).size) sizes.set(c.id, s);
      }
    }
    let used = 0;
    for (const s of now.values()) used += s;
    for (const c of n.children) {
      const s = now.get(c.id) ?? Math.max(0, room - used);
      walk(c, row ? s : width, row ? height : s);
    }
  };
  walk(root, area.width, area.height);
  return sizes.size ? setSizes(l, sizes) : l;
}

/**
 * The docked sizes of the columns beside the main area kept within the shell's width (shell §3.3, Splitters): the
 * columns on the path from the root to the main area (`eachColumn`: the side columns, folded too, so one unfolded
 * fits; a group beside the main area while a view of it shows), the rail and the main area's least size
 * (`MinMainSize`) fit; the largest gives way first, to its least. What gave way is kept (`#wantedSizes`) and given back first as the shell widens. Nothing
 * while the width is not known.
 */
export function clampSizes(
  l: ShellLayout,
  width: number,
  wanted: Map<string, number>,
  groupShows: (g: GroupNode) => boolean,
): ShellLayout {
  if (!width || l.root.kind !== 'split' || l.root.dir !== 'row') return l;
  const room = width - (l.rail ? RailWidth : 0) - MinMainSize;
  const sizedOf = (n: ShellLayout) => {
    const out: (GroupNode | SplitNode)[] = [];
    eachColumn(n, groupShows, (c, side, takes) => {
      // a column beside the main area whose views are all hidden takes no width (a side column folded keeps its size)
      if (!side && takes === 'none') return;
      if ((c.kind === 'group' || c.kind === 'split') && c.size !== undefined) out.push(c);
    });
    return out;
  };
  const present = new Set(sizedOf(l).map((c) => c.id));
  for (const id of [...wanted.keys()]) if (!present.has(id)) wanted.delete(id);
  let next = wanted.size ? setSizes(l, wanted) : l;
  for (let guard = 0; guard < 8; guard++) {
    const sized = sizedOf(next);
    const total = sized.reduce((t, c) => t + (c.size ?? 0), 0);
    if (total <= room || !sized.length) break;
    const largest = sized.reduce((a, b) => ((b.size ?? 0) > (a.size ?? 0) ? b : a));
    const over = total - room;
    const to = Math.max(MinGroupSize, (largest.size ?? 0) - over);
    if (to === largest.size) break;
    if (!wanted.has(largest.id)) wanted.set(largest.id, largest.size ?? to);
    next = resizeNode(next, largest.id, to);
  }
  // a node back at its size has nothing more to get back
  for (const c of sizedOf(next)) if (wanted.get(c.id) === c.size) wanted.delete(c.id);
  return next;
}

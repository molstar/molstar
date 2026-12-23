/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

// The panes' rectangles (shell §2.1, The panes' rectangles): where each pane of the main area's region lies, computed
// from the region's tree and its box, never measured. DOM-free; the tree drawn takes the same child to flex.

import type { GroupShows } from './free-rect.js';
import {
  containsLeaf,
  DefaultGroupSize,
  type GroupNode,
  type LayoutNode,
  type Rect,
  type SplitNode,
  type ViewRef,
} from './layout.js';

/** The panes that show, by what each shows: `content`, or its open view's ref. */
export type PaneRects = ReadonlyMap<'content' | ViewRef, Rect>;

/**
 * The child of a split that takes the rest: the one holding the main area (`leaf`), else the first that shows open with
 * no size, else the first that shows open (a folded group gives its height to the other). What is away (another
 * pane maximized) is neither.
 */
export function flexIndex(
  n: SplitNode,
  holdsLeaf: (n: LayoutNode) => boolean,
  open: (n: LayoutNode) => boolean,
): number {
  let flex = n.children.findIndex(holdsLeaf);
  if (flex < 0) flex = n.children.findIndex((c) => (c as GroupNode).size === undefined && open(c));
  if (flex < 0) flex = n.children.findIndex(open);
  return Math.max(0, flex);
}

/**
 * The panes of the region `root` (none: the content alone) in `box`, as the tree draws them: a split's children side by
 * side at their sizes, one taking the rest; a pane whose views are all hidden or absent, none. `paneOf`: the view a
 * group shows. `alone`: the maximized pane, by its node (the content's is `content`), the whole box.
 */
export function paneRectsOf(
  root: LayoutNode | undefined,
  box: Rect,
  groupShows: GroupShows,
  paneOf: (g: GroupNode) => ViewRef | undefined,
  alone?: string,
): PaneRects {
  const out = new Map<'content' | ViewRef, Rect>();
  if (!root) return out.set('content', box);
  const shows = (n: LayoutNode): boolean =>
    n.kind === 'group'
      ? groupShows(n) && (alone === undefined || n.id === alone)
      : n.kind === 'split'
        ? n.children.some(shows)
        : alone === undefined || alone === 'content';
  const holdsContent = (n: LayoutNode) => containsLeaf(n, 'content') && shows(n);
  const walk = (n: LayoutNode, x: number, y: number, width: number, height: number): void => {
    if (n.kind !== 'split') {
      const pane = n.kind === 'group' ? paneOf(n) : 'content';
      if (pane) out.set(pane, { x, y, width, height });
      return;
    }
    const row = n.dir === 'row';
    const flex = flexIndex(n, holdsContent, shows);
    const sizeOf = (c: LayoutNode) => (c as GroupNode).size ?? DefaultGroupSize;
    let rest = row ? width : height;
    n.children.forEach((c, i) => {
      if (i !== flex && shows(c)) rest -= sizeOf(c);
    });
    let at = row ? x : y;
    n.children.forEach((c, i) => {
      if (!shows(c)) return;
      const size = i === flex ? Math.max(0, rest) : sizeOf(c);
      if (row) walk(c, at, y, size, height);
      else walk(c, x, at, width, size);
      at += size;
    });
  };
  walk(root, box.x, box.y, box.width, box.height);
  return out;
}

export function samePaneRects(a: PaneRects, b: PaneRects): boolean {
  if (a === b) return true;
  if (a.size !== b.size) return false;
  for (const [pane, r] of a) {
    const t = b.get(pane);
    if (!t || r.x !== t.x || r.y !== t.y || r.width !== t.width || r.height !== t.height) return false;
  }
  return true;
}

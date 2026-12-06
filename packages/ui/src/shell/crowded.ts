/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

// The crowded rule (shell §3.3): the columns beside the main area read along the path from the tree's root to it (the
// side columns and a group beside the main area), what each takes of the shell's width, and the side column that folds
// when even their least sizes leave the main area under `MinMainSize`. Pure, DOM-free: read from the tree's places,
// nothing made on a write that is not crowded (every layout write passes through it).

import { edgeHead, foldPlace } from './fold-place.js';
import { foldGroup } from './folds.js';
import { anyShown, containerShows, EdgeWidth } from './free-rect.js';
import {
  type GroupNode,
  type LayoutNode,
  MinGroupSize,
  MinMainSize,
  RailWidth,
  type ShellLayout,
  type SplitNode,
} from './layout.js';

/** A side column (an edge container at the left or the right): the ones the crowded rule folds. */
export type SideColumn = 'left' | 'right';

/** What a column beside the main area takes of the width: its size, its edge strip (a folded left column) or nothing. */
export type ColumnTakes = 'size' | 'edge' | 'none';

const Bit: Readonly<Record<SideColumn, number>> = { left: 1, right: 2 };
const Sides: readonly SideColumn[] = ['left', 'right'];

function holdsMain(n: LayoutNode): boolean {
  if (n.kind === 'main') return true;
  return n.kind === 'split' && n.children.some(holdsMain);
}

/**
 * Each column beside the main area (the children of the row splits on the path from the root to it, not the one
 * holding it), with its side column (the root row's first and last) and what it takes: a side column that draws its
 * size, a folded left column its edge, a column of only hidden views nothing; any other column its size while a view
 * of it shows (as the free rectangle reads them, `free-rect.ts`).
 */
export function eachColumn(
  l: ShellLayout,
  groupShows: (g: GroupNode) => boolean,
  visit: (node: LayoutNode, side: SideColumn | undefined, takes: ColumnTakes) => void,
): void {
  const root = l.root;
  let n: LayoutNode = root;
  while (n.kind === 'split') {
    const at = n.children.findIndex(holdsMain);
    if (at < 0) return;
    if (n.dir === 'row') {
      const last = n.children.length - 1;
      for (let i = 0; i <= last; i++) {
        if (i === at) continue;
        const c = n.children[i];
        const side = n === root ? (i === 0 ? 'left' : i === last ? 'right' : undefined) : undefined;
        if (side ? containerShows(l, c, side, groupShows) : anyShown(c, groupShows)) visit(c, side, 'size');
        else visit(c, side, side === 'left' && anyShown(c, groupShows) ? 'edge' : 'none');
      }
    }
    n = n.children[at];
  }
}

/** A column's least width: a group's (`MinGroupSize`), a row of groups side by side the sum of theirs. */
function leastOf(n: LayoutNode): number {
  if (n.kind !== 'split' || n.dir !== 'row') return MinGroupSize;
  let w = 0;
  for (const c of (n as SplitNode).children) w += leastOf(c);
  return w;
}

/** The least width the columns beside the main area and the rail take of the shell's (px). */
export function leastWidth(l: ShellLayout, groupShows: (g: GroupNode) => boolean): number {
  let w = l.rail ? RailWidth : 0;
  eachColumn(l, groupShows, (c, _, takes) => {
    if (takes === 'size') w += leastOf(c);
    else if (takes === 'edge') w += EdgeWidth;
  });
  return w;
}

/** The side columns that draw at their size, as bits (left 1, right 2). */
export function openColumns(l: ShellLayout, groupShows: (g: GroupNode) => boolean): number {
  let open = 0;
  eachColumn(l, groupShows, (_, side, takes) => {
    if (side && takes === 'size') open |= Bit[side];
  });
  return open;
}

/** Whether the side column folds whole (its head has an edge fold place: the left strip, the rail). */
function foldable(l: ShellLayout, side: SideColumn): string | undefined {
  const head = edgeHead(l, side);
  return head && foldPlace(l, head.id)?.kind === 'edge' ? head.id : undefined;
}

/**
 * The side columns in the order they opened (shell §3.3, the crowded rule), and the rule: when the open columns' least
 * sizes leave the main area under `MinMainSize` of the shell's `width`, the side column opened last folds (the person's
 * fold: unfolded by hand only), one that opened in this write kept while another can fold; one that does not fold (no
 * edge fold place), the next; never while one column alone takes its size. Why fold rather than squeeze: under its least a column cuts what it shows, and under
 * `MinMainSize` the content is no longer the centrepiece.
 */
export class CrowdedRule {
  /** The open side columns, the one opened last at the end. */
  readonly #opened: SideColumn[] = [];

  /**
   * The layout `next` (written over `prev`) with the crowded rule kept: the order of the side columns followed, a
   * column folded while the rest is crowded. `changed`: the open side columns differ from `prev`'s (their sizes are
   * then clamped again).
   */
  apply(
    prev: ShellLayout,
    next: ShellLayout,
    width: number,
    groupShows: (g: GroupNode) => boolean,
  ): { readonly layout: ShellLayout; readonly changed: boolean } {
    // a write that moves no column (a window's rectangle, a region pane's size) reads nothing
    const same = prev.root === next.root && prev.hidden === next.hidden && prev.rail === next.rail;
    if (prev !== next && same) return { layout: next, changed: false };
    const before = prev === next ? -1 : openColumns(prev, groupShows);
    const open = openColumns(next, groupShows);
    let fresh = 0;
    for (const side of Sides) {
      const at = this.#opened.indexOf(side);
      if (!(open & Bit[side])) {
        if (at >= 0) this.#opened.splice(at, 1);
      } else if (at < 0 || (before >= 0 && !(before & Bit[side]))) {
        if (at >= 0) this.#opened.splice(at, 1);
        this.#opened.push(side);
        if (before >= 0) fresh |= Bit[side];
      }
    }
    if (!(width > 0) || width - leastWidth(next, groupShows) >= MinMainSize) {
      return { layout: next, changed: before >= 0 && before !== open };
    }
    let l = next;
    let tried = 0;
    while (width - leastWidth(l, groupShows) < MinMainSize) {
      const side = this.#pick(l, fresh, tried, groupShows);
      if (!side) break;
      tried |= Bit[side];
      const folded = foldGroup(l, foldable(l, side)!);
      if (folded === l) continue;
      l = folded;
      this.#opened.splice(this.#opened.indexOf(side), 1);
    }
    return { layout: l, changed: l !== next || (before >= 0 && before !== open) };
  }

  /**
   * The side column to fold: the one opened last that did not open now, else the one opened now; one that folds. None
   * while one column alone takes its size (a shell narrower than one column and the main area is compact's, §3.7).
   */
  #pick(l: ShellLayout, fresh: number, tried: number, groupShows: (g: GroupNode) => boolean): SideColumn | undefined {
    let sized = 0;
    eachColumn(l, groupShows, (_, __, takes) => {
      if (takes === 'size') sized++;
    });
    if (sized < 2) return undefined;
    for (let pass = 0; pass < 2; pass++) {
      const now = pass === 1;
      for (let i = this.#opened.length - 1; i >= 0; i--) {
        const side = this.#opened[i];
        if (tried & Bit[side] || !!(fresh & Bit[side]) !== now) continue;
        if (foldable(l, side)) return side;
      }
    }
    return undefined;
  }

  /** A layout replaced (a restore, a reset): the order read again from it. */
  reset(): void {
    this.#opened.length = 0;
  }
}

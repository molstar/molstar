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
import { foldGroup, isFolded } from './folds.js';
import { anyShown, containerShows, EdgeWidth, type GroupShows, hasEdge } from './free-rect.js';
import type { Held, Holds } from './holds.js';
import {
  type LayoutNode,
  MinGroupSize,
  MinMainSize,
  RailWidth,
  type ShellLayout,
  setFold,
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
 * size, one folded whole its edge strip (`hasEdge`: the left, the right without a `rail`), a column of only hidden views nothing; any other column its size while a view
 * of it shows (as the free rectangle reads them, `free-rect.ts`).
 */
export function eachColumn(
  l: ShellLayout,
  groupShows: GroupShows,
  visit: (node: LayoutNode, side: SideColumn | undefined, takes: ColumnTakes) => void,
  rail = true,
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
        if (side ? containerShows(l, c, side, groupShows) : anyShown(c, groupShows, l)) visit(c, side, 'size');
        else visit(c, side, hasEdge(side, rail) && anyShown(c, groupShows, l) ? 'edge' : 'none');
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
export function leastWidth(l: ShellLayout, groupShows: GroupShows, rail = true): number {
  let w = rail && l.rail ? RailWidth : 0;
  eachColumn(
    l,
    groupShows,
    (c, _, takes) => {
      if (takes === 'size') w += leastOf(c);
      else if (takes === 'edge') w += EdgeWidth;
    },
    rail,
  );
  return w;
}

/** The side columns that draw at their size, as bits (left 1, right 2). */
export function openColumns(l: ShellLayout, groupShows: GroupShows): number {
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
 * sizes leave the main area under `MinMainSize` of the shell's `width`, the side column opened last folds, one that
 * opened in this write kept while another can fold; one that does not fold (no edge fold place), the next; never while
 * one column alone takes its size. Folded by the person's own act, it is the person's fold (one undo step with the act,
 * unfolded by hand only); folded by anything else (a narrower shell, the app's write), it is a hold's (shell §2, Holds),
 * the rule's own, which lets go once the width gives the column room. Why fold rather than squeeze: under its least a
 * column cuts what it shows, and under `MinMainSize` the content is no longer the centrepiece. Why a hold: a moment's
 * narrow width must not fold a panel for good.
 */
export class CrowdedRule {
  /** The open side columns, the one opened last at the end. */
  readonly #opened: SideColumn[] = [];
  readonly #holds: Holds;
  /** Whether the shell has the rail: without it the right column folds to an edge strip. */
  readonly #rail: boolean;
  /** The rule's hold of each side column it folded, by the column's head. */
  readonly #held: Readonly<Record<SideColumn, Held>>;

  constructor(holds: Holds, rail = true) {
    this.#holds = holds;
    this.#rail = rail;
    this.#held = { left: holds.begin('crowded'), right: holds.begin('crowded') };
  }

  /**
   * The layout `next` (written over `prev`) with the crowded rule kept: the order of the side columns followed, a
   * column the shell folded unfolded while there is room for it, a column folded while the rest is crowded (the
   * person's fold when `person`: the write is their act). `changed`: the open side columns differ from `prev`'s (their
   * sizes are then clamped again).
   */
  apply(
    prev: ShellLayout,
    next: ShellLayout,
    width: number,
    groupShows: GroupShows,
    person = false,
  ): { readonly layout: ShellLayout; readonly changed: boolean } {
    // a write that moves no column (a window's rectangle, a region pane's size) reads nothing
    const same = prev.root === next.root && prev.hidden === next.hidden && prev.rail === next.rail;
    if (prev !== next && same) return { layout: next, changed: false };
    const before = prev === next ? -1 : openColumns(prev, groupShows);
    const open = openColumns(next, groupShows);
    // opened in this write: open now and not in `prev`; the order seeded from the layout first (after a reset, the
    // columns open before), the ones opened now last
    let fresh = 0;
    for (const side of Sides) {
      const at = this.#opened.indexOf(side);
      if (!(open & Bit[side])) {
        if (at >= 0) this.#opened.splice(at, 1);
      } else if (before >= 0 && !(before & Bit[side])) {
        fresh |= Bit[side];
        if (at >= 0) this.#opened.splice(at, 1);
      } else if (at < 0) this.#opened.push(side);
    }
    for (const side of Sides) if (fresh & Bit[side]) this.#opened.push(side);
    let l = next;
    // let go where there is room again (a column someone unfolded or refolded is the rule's no more)
    for (const side of Sides) {
      const held = this.#held[side];
      if (!held.holds) continue;
      const head = edgeHead(l, side);
      // the column has another head now: what the rule folded is not it
      if (!head || !this.#holds.holdsFold(held, head.id)) {
        l = this.#holds.letGo(held, l);
        continue;
      }
      if (!(width > 0) || width - leastWidth(setFold(l, head.id, undefined), groupShows, this.#rail) < MinMainSize)
        continue;
      l = this.#holds.letGo(held, l);
      // another hold may keep it folded
      if (!isFolded(l, head.id)) this.#opened.push(side);
    }
    if (!(width > 0) || width - leastWidth(l, groupShows, this.#rail) >= MinMainSize) {
      return { layout: l, changed: l !== next || (before >= 0 && before !== open) };
    }
    let tried = 0;
    while (width - leastWidth(l, groupShows, this.#rail) < MinMainSize) {
      const side = this.#pick(l, fresh, tried, groupShows);
      if (!side) break;
      tried |= Bit[side];
      const head = foldable(l, side)!;
      const folded = person ? foldGroup(l, head) : this.#holds.hold(this.#held[side], l, (x) => foldGroup(x, head));
      if (folded === l) continue;
      if (person) this.#holds.takeFold(head);
      l = folded;
      this.#opened.splice(this.#opened.indexOf(side), 1);
    }
    return { layout: l, changed: l !== next || (before >= 0 && before !== open) };
  }

  /**
   * The side column to fold: the one opened last that did not open now, else the one opened now; one that folds. None
   * while one column alone takes its size (a shell narrower than one column and the main area is compact's, §3.7).
   */
  #pick(l: ShellLayout, fresh: number, tried: number, groupShows: GroupShows): SideColumn | undefined {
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

  /** A layout replaced (a restore, a reset): the order read again from it, the folds the rule held left with the old one. */
  reset(): void {
    this.#opened.length = 0;
    for (const side of Sides) this.#holds.drop(this.#held[side]);
  }
}

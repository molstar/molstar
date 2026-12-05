/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

import { MinGroupSize, type Rect } from '../../../../shell/layout.js';

// A mock (draft: docking L3): the zones a drag offers, from boxes read once at the drag's start. Pure and DOM-free, so
// the drag and the move mode share it. Crude on purpose; the built `dock-targets.ts` replaces it.

export type Side = 'left' | 'right' | 'top' | 'bottom';

/** Where a drop goes (the draft's `DockTarget`, the mock's spelling). */
export type MockTarget =
  | { readonly kind: 'tab'; readonly group: string; readonly index: number }
  | { readonly kind: 'split'; readonly group: string; readonly side: Side }
  | { readonly kind: 'edge'; readonly home: 'left' | 'right' | 'bottom' }
  | { readonly kind: 'region'; readonly side: Side }
  /** `rect` in client px (the drop converts it to the main area's). */
  | { readonly kind: 'float'; readonly rect: Rect };

export interface Zone {
  readonly target: MockTarget;
  /** Where the pointer hits it (client px). */
  readonly hit: Rect;
  /** What the overlay draws for it: the half, the group, the caret, the column. */
  readonly preview: Rect;
  /** Read out in the move mode ("Beside Notes, on its right"). */
  readonly label: string;
  /** The hit order (draft L3): a band before a strip, a strip before a group's edge, an edge before its centre. */
  readonly rank: number;
  /** The group whose cross the overlay draws while this zone is hit (`#content`: the content's). */
  readonly group?: string;
  /** A window at the pointer (the content's centre): the drag puts its rect where the pointer is, each frame. */
  readonly atPointer?: boolean;
}

/** A tab strip: the rail's buttons (a column) or a group's tabs (a row), one rect and one ref a tab. */
export interface StripBox {
  readonly dir: 'row' | 'column';
  readonly box: Rect;
  readonly tabs: readonly Rect[];
  readonly refs: readonly string[];
  /** Each tab's title, for the labels. */
  readonly titles: readonly string[];
}

export interface GroupBox {
  readonly id: string;
  readonly box: Rect;
  /** Its open view's title: how the labels name it. */
  readonly title: string;
  /** Its shown views, in order. */
  readonly views: readonly string[];
  readonly strip?: StripBox;
  /** A window holds one group: no split of it (the layout cannot express one). */
  readonly window?: boolean;
  /** Over the main area: a window's z, so the top one wins. */
  readonly z?: number;
}

export interface ZoneInput {
  readonly dragged: { readonly kind: 'view'; readonly ref: string } | { readonly kind: 'group'; readonly id: string };
  /** The group the dragged view is in (a view drag), and its index there. */
  readonly from?: { readonly group: string; readonly index: number; readonly count: number };
  readonly groups: readonly GroupBox[];
  readonly shell: Rect;
  /** The app's content in the main area. */
  readonly content?: Rect;
  /** Whether the dragged view (every view of a dragged group) may enter the main area's region. */
  readonly mayRegion: boolean;
  /** What the shell's edge bands preview: the column or the group a drop there makes. */
  readonly edges: { readonly left: Rect; readonly right: Rect; readonly bottom: Rect };
}

/** The shell's edge bands (draft L3: 32 px along each edge). */
export const EdgeBandPx = 32;

/**
 * The hit order (draft L3): an edge band, then a tab strip, then the innermost group's edge, then its centre (the
 * content's below every group's: it is under them). Within its band, a band wins over the group under it (the bottom
 * band was missed under a group's edge when played). A window is over the docked groups: its strip and centre over
 * theirs, under the bands; a higher window over a lower one (`z`).
 */
export const Rank = {
  contentCentre: 10,
  contentEdge: 15,
  centre: 20,
  edge: 30,
  strip: 60,
  windowCentre: 64,
  windowStrip: 66,
  band: 70,
};

/** A window's rank over another's: its stacking order, a fraction (never past the next kind). */
const windowZ = (g: GroupBox) => Math.min(g.z ?? 0, 999) / 1000;

const rect = (x: number, y: number, width: number, height: number): Rect => ({ x, y, width, height });

/** An edge zone's depth: a quarter of the size, at least 24 px, at most 80 (draft L3). */
export function edgeDepth(size: number): number {
  return Math.max(24, Math.min(80, size / 4));
}

function sideHit(b: Rect, side: Side, d: number): Rect {
  switch (side) {
    case 'left':
      return rect(b.x, b.y, d, b.height);
    case 'right':
      return rect(b.x + b.width - d, b.y, d, b.height);
    case 'top':
      return rect(b.x, b.y, b.width, d);
    case 'bottom':
      return rect(b.x, b.y + b.height - d, b.width, d);
  }
}

function half(b: Rect, side: Side): Rect {
  switch (side) {
    case 'left':
      return rect(b.x, b.y, b.width / 2, b.height);
    case 'right':
      return rect(b.x + b.width / 2, b.y, b.width / 2, b.height);
    case 'top':
      return rect(b.x, b.y, b.width, b.height / 2);
    case 'bottom':
      return rect(b.x, b.y + b.height / 2, b.width, b.height / 2);
  }
}

const sides: readonly Side[] = ['left', 'right', 'top', 'bottom'];

function besideLabel(name: string, side: Side): string {
  if (side === 'top') return `Above ${name}`;
  if (side === 'bottom') return `Below ${name}`;
  return `Beside ${name}, on its ${side}`;
}

/** Every zone the dragged view (or group) may drop on: never one a lock forbids, never one that changes nothing. */
export function dockZones(input: ZoneInput): Zone[] {
  const zones: Zone[] = [];
  const draggedGroup = input.dragged.kind === 'group' ? input.dragged.id : undefined;
  for (const g of input.groups) {
    if (g.id === draggedGroup) continue;
    const own = input.from?.group === g.id;
    const alone = own && input.from!.count === 1;
    const b = g.box;
    if (b.width <= 0 || b.height <= 0) continue;
    // The strip: an insertion point between tabs (before its group).
    if (g.strip && !alone) zones.push(...stripZones(g, own ? input.from!.index : -1));
    // Crowded: under 48 px wide, the centre only; a group under the least size offers no split that way.
    const splits = !g.window && !alone && b.width >= 48;
    if (splits) {
      for (const side of sides) {
        const along = side === 'left' || side === 'right' ? b.width : b.height;
        if (along < MinGroupSize) continue;
        zones.push({
          target: { kind: 'split', group: g.id, side },
          hit: sideHit(b, side, edgeDepth(along)),
          preview: half(b, side),
          label: besideLabel(g.title, side),
          rank: Rank.edge,
          group: g.id,
        });
      }
    }
    if (!own) {
      zones.push({
        target: { kind: 'tab', group: g.id, index: g.views.length },
        hit: b,
        preview: b,
        label: `With ${g.title}, as a tab`,
        rank: g.window ? Rank.windowCentre + windowZ(g) : Rank.centre,
        group: g.id,
      });
    }
  }
  // The shell's edges: a band at the left, the right and the bottom.
  const s = input.shell;
  const band = (home: 'left' | 'right' | 'bottom', hit: Rect) =>
    zones.push({
      target: { kind: 'edge', home },
      hit,
      preview: input.edges[home],
      label: `At the shell's ${home} edge`,
      rank: Rank.band,
    });
  band('left', rect(s.x, s.y, EdgeBandPx, s.height));
  // The right band sits under the rail's buttons (the rail is on that edge: its strip takes the drops between them).
  const railEnd = railStripEnd(input.groups);
  const rightTop = railEnd === undefined ? s.y : Math.min(s.y + s.height, railEnd);
  band('right', rect(s.x + s.width - EdgeBandPx, rightTop, EdgeBandPx, s.y + s.height - rightTop));
  band('bottom', rect(s.x, s.y + s.height - EdgeBandPx, s.width, EdgeBandPx));
  // The main area: its content's four edges (the region); none for a view kept out of it.
  const c = input.content;
  if (c && input.mayRegion && c.width > 0 && c.height > 0) {
    for (const side of sides) {
      const along = side === 'left' || side === 'right' ? c.width : c.height;
      zones.push({
        target: { kind: 'region', side },
        hit: sideHit(c, side, edgeDepth(along)),
        preview: half(c, side),
        label:
          side === 'top'
            ? 'Above the content'
            : side === 'bottom'
              ? 'Below the content'
              : besideLabel('the content', side),
        rank: Rank.contentEdge,
        group: '#content',
      });
    }
  }
  // The content's centre: a window at the pointer (draft L2: over the content is not a drag target), for every drag,
  // a view kept out of the region too.
  if (c && c.width > 0 && c.height > 0) {
    const w = Math.min(c.width / 2, 360);
    const h = Math.min(c.height / 2, 320);
    zones.push({
      target: { kind: 'float', rect: rect(c.x + (c.width - w) / 2, c.y + (c.height - h) / 2, w, h) },
      hit: c,
      preview: rect(c.x + (c.width - w) / 2, c.y + (c.height - h) / 2, w, h),
      label: 'Window',
      rank: Rank.contentCentre,
      group: '#content',
      atPointer: true,
    });
  }
  // Windows' zones (higher ranks) placed after, so ties keep the stacking order.
  return zones;
}

/** Where the rail's strip's drops end (a tab's length past its last button, in its box), or none without a rail. */
function railStripEnd(groups: readonly GroupBox[]): number | undefined {
  for (const g of groups) {
    const st = g.strip;
    if (!st || st.dir !== 'column') continue;
    const last = st.tabs[st.tabs.length - 1];
    if (!last) return st.box.y;
    return Math.min(st.box.y + st.box.height, last.y + 2 * last.height);
  }
  return undefined;
}

function stripZones(g: GroupBox, ownIndex: number): Zone[] {
  const st = g.strip!;
  const n = st.tabs.length;
  const out: Zone[] = [];
  const row = st.dir === 'row';
  const lo = (r: Rect) => (row ? r.x : r.y);
  const hi = (r: Rect) => (row ? r.x + r.width : r.y + r.height);
  const mid = (r: Rect) => (lo(r) + hi(r)) / 2;
  for (let i = 0; i <= n; i++) {
    // Next to itself: no change.
    if (ownIndex >= 0 && (i === ownIndex || i === ownIndex + 1)) continue;
    const from = i === 0 ? lo(st.box) : mid(st.tabs[i - 1]);
    // After the last tab: up to a tab's length past it (a rail's empty part below is the shell's edge band).
    const last = st.tabs[n - 1];
    const to = i === n ? (last ? Math.min(hi(st.box), hi(last) + (hi(last) - lo(last))) : hi(st.box)) : mid(st.tabs[i]);
    const at =
      i === 0
        ? st.tabs[0]
          ? lo(st.tabs[0])
          : lo(st.box)
        : i === n
          ? hi(last)
          : (hi(st.tabs[i - 1]) + lo(st.tabs[i])) / 2;
    const cross = row ? st.box.y : st.box.x;
    const depth = row ? st.box.height : st.box.width;
    out.push({
      target: { kind: 'tab', group: g.id, index: i === n ? g.views.length : g.views.indexOf(st.refs[i]) },
      hit: row ? rect(from, cross, to - from, depth) : rect(cross, from, depth, to - from),
      preview: row ? rect(at - 1, cross + 4, 2, depth - 8) : rect(cross + 4, at - 1, depth - 8, 2),
      label: i === n ? `In ${g.title}'s tabs, at the end` : `In ${g.title}'s tabs, before ${st.titles[i]}`,
      rank: g.window ? Rank.windowStrip + windowZ(g) : Rank.strip,
      group: g.id,
    });
  }
  return out;
}

const inside = (r: Rect, x: number, y: number) => x >= r.x && x < r.x + r.width && y >= r.y && y < r.y + r.height;

/** The innermost zone under the point (the highest rank; a tie, the later one), or -1. No allocation. */
export function hitZone(zones: readonly Zone[], x: number, y: number): number {
  let best = -1;
  for (let i = 0; i < zones.length; i++) {
    if (!inside(zones[i].hit, x, y)) continue;
    if (best < 0 || zones[i].rank >= zones[best].rank) best = i;
  }
  return best;
}

/** The zones in reading order (by their preview's centre: rows of 16 px, then left to right): the move mode's Tab. */
export function readingOrder(zones: readonly Zone[]): Zone[] {
  const key = (z: Zone) => [Math.round((z.preview.y + z.preview.height / 2) / 16), z.preview.x + z.preview.width / 2];
  return [...zones].sort((a, b) => {
    const [ay, ax] = key(a);
    const [by, bx] = key(b);
    return ay - by || ax - bx;
  });
}

export type Direction = 'left' | 'right' | 'up' | 'down';

/** The nearest zone from `current` in a direction (by preview centres; across the axis weighs double), or `current`. */
export function nearestZone(zones: readonly Zone[], current: number, dir: Direction): number {
  const c = zones[current];
  if (!c) return current;
  const cx = c.preview.x + c.preview.width / 2;
  const cy = c.preview.y + c.preview.height / 2;
  let best = current;
  let bestScore = Infinity;
  for (let i = 0; i < zones.length; i++) {
    if (i === current) continue;
    const p = zones[i].preview;
    const dx = p.x + p.width / 2 - cx;
    const dy = p.y + p.height / 2 - cy;
    const along = dir === 'left' ? -dx : dir === 'right' ? dx : dir === 'up' ? -dy : dy;
    const across = dir === 'left' || dir === 'right' ? Math.abs(dy) : Math.abs(dx);
    if (along <= 0) continue;
    const score = along + 2 * across;
    if (score < bestScore) {
      bestScore = score;
      best = i;
    }
  }
  return best;
}

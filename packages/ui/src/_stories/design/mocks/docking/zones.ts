/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

import { MinGroupSize, type Rect } from '../../../../shell/layout.js';

// A mock (draft: docking L3): the zones a drag offers, from boxes read once at the drag's start. Pure and DOM-free, so
// the drag and Move to share it. Crude on purpose; the built `dock-targets.ts` replaces it.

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
  /** What the result is (draft L3: "Split right of Notes", "Join Outline", "Window"): the preview's pill, read out. */
  readonly label: string;
  /** The hit order (draft L3): a band before a strip, a strip before a group's edge, an edge before its centre. */
  readonly rank: number;
  /** The group whose compass the overlay draws while this zone is hit (`#content`: the content's). */
  readonly group?: string;
  /** A window at the pointer (the content's centre): the drag puts its rect where the pointer is, each frame. */
  readonly atPointer?: boolean;
  /** Its guide (draft L3): a 32 px button the pointer aims at, hit before any area (a compass's only while it shows). */
  readonly guide?: Rect;
  /** What its guide draws: the result, a frame with the landing part filled. */
  readonly pictogram?: Pictogram;
  /** Offered but not allowed (a lock, the view's `moves`, a move that changes nothing): greyed, never a preview. */
  readonly refused?: boolean;
  /** Why it is refused, when a lock says (the draft's `moves.join: false`: "Plot stands alone"): read with its label. */
  readonly reason?: string;
}

/** A guide's pictogram: a split's half, a join, a window, an edge's new column or bottom group, the rail's slot. */
export type Pictogram = Side | 'join' | 'window' | 'edge-left' | 'edge-right' | 'edge-bottom' | 'rail';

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
  /** The title of a view of it that stands alone (the draft's `moves.join: false`): no view joins this group. */
  readonly alone?: string;
  /**
   * An edge container itself (shell §2): the line it lies in (`row`: a side column, `column`: the bottom group). A split
   * along it would put a group outside the edge containers: refused.
   */
  readonly edge?: 'row' | 'column';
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
  /** The title of the dragged view (or a view of the dragged group) that stands alone: it joins no group. */
  readonly standsAlone?: string;
  /** Whether a drop on the bottom edge joins a bottom group already there (not a new group). */
  readonly bottomJoins?: boolean;
  /** The title of a view that stands alone in that bottom group. */
  readonly bottomAlone?: string;
  /** What the shell's edge bands preview: the column or the group a drop there makes. */
  readonly edges: { readonly left: Rect; readonly right: Rect; readonly bottom: Rect };
  /** What a drop on each edge makes, in words ("New column at the left"). */
  readonly edgeLabels?: { readonly left: string; readonly right: string; readonly bottom: string };
}

/** A guide's size, the gap between a compass's guides, an edge guide's inset (draft Defaults). */
export const GuidePx = 32;
export const GuideGapPx = 8;
export const EdgeGuideInsetPx = 8;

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

/** The draft's words for a split: "Split right of Notes", "Split above Notes". */
function splitLabel(name: string, side: Side): string {
  if (side === 'top') return `Split above ${name}`;
  if (side === 'bottom') return `Split below ${name}`;
  return `Split ${side} of ${name}`;
}

const none = rect(0, 0, 0, 0);

/** A compass's guide on a side of its centre (or the centre itself): 32 px, 8 apart (draft L3). */
function compassGuide(b: Rect, at: Side | 'centre'): Rect {
  const cx = b.x + b.width / 2 - GuidePx / 2;
  const cy = b.y + b.height / 2 - GuidePx / 2;
  const step = GuidePx + GuideGapPx;
  switch (at) {
    case 'centre':
      return rect(cx, cy, GuidePx, GuidePx);
    case 'left':
      return rect(cx - step, cy, GuidePx, GuidePx);
    case 'right':
      return rect(cx + step, cy, GuidePx, GuidePx);
    case 'top':
      return rect(cx, cy - step, GuidePx, GuidePx);
    case 'bottom':
      return rect(cx, cy + step, GuidePx, GuidePx);
  }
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
    // A view that stands alone (draft L1 `moves.join: false`): the dragged one, or one this group holds. No join.
    const lone = own ? undefined : (input.standsAlone ?? g.alone);
    const joinReason = lone ? `${lone} stands alone` : undefined;
    // The strip: an insertion point between tabs (before its group; the rail's while its group is folded too).
    // Refused while a view stands alone: still hit (no-drop, the reason shown), so a drop there is not a window.
    if (g.strip && !alone)
      zones.push(
        ...stripZones(g, own ? input.from!.index : -1).map((z) =>
          joinReason ? { ...z, refused: true, reason: joinReason } : z,
        ),
      );
    // The rail's slot (draft L3): a guide under its last button for the whole drag, so the rail reads as a target
    // whether its column is open or folded (its buttons alone were not seen as one, gate 0b).
    const slot = g.strip?.dir === 'column' && !alone ? railSlot(g, own ? input.from!.index : -1) : undefined;
    if (slot) zones.push(joinReason ? { ...slot, refused: true, reason: joinReason } : slot);
    if (b.width <= 0 || b.height <= 0) continue;
    // The compass: four splits and the join. A split the layout cannot hold (a window, the view alone in its group, along an edge container,
    // crowded: under 48 px wide, under the least size that way) is a refused guide: greyed, no area, no preview.
    for (const side of sides) {
      const along = side === 'left' || side === 'right' ? b.width : b.height;
      const outside = g.edge === (side === 'left' || side === 'right' ? 'row' : 'column');
      const ok = !g.window && !alone && !outside && b.width >= 48 && along >= MinGroupSize;
      zones.push({
        target: { kind: 'split', group: g.id, side },
        hit: ok ? sideHit(b, side, edgeDepth(along)) : none,
        preview: half(b, side),
        label: splitLabel(g.title, side),
        rank: Rank.edge,
        group: g.id,
        guide: compassGuide(b, side),
        pictogram: side,
        refused: !ok || undefined,
      });
    }
    // The join: its centre (a refused one on its own group: no change).
    zones.push({
      target: { kind: 'tab', group: g.id, index: g.views.length },
      hit: b,
      preview: b,
      label: `Join ${g.title}`,
      rank: g.window ? Rank.windowCentre + windowZ(g) : Rank.centre,
      group: g.id,
      guide: compassGuide(b, 'centre'),
      pictogram: 'join',
      refused: own || !!joinReason || undefined,
      reason: joinReason,
    });
  }
  // The shell's edges: a band at the left, the right and the bottom, each with its guide (shown for the whole drag).
  const s = input.shell;
  const labels = input.edgeLabels ?? {
    left: 'New column at the left',
    right: 'New column at the right',
    bottom: 'New group at the bottom',
  };
  const midY = s.y + s.height / 2 - GuidePx / 2;
  // A drop on the bottom edge joins the bottom group when there is one: refused when either side stands alone.
  const bottomLone = input.bottomAlone;
  const edgeReason = (home: 'left' | 'right' | 'bottom') => {
    if (home !== 'bottom' || input.bottomJoins !== true) return undefined;
    const lone = input.standsAlone ?? bottomLone;
    return lone ? `${lone} stands alone` : undefined;
  };
  const band = (home: 'left' | 'right' | 'bottom', hit: Rect, guide: Rect) => {
    const reason = edgeReason(home);
    zones.push({
      target: { kind: 'edge', home },
      hit,
      preview: input.edges[home],
      label: labels[home],
      rank: Rank.band,
      guide,
      pictogram: `edge-${home}`,
      refused: !!reason || undefined,
      reason,
    });
  };
  band('left', rect(s.x, s.y, EdgeBandPx, s.height), rect(s.x + EdgeGuideInsetPx, midY, GuidePx, GuidePx));
  // The right band sits under the rail's buttons (the rail is on that edge: its strip takes the drops between them).
  const railEnd = railStripEnd(input.groups);
  const rightTop = railEnd === undefined ? s.y : Math.min(s.y + s.height, railEnd);
  // Its guide inside the rail, never over it: the rail's own guide is its slot (two guides on one strip read as one).
  const railX = railBox(input.groups)?.x ?? s.x + s.width;
  band(
    'right',
    rect(s.x + s.width - EdgeBandPx, rightTop, EdgeBandPx, s.y + s.height - rightTop),
    rect(railX - EdgeGuideInsetPx - GuidePx, midY, GuidePx, GuidePx),
  );
  band(
    'bottom',
    rect(s.x, s.y + s.height - EdgeBandPx, s.width, EdgeBandPx),
    rect(s.x + s.width / 2 - GuidePx / 2, s.y + s.height - EdgeGuideInsetPx - GuidePx, GuidePx, GuidePx),
  );
  // The content's compass: its four edges (the region; refused guides for a view kept out of it) and its centre, a
  // window at the pointer (draft L2: over the content is not a drag target).
  const c = input.content;
  if (c && c.width > 0 && c.height > 0) {
    for (const side of sides) {
      const along = side === 'left' || side === 'right' ? c.width : c.height;
      zones.push({
        target: { kind: 'region', side },
        hit: input.mayRegion ? sideHit(c, side, edgeDepth(along)) : none,
        preview: half(c, side),
        label: splitLabel('the content', side),
        rank: Rank.contentEdge,
        group: '#content',
        guide: compassGuide(c, side),
        pictogram: side,
        refused: !input.mayRegion || undefined,
      });
    }
    const w = Math.min(c.width / 2, 360);
    const h = Math.min(c.height / 2, 320);
    const mid = rect(c.x + (c.width - w) / 2, c.y + (c.height - h) / 2, w, h);
    zones.push({
      target: { kind: 'float', rect: mid },
      hit: c,
      preview: mid,
      label: 'Window',
      rank: Rank.contentCentre,
      group: '#content',
      atPointer: true,
      guide: compassGuide(c, 'centre'),
      pictogram: 'window',
    });
  }
  return zones;
}

/** The rail's box (its strip, a column), or none without a rail. */
function railBox(groups: readonly GroupBox[]): Rect | undefined {
  return groups.find((g) => g.strip?.dir === 'column')?.strip!.box;
}

/** The rail's slot: a 32 px guide under its last button, the view at the rail's end (none when that is no change). */
function railSlot(g: GroupBox, ownIndex: number): Zone | undefined {
  const st = g.strip!;
  const n = st.tabs.length;
  if (ownIndex >= 0 && ownIndex === n - 1) return undefined;
  const last = st.tabs[n - 1];
  const top = last ? last.y + last.height + GuideGapPx : st.box.y + GuideGapPx;
  const guide = rect(st.box.x + (st.box.width - GuidePx) / 2, top, GuidePx, GuidePx);
  return {
    target: { kind: 'tab', group: g.id, index: g.views.length },
    hit: none,
    preview: rect(st.box.x + 4, top - GuideGapPx / 2, st.box.width - 8, last ? last.height : GuidePx),
    label: 'Into the rail, at the end',
    rank: Rank.strip,
    guide,
    pictogram: 'rail',
  };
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
      // The rail's strip names the rail (its column may be folded: its open view's title is not what is seen).
      label: row
        ? i === n
          ? `Join ${g.title}, at the end`
          : `Join ${g.title}, before ${st.titles[i]}`
        : i === n
          ? 'Into the rail, at the end'
          : `Into the rail, before ${st.titles[i]}`,
      rank: g.window ? Rank.windowStrip + windowZ(g) : Rank.strip,
      group: g.id,
    });
  }
  return out;
}

const inside = (r: Rect, x: number, y: number) => x >= r.x && x < r.x + r.width && y >= r.y && y < r.y + r.height;

/**
 * The zone under the point (draft L3's hit order), or -1: a guide first (an edge guide always; a compass's only while it
 * shows, over the group whose area is hit), then the highest-ranked area (a tie, the later one); `guidesOnly`, a guide
 * or nothing. No allocation.
 */
export function hitZone(zones: readonly Zone[], x: number, y: number, guidesOnly = false): number {
  let best = -1;
  for (let i = 0; i < zones.length; i++) {
    if (!inside(zones[i].hit, x, y)) continue;
    if (best < 0 || zones[i].rank >= zones[best].rank) best = i;
  }
  const owner = best < 0 ? undefined : zones[best].group;
  let guide = -1;
  for (let i = 0; i < zones.length; i++) {
    const z = zones[i];
    if (!z.guide || !inside(z.guide, x, y)) continue;
    if (z.group !== undefined && z.group !== owner) continue;
    if (guide < 0 || z.rank >= zones[guide].rank) guide = i;
  }
  // A window's drag takes guides only (draft L4): its areas would dock it on its way.
  return guide >= 0 || guidesOnly ? guide : best;
}

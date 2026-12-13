/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

// The targets a drag offers (shell §3.10, docking L3): pure and DOM-free, from the layout and one box per group, pane,
// tab strip, the rail and the shell, read once when a drag starts. Each zone is a target with its guide (a button the
// pointer aims at), its hit area, its preview and its words; a target the rules refuse is a zone too, greyed with its
// reason. `hitZone` finds the zone under a point, allocation-free (once a frame). Move to (docking L5) reads the same.

import {
  BandMaxShare,
  DefaultBandSize,
  DefaultBottomSize,
  DefaultColumnSize,
  DefaultWindowSize,
  type DockTarget,
  edgeNodes,
  findGroup,
  findView,
  type Home,
  isRefusal,
  MinGroupSize,
  type MoveRules,
  moveGroup,
  moveTarget,
  NoRules,
  type Rect,
  railGroup,
  type ShellLayout,
  type Side,
  type ViewRef,
} from './layout.js';
import { clearGuides } from './dock-clear.js';
import { DefaultShellLabels, type ShellLabels } from './shell-labels.js';

/** A drop onto the content's compass that places the view (shell §3.10): over the content, or in its place. */
export interface StageDrop {
  readonly kind: 'place';
  /** `home`: a view the placements hold dropped on the group its tab is in, back there (shell §2.1, A docked home). */
  readonly placement: 'over' | 'replace' | 'home';
}

/** Where a zone's drop goes: a move (`DockTarget`), or a placement on the stage (one `place` call). */
export type DockZoneTarget = DockTarget | StageDrop;

/** What a drag moves: a view (a tab, a header, a rail button) or a group (its header's empty part, a window's). */
export type DockDragged =
  | { readonly kind: 'view'; readonly ref: ViewRef }
  | { readonly kind: 'group'; readonly id: string };

/** A tab strip: its box and one box a tab, in order, each a view's (the views that show). */
export interface DockStrip {
  readonly box: Rect;
  readonly tabs: readonly Rect[];
  readonly refs: readonly ViewRef[];
}

/** A group on screen (docked, a pane of the region, a window): its box, its tabs when it shows them. */
export interface DockGroupBox {
  readonly id: string;
  readonly box: Rect;
  readonly strip?: DockStrip;
  /** No box (a folded group draws nothing): Move to lists its places, without guides, areas or previews (docking L5). */
  readonly unboxed?: boolean;
}

/** The boxes a drag reads once at its start (client px). */
export interface DockBoxes {
  readonly shell: Rect;
  /** The main area: a window's rectangle is relative to it. */
  readonly main: Rect;
  /** The app's content in the main area (in `over`, its part in the free rectangle: shell §2.1). */
  readonly content?: Rect;
  /** The part of the main area no docked part covers (`over`, shell §2.1); unset: the whole main area. */
  readonly free?: Rect;
  readonly groups: readonly DockGroupBox[];
  /** The rail: its box, and its view buttons (its head's and its strip's: not the tools', not the foot's). */
  readonly rail?: DockStrip;
  /** The edge containers' boxes, where they are (what a new group in them previews). */
  readonly edges?: { readonly left?: Rect; readonly right?: Rect; readonly bottom?: Rect };
  /** The folded parts' own marks a drag unfolds by resting on (the left edge strip's groups, the bottom's button). */
  readonly folds?: readonly { readonly id: string; readonly box: Rect }[];
  /** The stage's chrome over the content (a tool's chip, a toolbar's buttons): the guides keep clear of it (L3). */
  readonly avoid?: readonly Rect[];
}

/**
 * Why a zone is refused: a `Refusal`'s key, or `tooSmall` (a group under `MinGroupSize`, or under 48 px wide: no
 * split), or `notAtEdge` (a band at an edge the view may not lie at), or `notPlaced` (over the content or in its place,
 * refused: `placements.refusal`'s words). Each comes with its `reason`, in the shell's words (the view's own, for these).
 */
export type DockRefusal =
  | 'layoutLocked'
  | 'cannotMove'
  | 'standsAlone'
  | 'cannotRemove'
  | 'unchanged'
  | 'nowhere'
  | 'tooSmall'
  | 'notAtEdge'
  | 'notPlaced';

/** A guide's pictogram: a split's half, a join, a window, an edge's new column or bottom group, the rail's slot, a band. */
export type DockPictogram =
  | Side
  | 'join'
  | 'window'
  | 'edge-left'
  | 'edge-right'
  | 'edge-bottom'
  | 'rail'
  | 'band-left'
  | 'band-right'
  | 'band-top'
  | 'band-bottom'
  | 'over'
  | 'replace';

export interface DockZone {
  readonly target: DockZoneTarget;
  /** Its guide: a 32 px button the pointer aims at, hit before any area. */
  readonly guide?: Rect;
  readonly pictogram?: DockPictogram;
  /** Where a drop lands without aiming at the guide (empty: the guide only). */
  readonly hit: Rect;
  /** What the result takes (a caret for a tab strip's place). */
  readonly preview: Rect;
  /** What the result is, in `ShellLabels`' words. */
  readonly label: string;
  /** Offered but refused: greyed, `no-drop`, no preview. */
  readonly refused?: DockRefusal;
  /** The refusal's words, always with a refusal ("Plot keeps a group of its own"). */
  readonly reason?: string;
  /** The hit order (`DockRank`). */
  readonly rank: number;
  /** The group whose compass it is (`content`: the content's): its guide shows while that group's area is hit. */
  readonly owner?: string;
  /** A window at the pointer (the content's centre): its rectangle follows the pointer. */
  readonly atPointer?: boolean;
  /** A place of a group with no box (folded): no guide, no area, no preview; only Move to offers it. */
  readonly unboxed?: boolean;
  /** A place with no guide nor area that Move to still offers, with its preview (the content's Window beside Over). */
  readonly listed?: boolean;
}

/** What words and rules the zones are made with. */
export interface DockContext {
  readonly rules?: MoveRules;
  readonly labels?: ShellLabels;
  /** A view's title (its pane's own when set). */
  readonly title?: (ref: ViewRef) => string;
  /** A view's window size (`ShellViewDef.size`). */
  readonly windowSize?: (ref: ViewRef) => { readonly width: number; readonly height: number } | undefined;
  /** Why a view may not lie as a band at an edge (`placements.refusal`, shell §2.1, Bands); unset: it may. */
  readonly bandRefusal?: (ref: ViewRef, edge: Side) => string | undefined;
  /**
   * Why a view may not be put over the content or in its place (`placements.refusal`, shell §2.1), or undefined; unset:
   * neither is a target (the content's centre is Window).
   */
  readonly stageRefusal?: (ref: ViewRef, placement: 'over' | 'replace' | 'home') => string | undefined;
  /**
   * Whether the placements hold a view (over the content, in its place): its tab in its group is no place it is at, so
   * a drop on that group's centre takes it back there (`home`), never "already there".
   */
  readonly held?: (ref: ViewRef) => boolean;
  /** Whether a view's drop on the content's centre is the stage's (`placements.drop: 'stage'`); unset: none is. */
  readonly stageDrop?: (ref: ViewRef) => boolean;
  /** Where a view is on the stage now (`placements.placementOf`): a drop onto its own placement changes nothing. */
  readonly placementOf?: (ref: ViewRef) => string;
}

/** A guide's size, the gap between a compass's guides, an edge guide's inset (docking Defaults). */
export const GuidePx = 32;
export const GuideGapPx = 8;
export const EdgeGuideInsetPx = 8;
/** The shell's edge bands (docking L3: 32 px along each edge). */
export const EdgeBandPx = 32;
/** Narrower than this, a group offers its centre only (docking Defaults, crowded). */
export const CrowdedPx = 48;

/**
 * The hit order (docking L3): an edge band, then a tab strip, then the innermost group's edge, then its centre (the
 * content's under every group's). A window is over the docked groups, under the bands; a higher window over a lower:
 * its zones rank `window` plus its stacking (`WindowZStep` a level), its strip a hair over its centre, never over a
 * higher window (the point is the topmost window's).
 */
export const DockRank = {
  contentCentre: 10,
  contentEdge: 15,
  centre: 20,
  edge: 30,
  strip: 60,
  window: 61,
  band: 70,
} as const;

/** A window's stacking level in its zones' rank (z capped at 999: 999 levels in 8, under the bands). */
const WindowZStep = 0.008;
/** A window's strip over its own centre: less than one stacking level. */
const WindowStripRank = 0.001;

const Sides: readonly Side[] = ['left', 'right', 'top', 'bottom'];
const None: Rect = { x: 0, y: 0, width: 0, height: 0 };
const rect = (x: number, y: number, width: number, height: number): Rect => ({ x, y, width, height });

/** An edge zone's depth: a quarter of the size, 24 to 80 px (docking L3). */
export function edgeDepth(size: number): number {
  return Math.max(24, Math.min(80, size / 4));
}

function sideHit(b: Rect, side: Side, d: number): Rect {
  if (side === 'left') return rect(b.x, b.y, d, b.height);
  if (side === 'right') return rect(b.x + b.width - d, b.y, d, b.height);
  if (side === 'top') return rect(b.x, b.y, b.width, d);
  return rect(b.x, b.y + b.height - d, b.width, d);
}

function half(b: Rect, side: Side): Rect {
  if (side === 'left') return rect(b.x, b.y, b.width / 2, b.height);
  if (side === 'right') return rect(b.x + b.width / 2, b.y, b.width / 2, b.height);
  if (side === 'top') return rect(b.x, b.y, b.width, b.height / 2);
  return rect(b.x, b.y + b.height / 2, b.width, b.height / 2);
}

/** A compass's guide on a side of its centre (or the centre): 32 px, 8 apart (docking L3). */
function compassGuide(b: Rect, at: Side | 'centre'): Rect {
  const cx = b.x + b.width / 2 - GuidePx / 2;
  const cy = b.y + b.height / 2 - GuidePx / 2;
  const step = GuidePx + GuideGapPx;
  const dx = at === 'left' ? -step : at === 'right' ? step : 0;
  const dy = at === 'top' ? -step : at === 'bottom' ? step : 0;
  return rect(cx + dx, cy + dy, GuidePx, GuidePx);
}

/**
 * Every zone the dragged view or group may be dropped on (docking L3): each group's compass (four splits and the join),
 * the content's compass (four sides of the region, its bands, and In place and Over for a view that allows them, else
 * Window), the shell's three edges, the tab strips' carets, the
 * rail's carets and its slot. A target the rules refuse is a zone with its reason (`moveTarget` asked once a zone, here
 * at the drag's start); a caret that changes nothing is left out.
 */
export function dockTargets(
  layout: ShellLayout,
  dragged: DockDragged,
  boxes: DockBoxes,
  context: DockContext = {},
): DockZone[] {
  const rules = context.rules ?? NoRules;
  const t = context.labels ?? DefaultShellLabels;
  const title = context.title ?? ((r: ViewRef) => r);
  const zones: DockZone[] = [];
  const draggedGroup = dragged.kind === 'group' ? dragged.id : undefined;
  const from = dragged.kind === 'view' ? findView(layout, dragged.ref) : findGroup(layout, dragged.id);
  const fromId = from?.group.id;
  /** Why a target is refused, with its words; undefined when it moves. */
  const refusal = (target: DockTarget): { refused: DockRefusal; reason?: string } | undefined => {
    const r =
      dragged.kind === 'view'
        ? moveTarget(layout, dragged.ref, target, rules)
        : moveGroup(layout, dragged.id, target, rules);
    if (!isRefusal(r)) return undefined;
    const who = r.ref ? title(r.ref) : dragged.kind === 'view' ? title(dragged.ref) : name(dragged.id);
    // every refusal has words (a drag's pill, Move to's greyed row): a place with no rule behind it says why too
    const reason =
      r.refused === 'layoutLocked'
        ? t.layoutLocked
        : r.refused === 'cannotMove'
          ? t.cannotMove(who)
          : r.refused === 'standsAlone'
            ? t.standsAlone(who)
            : r.refused === 'cannotRemove'
              ? t.cannotRemove(who)
              : r.refused === 'unchanged'
                ? t.dockUnchanged(who)
                : target.kind === 'split'
                  ? t.dockNoSplit
                  : t.dockNowhere;
    return { refused: r.refused, reason };
  };
  // A refused guide takes no area (a drop there falls to what is under it), but an edge band keeps its own: within it, a
  // drop is that edge's, refused, never the group under it.
  const zone = (z: DockZone & { readonly target: DockTarget }, refused = refusal(z.target)) =>
    zones.push(refused ? { ...z, ...refused, hit: z.rank === DockRank.band ? z.hit : None } : z);
  const name = (id: string) => {
    const g = findGroup(layout, id)?.group;
    return g?.active ? title(g.active) : '';
  };
  // A tab's place counts the group's views without the dragged one (`moveView`'s index).
  const tabIndex = (group: string, ref: ViewRef | undefined) => {
    const views = findGroup(layout, group)?.group.views ?? [];
    let i = ref === undefined ? views.length : views.indexOf(ref);
    if (dragged.kind === 'view' && fromId === group) {
      const own = views.indexOf(dragged.ref);
      if (own >= 0 && own < i) i--;
    }
    return i;
  };
  const rail = railGroup(layout);
  for (const g of boxes.groups) {
    if (g.id === draggedGroup) continue;
    const place = findGroup(layout, g.id);
    if (!place) continue;
    const window = place.window;
    const z = window ? DockRank.window + Math.min(window.z, 999) * WindowZStep : 0;
    if (g.strip) stripZones(g.id, g.strip, false, window ? z + WindowStripRank : DockRank.strip);
    const b = g.box;
    if (g.unboxed) {
      unboxedZones(g.id, place);
      continue;
    }
    if (b.width <= 0 || b.height <= 0) continue;
    const gname = name(g.id);
    for (const side of Sides) {
      const along = side === 'left' || side === 'right' ? b.width : b.height;
      const target: DockTarget = { kind: 'split', node: g.id, side };
      const small = !window && (b.width < CrowdedPx || along < MinGroupSize);
      zone(
        {
          target,
          guide: compassGuide(b, side),
          pictogram: side,
          hit: sideHit(b, side, edgeDepth(along)),
          preview: half(b, side),
          label: t.dockSplit(gname, side),
          rank: DockRank.edge,
          owner: g.id,
        },
        small ? { refused: 'tooSmall', reason: t.dockTooSmall(gname) } : refusal(target),
      );
    }
    // The join: its centre (onto its own group, where it is: no change; its strip's carets reorder it).
    const own = dragged.kind === 'view' && fromId === g.id;
    const index = own ? place.group.views.indexOf(dragged.ref) : tabIndex(g.id, undefined);
    // a view the placements hold, onto its own group: back in its tab (a placement's end, one `place`)
    const back = own && dragged.kind === 'view' && !!context.held?.(dragged.ref);
    const join: DockZoneTarget = back ? { kind: 'place', placement: 'home' } : { kind: 'tab', group: g.id, index };
    const why = back && dragged.kind === 'view' && context.stageRefusal?.(dragged.ref, 'home');
    const refusedJoin =
      join.kind === 'place' ? (why ? { refused: 'notPlaced' as const, reason: why } : undefined) : refusal(join);
    zones.push({
      target: join,
      guide: compassGuide(b, 'centre'),
      pictogram: 'join',
      hit: b,
      preview: b,
      label: t.dockJoin(gname),
      rank: window ? z : DockRank.centre,
      owner: g.id,
      ...refusedJoin,
    });
  }
  // The rail (docking L3): its carets between its view buttons, and its slot under the last for the whole drag.
  if (rail && boxes.rail && rail.id !== draggedGroup) {
    stripZones(rail.id, boxes.rail, true, DockRank.strip);
    const st = boxes.rail;
    const last = st.tabs[st.tabs.length - 1];
    const top = last ? last.y + last.height + GuideGapPx : st.box.y + GuideGapPx;
    const target: DockTarget = { kind: 'tab', group: rail.id, index: tabIndex(rail.id, undefined) };
    const refused = refusal(target);
    // At its end already: no slot (no change).
    if (refused?.refused !== 'unchanged')
      zones.push({
        target,
        guide: rect(st.box.x + (st.box.width - GuidePx) / 2, top, GuidePx, GuidePx),
        pictogram: 'rail',
        hit: None,
        preview: rect(st.box.x + 4, top - GuideGapPx / 2, st.box.width - 8, last ? last.height : GuidePx),
        label: t.dockRail,
        rank: DockRank.strip,
        ...refused,
      });
  }
  edgeZones();
  contentZones();
  if (boxes.avoid)
    clearGuides(
      zones,
      boxes.avoid,
      boxes.shell,
      (o) => (o === 'content' ? boxes.content : boxes.groups.find((g) => g.id === o)?.box),
      (x, y) => compassAt(zones, x, y),
    );
  return zones;

  /** A group with no box: its four splits and its join, as zones with no places on screen (Move to's rows). */
  function unboxedZones(id: string, place: NonNullable<ReturnType<typeof findGroup>>): void {
    const gname = name(id);
    const none = { hit: None, preview: None, rank: DockRank.centre, owner: id, unboxed: true };
    for (const side of Sides) {
      const target: DockTarget = { kind: 'split', node: id, side };
      zone({ ...none, target, label: t.dockSplit(gname, side) }, refusal(target));
    }
    const own = dragged.kind === 'view' && fromId === id;
    const index = own ? place.group.views.indexOf(dragged.ref) : tabIndex(id, undefined);
    const join: DockTarget = { kind: 'tab', group: id, index };
    zones.push({ ...none, target: join, label: t.dockJoin(gname), pictogram: 'join', ...refusal(join) });
  }

  function stripZones(group: string, st: DockStrip, column: boolean, rank: number): void {
    const n = st.tabs.length;
    const lo = (r: Rect) => (column ? r.y : r.x);
    const hi = (r: Rect) => (column ? r.y + r.height : r.x + r.width);
    const mid = (r: Rect) => (lo(r) + hi(r)) / 2;
    const last = st.tabs[n - 1];
    const gname = name(group);
    for (let i = 0; i <= n; i++) {
      const ref = i < n ? st.refs[i] : undefined;
      const target: DockTarget = { kind: 'tab', group, index: tabIndex(group, ref) };
      const refused = refusal(target);
      // Next to itself, or a place not there: no caret.
      if (refused?.refused === 'unchanged' || refused?.refused === 'nowhere') continue;
      const a = i === 0 ? lo(st.box) : mid(st.tabs[i - 1]);
      // After the last tab: up to a tab's length past it (the rail's empty part below is the shell's edge band).
      const b =
        i === n ? (last ? Math.min(hi(st.box), hi(last) + (hi(last) - lo(last))) : hi(st.box)) : mid(st.tabs[i]);
      const at =
        i === 0
          ? st.tabs[0]
            ? lo(st.tabs[0])
            : lo(st.box)
          : i === n
            ? hi(last)
            : (hi(st.tabs[i - 1]) + lo(st.tabs[i])) / 2;
      const cross = column ? st.box.x : st.box.y;
      const depth = column ? st.box.width : st.box.height;
      const before = ref ? title(ref) : '';
      zones.push({
        target,
        hit: column ? rect(cross, a, depth, b - a) : rect(a, cross, b - a, depth),
        preview: column ? rect(cross + 4, at - 1, depth - 8, 2) : rect(at - 1, cross + 4, 2, depth - 8),
        label: column
          ? ref
            ? t.dockRailBefore(before)
            : t.dockRail
          : ref
            ? t.dockJoinBefore(gname, before)
            : t.dockJoin(gname),
        rank,
        owner: column ? undefined : group,
        ...refused,
      });
    }
  }

  function edgeZones(): void {
    const s = boxes.shell;
    const e = edgeNodes(layout.root);
    const midY = s.y + s.height / 2 - GuidePx / 2;
    const main = boxes.free ?? boxes.main;
    const lowerHalf = (b: Rect) => rect(b.x, b.y + b.height / 2, b.width, b.height / 2);
    const band = (home: Home, hit: Rect, guide: Rect, preview: Rect) =>
      zone({
        target: { kind: 'edge', home },
        guide,
        pictogram: `edge-${home}`,
        hit,
        preview,
        label: t.dockEdge(home, !!e[home], home === 'bottom' && e.bottom?.kind === 'group'),
        rank: DockRank.band,
      });
    const left = boxes.edges?.left;
    band(
      'left',
      rect(s.x, s.y, EdgeBandPx, s.height),
      rect(s.x + EdgeGuideInsetPx, midY, GuidePx, GuidePx),
      left ? lowerHalf(left) : rect(s.x, s.y, DefaultColumnSize, s.height),
    );
    // The right band under the rail's buttons (its strip takes the drops between them); its guide inside the rail's
    // edge, never over the rail (the rail's own guide is its slot).
    const st = boxes.rail;
    const lastButton = st?.tabs[st.tabs.length - 1];
    const rightTop = !st
      ? s.y
      : lastButton
        ? Math.min(st.box.y + st.box.height, lastButton.y + 2 * lastButton.height)
        : st.box.y;
    const railX = st ? st.box.x : s.x + s.width;
    const right = boxes.edges?.right;
    band(
      'right',
      rect(s.x + s.width - EdgeBandPx, rightTop, EdgeBandPx, s.y + s.height - rightTop),
      rect(railX - EdgeGuideInsetPx - GuidePx, midY, GuidePx, GuidePx),
      right ? lowerHalf(right) : rect(railX - DefaultColumnSize, s.y, DefaultColumnSize, s.height),
    );
    const bottom = boxes.edges?.bottom;
    const h = Math.min(DefaultBottomSize, main.height / 2);
    band(
      'bottom',
      rect(s.x, s.y + s.height - EdgeBandPx, s.width, EdgeBandPx),
      rect(s.x + s.width / 2 - GuidePx / 2, s.y + s.height - EdgeGuideInsetPx - GuidePx, GuidePx, GuidePx),
      bottom ?? rect(main.x, main.y + main.height - h, main.width, h),
    );
  }

  function contentZones(): void {
    const c = boxes.content;
    if (!c || c.width <= 0 || c.height <= 0) return;
    for (const side of Sides) {
      const along = side === 'left' || side === 'right' ? c.width : c.height;
      zone({
        target: { kind: 'region', side },
        guide: compassGuide(c, side),
        pictogram: side,
        hit: sideHit(c, side, edgeDepth(along)),
        preview: half(c, side),
        label: t.dockContent(side),
        rank: DockRank.contentEdge,
        owner: 'content',
      });
    }
    if (dragged.kind === 'view') bandZones(c, dragged.ref);
    const staged = dragged.kind === 'view' && stageZones(c, dragged.ref);
    // Window (a view that may be neither over the content nor in its place, a group): a window at the pointer, its
    // preview its size. Beside Over and In place it has no guide nor area, and Move to still lists it.
    const ref = dragged.kind === 'view' ? dragged.ref : from?.group.active;
    const size = (ref && context.windowSize?.(ref)) || DefaultWindowSize;
    const w = Math.min(size.width, c.width);
    const h = Math.min(size.height, c.height);
    const mid = rect(c.x + (c.width - w) / 2, c.y + (c.height - h) / 2, w, h);
    const m = boxes.main;
    zone({
      target: { kind: 'float', rect: rect(mid.x - m.x, mid.y - m.y, w, h) },
      ...(staged ? { hit: None, listed: true } : { guide: compassGuide(c, 'centre'), pictogram: 'window', hit: c }),
      preview: mid,
      label: t.dockWindow,
      rank: DockRank.contentCentre,
      owner: 'content',
      atPointer: true,
    });
  }

  /**
   * Over and In place (shell §3.10), for a view whose drop is the stage's (`placements.drop`) and that allows either: the centre guide In place, Over beside it (a
   * diagonal step), the content's area away from its edges Over's (In place's when Over is refused); a refused one
   * greyed with its reason, no area. Whether they are offered.
   */
  function stageZones(c: Rect, ref: ViewRef): boolean {
    const ask = context.stageRefusal;
    if (!ask || !context.stageDrop?.(ref)) return false;
    const now = context.placementOf?.(ref);
    const reasons = { replace: ask(ref, 'replace'), over: ask(ref, 'over') };
    if (reasons.replace !== undefined && reasons.over !== undefined) return false;
    // the area: Over's, else In place's (one refused, or where the view is already)
    const free = (p: 'over' | 'replace') => reasons[p] === undefined && now !== p;
    const area = free('over') ? 'over' : free('replace') ? 'replace' : undefined;
    const centre = compassGuide(c, 'centre');
    const step = GuidePx + GuideGapPx;
    const e = EdgeGuideInsetPx;
    const places = [
      { placement: 'replace', guide: centre, preview: c, label: t.placeReplace },
      {
        placement: 'over',
        guide: rect(centre.x + step, centre.y - step, GuidePx, GuidePx),
        preview: rect(c.x + e, c.y + e, Math.max(0, c.width - 2 * e), Math.max(0, c.height - 2 * e)),
        label: t.placeOver,
      },
    ] as const;
    for (const p of places) {
      const reason = reasons[p.placement];
      const unchanged = reason === undefined && now === p.placement;
      const refused = reason !== undefined || unchanged;
      zones.push({
        target: { kind: 'place', placement: p.placement },
        guide: p.guide,
        pictogram: p.placement,
        hit: !refused && p.placement === area ? c : None,
        preview: p.preview,
        label: p.label,
        rank: DockRank.contentCentre,
        owner: 'content',
        ...(refused
          ? { refused: unchanged ? 'unchanged' : 'notPlaced', reason: unchanged ? t.dockUnchanged(title(ref)) : reason }
          : {}),
      });
    }
    return true;
  }

  /**
   * The compass's outer guide at each edge (shell §3.10): the view laid as a band there, its preview a strip along that
   * edge of the content; a guide only (no area), greyed with the view's reason where it may not lie.
   */
  function bandZones(c: Rect, ref: ViewRef): void {
    for (const side of Sides) {
      const target: DockTarget = { kind: 'band', edge: side };
      const reason = context.bandRefusal?.(ref, side);
      const across = side === 'left' || side === 'right' ? c.width : c.height;
      const d = Math.min(DefaultBandSize, Math.floor(across * BandMaxShare));
      const outer = compassGuide(c, side);
      const step = GuidePx + GuideGapPx;
      const dx = side === 'left' ? -step : side === 'right' ? step : 0;
      const dy = side === 'top' ? -step : side === 'bottom' ? step : 0;
      zone(
        {
          target,
          guide: rect(outer.x + dx, outer.y + dy, GuidePx, GuidePx),
          pictogram: `band-${side}`,
          hit: None,
          preview: sideHit(c, side, d),
          label: t.placeBand(side),
          rank: DockRank.contentEdge,
          owner: 'content',
        },
        refusal(target) ?? (reason ? { refused: 'notAtEdge', reason } : undefined),
      );
    }
  }
}

const inside = (r: Rect, x: number, y: number) => x >= r.x && x < r.x + r.width && y >= r.y && y < r.y + r.height;

/**
 * The zone under a point (docking L3's hit order), or -1: a guide first (an edge guide or the rail's slot always; a
 * compass's only over the group whose area is hit), then the highest-ranked area (on a tie, the later); `guidesOnly`
 * (a window's drag, docking L4), a guide or nothing. Allocation-free.
 */
export function hitZone(zones: readonly DockZone[], x: number, y: number, guidesOnly = false): number {
  let best = -1;
  for (let i = 0; i < zones.length; i++) {
    if (!inside(zones[i].hit, x, y)) continue;
    if (best < 0 || zones[i].rank >= zones[best].rank) best = i;
  }
  const owner = areaOwner(zones, best);
  let guide = -1;
  for (let i = 0; i < zones.length; i++) {
    const z = zones[i];
    if (!z.guide || !inside(z.guide, x, y)) continue;
    if (z.owner !== undefined && z.owner !== owner) continue;
    if (guide < 0 || z.rank >= zones[guide].rank) guide = i;
  }
  return guide >= 0 || guidesOnly ? guide : best;
}

/**
 * Whose compass shows at a point: the group (or `content`) whose area is under it, or undefined. A refused split's area
 * is empty, so its group's centre answers.
 */
export function compassAt(zones: readonly DockZone[], x: number, y: number): string | undefined {
  let best = -1;
  for (let i = 0; i < zones.length; i++) {
    if (!inside(zones[i].hit, x, y)) continue;
    if (best < 0 || zones[i].rank >= zones[best].rank) best = i;
  }
  return areaOwner(zones, best);
}

function areaOwner(zones: readonly DockZone[], i: number): string | undefined {
  return i < 0 ? undefined : zones[i].owner;
}

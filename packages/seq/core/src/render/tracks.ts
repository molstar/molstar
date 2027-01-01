/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

import { type Issue, issueOf } from '@molstar/core/repr/tree';
import type { Want } from '@molstar/seq-core/data';
import {
  expandTemplate,
  type ResolvedLayer,
  type ResolvedSection,
  type ResolvedTrack,
  sameBlocks,
  templateNodes,
  type MemberAxis,
} from '@molstar/seq-core/view';
import { AxisTransform, type Viewport } from './axis.js';
import { DefaultRenderConfig, fontSize, type RenderConfig } from './config.js';
import { RenderIssues } from './issues.js';
import {
  type Box,
  boxOf,
  EmptyOverlay,
  type LabelSink,
  type LayerType,
  type LayoutContext,
  sectionId,
} from './layer-type.js';
import type { LettersLay } from './letters.js';
import type { ThemeContext } from './channels.js';
import { colorKey, defaultColors, viewTheme } from './layer-color.js';
import { themeLocations } from './theme-locations.js';
import { knownVersion, LabelLane } from './sizing.js';
import type { RangesLay } from './ranges-lay.js';
import { blockLength, chipText } from './layout/blocks.js';
import { TracksLayout } from './layout/tracks.js';
import type { GridPlacement } from './layout/grid.js';
import type { PlaceContext, Placement, SectionLayoutType } from './layout/types.js';
import { narrowColumns, treeKept } from './narrow.js';
import {
  placeLanesRail,
  placeRail,
  placeRowsRail,
  placeSectionRail,
  Rail,
  type RailRow,
  railRowList,
  SlimRailPx,
} from './rail.js';
import type { RowsLay } from './rows.js';
import { rowsCount, rowsFillHeight, rowsShown } from './rows-fill.js';
import { RowHeight } from './rows-model.js';
import {
  type LayerLayout,
  type LayoutInput,
  LayoutState,
  type SectionLayout,
  type TrackLayout,
  type ViewLayout,
} from './tracks-types.js';
import { followAxis, followedWindow, multiSystem, ownPieces, sectionLayoutName, turned } from './tracks-axes.js';
import { type FrameSinks, reusable, sameGridY, SectionCache, viewStamp } from './tracks-cache.js';
import { acrossSpan, pendingPlacement, stripColumn, stripSpan } from './tracks-strips.js';
import {
  columnsFit,
  elidedLabel,
  labelColumnWidth,
  layerKey,
  measured,
  numbersGutter,
  rowsHeader,
  titleRowOf,
  viewColumns,
  widened,
} from './tracks-columns.js';
import { instanceInView, wantTemplate } from './tracks-templates.js';
import { bandHeights, firstType, rowsFill, rulerTrack } from './tracks-heights.js';
import { sectionHeaderOf, trackHeaderOf } from './tracks-headers.js';
import { collapsedSection, sectionName } from './headers.js';
import { GroupsHooks, registerGroups } from './groups-hooks.js';
import { BridgeHooks } from './bridge-hooks.js';
import type { Members } from './members.js';
import { MemberHooks } from './members-hooks.js';

export { multiSystem, sectionLayoutName } from './tracks-axes.js';
export { labelColumnWidth, layerKey } from './tracks-columns.js';
export { BreakSlop, drawView } from './tracks-draw.js';
export { bridgeAt, hitView } from './tracks-hit.js';
export {
  type BridgeLayout,
  type BridgeRibbon,
  type HeldDomains,
  type LayerLayout,
  type LayoutInput,
  LayoutState,
  type SectionLayout,
  type TrackLayout,
  type ViewLayout,
} from './tracks-types.js';
import { TooltipRender } from './tooltip-hooks.js';

// The tracks layout (_spec/render-tracks.md "Render", Tracks layout): sections stacked, each with its axis transform from its
// system and range (a follower's from its leader's view), tracks with heights in px under one label column, each
// track's layers in order over its box. Tracks below the page are not laid out: the draw lists are bounded by the
// screen. The layout keeps each layer's last layout, so buffers and lanes carry over frame to frame. This module is the
// layout pass (`layoutView`) and the tracks' public names; its records, axes, reuse, strips, label column, templates
// and heights, and the view's draw, emphasis and hit-test, are the `tracks-*.ts` modules beside it.

/** No layer types, no layouts: what a layout is given when its input names none (it draws nothing and says so). */
const NoTypes: Readonly<Record<string, LayerType<any, any>>> = {};
const NoLayouts: Readonly<Record<string, SectionLayoutType<any>>> = {};

/** A section's direction mark, or none: a reversed axis says so (`reversed`, or `along` what it reads along). */
function directionMark(section: ResolvedSection, config: RenderConfig): string | undefined {
  if (config.axis.directionMark === 'none' || section.axis.dir !== -1) return undefined;
  const along = section.axis.along;
  return along === undefined ? '← reversed' : `← along ${along.slice(along.lastIndexOf('/') + 1)}`;
}

// a section's track groups: their chunk loaded when a spec holds one (`groups-hooks.ts`)
registerGroups();

/** A section folded to its line: a tracks or text one with no blocks, folded (its viewport's, else its `folded`). */
function linedSection(section: ResolvedSection, own: SectionLayoutType<any>, viewport: Viewport | undefined): boolean {
  return (
    !collapsedSection(section) &&
    (viewport?.folded ?? section.params.folded === true) &&
    (own === TracksLayout || own.name === 'text') &&
    !section.blocks &&
    GroupsHooks.lineBands !== undefined
  );
}

/** The folded group whose bands hold band `j`, if any (a loop: no closure a band). */
function foldedAt<G extends { readonly folded: boolean; readonly first: number; readonly last: number }>(
  groups: readonly G[],
  j: number,
): G | undefined {
  for (let i = 0; i < groups.length; i++) {
    const g = groups[i];
    if (g.folded && j >= g.first && j <= g.last) return g;
  }
  return undefined;
}

const NoLays: readonly LayerLayout[] = [];
/** A prep in one lane (`lanes: one`): kept a prep, so a summary's lay key holds. */
const OneLane = new WeakMap<object, object>();
function oneLane(prep: unknown): unknown {
  if (typeof prep !== 'object' || prep === null) return prep;
  let p = OneLane.get(prep);
  if (!p) OneLane.set(prep, (p = { ...prep, one: true }));
  return p;
}
// what a record spreads where it adds nothing (a group's indent, its headers): one object, a layout allocates none for it
const NoProps = Object.freeze({});
const NoSectionLays: LayerLayout[] = [];

/** Whether a band's box reaches a placement's scrolled area (always where it does not scroll). */
function inScroll(p: Placement, b: Box): boolean {
  if (!p.clip || !(p.contentHeight > p.box.height + 0.5)) return true;
  return b.y < (p.scrollEnd || p.box.y + p.box.height) && b.y + b.height > (p.scrollY ?? p.box.y);
}

/**
 * Whether a layer of the track names its rows in the label column (`LayerType.rowNames`). A loop, not `some` with an
 * arrow: `layoutView` runs on a warm pan, and a closure a track was an allocation a frame (the rows' allocation tier).
 */
function namesRows(
  layers: readonly { readonly type: { rowNames?(lay: unknown): boolean }; readonly lay: unknown }[],
): boolean {
  for (let i = 0; i < layers.length; i++) if (layers[i].type.rowNames?.(layers[i].lay)) return true;
  return false;
}

export function layoutView(input: LayoutInput, state = new LayoutState(), again = false): ViewLayout {
  const known = knownVersion(input.types);
  const header = rowsHeader(input.view, input.rails);
  const given = input.config ?? DefaultRenderConfig;
  const base = measured(given, labelColumnWidth(input.view, given, input.text));
  // the first numbers take their own room in the label column, the labels keep theirs
  const first = header.numbers ? Math.ceil(input.text.measure(base.itemFont, '00000')) + 4 : 0;
  // the last numbers' gutter, and beside it a rows rail's column (fixed: a rail idle or live keeps the data's width)
  // (a section past its cap takes the same slot for its own rail: kept from the last layout, `sectionSlot`)
  const gutter =
    (header.numbers ? numbersGutter(input.text, base) : 0) + (header.rail || state.sectionSlot ? SlimRailPx : 0);
  // the row columns: the left ones widen the label column, the right ones the right gutter (and a gap before a rows
  // rail), yielding to a narrow view; kept while the view, the width and the room they read are
  const fixed = 2 * base.inset + base.labelWidth + base.labelGap + header.tree + first + gutter;
  const fit = columnsFit(state, viewColumns(input.view), input.size.width, fixed, base, header.rail);
  // a narrow frame: the label column to its floor, then the tree collapsed, the plot kept (narrow.ts)
  const narrow = header.tracks
    ? narrowColumns(
        input.size.width,
        fixed + (fit ? fit.left + fit.right : 0),
        base.labelWidth,
        header.tree,
        base,
        fixed + (fit?.own ?? 0),
        treeKept(input.viewports),
      )
    : undefined;
  const config = widened(
    narrow ? measured(given, narrow.labelWidth) : base,
    (narrow?.tree ?? header.tree) + first + (fit?.left ?? 0),
  );
  const right = gutter + (fit?.right ?? 0);
  const grants = fit?.grants;
  // a text section's lines leave the right columns their room (the text layout known by its registered name, as the
  // rows and grid ones below: never by the built-in's identity, which would bundle it into every composition)
  // (and the rail its slot: the last letter ends before it, _spec/render-layout.md "Render", Section scroll)
  const textWidth = input.size.width - (fit?.right ?? 0) - (state.sectionSlot ? SlimRailPx : 0);
  // (its maps and sets are made when something is put in them: most frames of a pan put nothing in most)
  let extents: Map<string, [number, number]> | undefined;
  const theme: ThemeContext = viewTheme(
    input.view,
    input.theme,
    input.domains
      ? (key) => input.domains!.state.domains.get(input.domains!.map(key))
      : (key) => state.domains.get(key),
    (key, lo, hi) => {
      const e = extents?.get(key);
      if (!e) (extents ??= new Map()).set(key, [lo, hi]);
      else {
        if (lo < e[0]) e[0] = lo;
        if (hi > e[1]) e[1] = hi;
      }
    },
    themeLocations(input.model, input.overlay ?? EmptyOverlay),
  );
  const dpr = input.dpr ?? 1;
  const types = input.types ?? NoTypes;
  const overlay = input.overlay ?? EmptyOverlay;
  const { width, height } = input.size;
  const wants: Want[] = [];
  const issues: Issue[] = [];
  let seen: Set<string> | undefined;
  const report = (i: Issue) => {
    const k = `${i.code}|${i.address ?? ''}`;
    if (seen?.has(k)) return;
    (seen ??= new Set()).add(k);
    issues.push(i);
  };
  const dataX = config.inset + config.labelWidth + config.labelGap;
  const dataW = Math.max(1, width - dataX - config.inset - right);
  // axes first, leaders before their followers (a follower may come first in the view)
  const bySection = sectionsOf(input.view);
  const layouts = input.layouts ?? NoLayouts;
  /** A section's layout: its name's in the layouts given, else tracks (a layout not given is said, once). */
  const layoutOf = (section: ResolvedSection) => {
    const name = sectionLayoutName(section, input.view);
    const layout = layouts[name];
    if (layout) return layout;
    if (name !== TracksLayout.name)
      report(
        issueOf(
          RenderIssues,
          'seq.render.layout',
          `The layout ${name} is not drawn here: the section is laid out as tracks`,
          {
            address: section.address,
            hint: RenderIssues.codes['seq.render.layout'].hint,
          },
        ),
      );
    return TracksLayout;
  };
  /**
   * What a follower reads of its leader (_spec/render-layout.md "Render", Section layouts): the leader's viewport as its layout
   * reads it (`followWindow`: a ring's window, a text's lines in view), else its transform's window (tracks).
   */
  const leaderWindow = (section: ResolvedSection, axis: AxisTransform): Viewport => {
    const layout = layoutOf(section);
    if (!layout.followWindow) return { start: axis.u0, end: axis.u1 };
    const viewport = input.viewports?.[section.address] ?? input.viewport;
    const heights = bandHeights(
      input,
      state,
      config,
      types,
      dataW,
      section,
      section.tracks,
      layout,
      true,
      report,
    ).heights;
    const pads = section.tracks.flatMap((t) => {
      const p = t.padding ?? config.trackPadding;
      return [p.top, p.bottom];
    });
    return layout.followWindow(section, axis, viewport, {
      width: layout.name === 'text' ? textWidth : width,
      config,
      text: input.text,
      heights,
      pads,
      ...(input.fillHeight !== undefined ? { fillHeight: input.fillHeight } : NoProps),
      ...(input.textDensity ? { textDensity: input.textDensity } : NoProps),
    });
  };
  const axes = new Map<string, AxisTransform | undefined>();
  let visiting: Set<string> | undefined;
  /** A following ring's window: its leader's range on its own axis (made when a ring follows). */
  let followed: Map<string, Viewport> | undefined;
  const axisOf = (section: ResolvedSection): AxisTransform | undefined => {
    if (axes.has(section.address)) return axes.get(section.address);
    const at = section.address;
    let made: { pieces: readonly number[]; viewport?: Viewport } | undefined;
    if (section.follow) {
      const leaderSection = bySection.get(section.follow.leader);
      if (visiting?.has(at) || !leaderSection) {
        const cycle = visiting?.has(at) === true;
        const code = cycle ? 'seq.render.follow.cycle' : 'seq.render.follow.leader';
        report(
          issueOf(
            RenderIssues,
            code,
            cycle ? 'The section follows itself through its leaders' : 'The section’s leader is not in the view',
            {
              address: at,
              hint: RenderIssues.codes[code].hint,
            },
          ),
        );
      } else if (sameBlocks(section, leaderSection) && section.axis.system !== leaderSection.axis.system) {
        // equal block lists follow by identity in units (_spec/render-tracks.md "Render", Blocks): the leader's window is the
        // follower's (a ring of the genome and its linear detail, two sections of one assembly)
        (visiting ??= new Set()).add(at);
        const leader = axisOf(leaderSection);
        visiting.delete(at);
        const own = ownPieces(section, input.model, input.data);
        if (leader && own) {
          const window = leaderWindow(leaderSection, leader);
          made = { pieces: own, viewport: window };
          if (layoutOf(section).window) {
            followed ??= new Map();
            followed.set(at, window);
            made = { pieces: own };
          }
        }
      } else if (
        (multiSystem(section) || multiSystem(leaderSection)) &&
        section.axis.system !== leaderSection.axis.system
      ) {
        // which block's map a follow would carry is a figure's choice no rule makes (_spec/render-tracks.md "Render",
        // Blocks); a grid over a section of blocks is on the blocks' own units, its follow the identity ("The grid
        // layout", A grid over blocks)
        report(
          issueOf(RenderIssues, 'seq.render.follow.blocks', 'Sections of unequal block lists cannot follow', {
            address: at,
            hint: RenderIssues.codes['seq.render.follow.blocks'].hint,
          }),
        );
      } else {
        (visiting ??= new Set()).add(at);
        const leader = axisOf(leaderSection);
        visiting.delete(at);
        const own = ownPieces(section, input.model, input.data);
        if (leader) made = followAxis(section, own, leader, leaderWindow(leaderSection, leader), config);
        // a follower that draws its whole axis with a window (a ring): the leader's range is its window
        if (made && own && layoutOf(section).window) {
          followed ??= new Map();
          followed.set(at, followedWindow(section, own, made));
          made = { pieces: own };
        }
      }
    }
    // a categorical x (`of` a rows system, EC-35): a piece a member, in its order
    const xMembers =
      section.members && membersOn(input.model, section.members, ownPieces(section, input.model, input.data));
    if (!made && xMembers) {
      const viewport = input.viewports?.[at] ?? input.viewport;
      made = { pieces: xMembers.pieces, ...(viewport ? { viewport } : {}) };
    }
    if (!made) {
      const own = ownPieces(section, input.model, input.data);
      // a layout that reads its viewport its own way (text: an anchor; a ring: its window) places over the whole axis
      const viewport = layoutOf(section).followWindow ? undefined : (input.viewports?.[at] ?? input.viewport);
      if (own) made = { pieces: turned(section, own, viewport), ...(viewport ? { viewport } : {}) };
    }
    const axis = made?.pieces.length
      ? AxisTransform.on(section.axis, made.pieces, dataX, dataW, dpr, made.viewport)
      : undefined;
    if (axis && xMembers && made?.pieces === xMembers.pieces) axis.members = xMembers;
    if (!axes.has(at)) axes.set(at, axis);
    return axes.get(at);
  };
  for (const section of input.view.sections) axisOf(section);
  /**
   * A grid's y (_spec/render-tracks.md "Render", The grid layout): x's pieces and window when it follows x on x's system; a
   * leader's image through its path (x's own, or a section's); else its own window (`viewport.y`), all of it by default.
   */
  const yOf = (section: ResolvedSection, axis: AxisTransform | undefined): PlaceContext['y'] => {
    const y = section.y;
    const own = y?.axis.ranges;
    if (!y || !own || !axis) return undefined;
    if (y.followsX && !y.follow) {
      // categorical (EC-35): x's window over y's own order (`member_order_y`)
      const members = y.members && membersOn(input.model, y.members, own);
      const window = { start: axis.u0, end: axis.u1 };
      if (members) return { axis: y.axis, pieces: members.pieces, members, viewport: window };
      return { axis: { ...y.axis, dir: axis.dir }, pieces: axis.pieces, viewport: window };
    }
    if (y.blocks && y.follow) {
      // a second section of blocks: its window on its blocks' units, as its own strips show it (EC-209)
      const leaderSection = bySection.get(y.follow.leader);
      const leader = leaderSection && axes.get(leaderSection.address);
      if (!leaderSection || !leader) return undefined;
      return { axis: y.axis, pieces: leader.pieces, viewport: leaderWindow(leaderSection, leader) };
    }
    if (y.follow) {
      const leaderSection = y.followsX ? section : bySection.get(y.follow.leader);
      const leader = y.followsX ? axis : leaderSection && axes.get(leaderSection.address);
      if (leaderSection && leader) {
        const window = y.followsX ? { start: axis.u0, end: axis.u1 } : leaderWindow(leaderSection, leader);
        const made = followAxis({ ...section, axis: y.axis, follow: y.follow }, own, leader, window, config);
        if (made) return { axis: y.axis, pieces: made.pieces, ...(made.viewport ? { viewport: made.viewport } : {}) };
      }
      return { axis: y.axis, pieces: own };
    }
    const v = (input.viewports?.[section.address] ?? input.viewport)?.y;
    // a categorical y (`of_y` a rows system, EC-35): a piece a member, in its order
    const members = y.members && membersOn(input.model, y.members, own);
    if (members) return { axis: y.axis, pieces: members.pieces, members, ...(v ? { viewport: v } : {}) };
    return { axis: y.axis, pieces: own, ...(v ? { viewport: v } : {}) };
  };
  const labelSize = fontSize(config.labelFont);
  const sections: SectionLayout[] = [];
  const used = new Set<string>();
  // the nodes shown, only where the overlay holds some (`nodes.holdShown`)
  const showing = config.nodes.holdShown && overlay.nodes.length ? new Set<string>() : undefined;
  // what a section's reuse compares besides its own viewport and reads (_spec/render-rows.md "Render", The key)
  const stamp = viewStamp(input, config, dpr, overlay, state);
  const sinks: FrameSinks = { wants, report, theme, used, showing };
  const colors = defaultColors(input.view);
  let y = config.inset;
  // a section whose every track is hidden collapses fully (the application lists them): no gap, no line, no rail
  let anyShown = false;
  // the pinned rails (`pinned`): a slim row each at the visible frame's foot, the first section's lowest, outside every
  // section's rows (a live canvas only: an export has none); their rows are kept free of the fill band
  let pinnedAt: Map<string, number> | undefined;
  if (input.rails && input.figure !== true)
    for (const s of input.view.sections) {
      const entry = input.rails[s.address];
      if (entry === undefined || collapsedSection(s) || layoutOf(s) !== TracksLayout) continue;
      if (s.blocks && s.params.arrange === 'stack') continue;
      if (railRowList(entry, false).includes('pinned')) (pinnedAt ??= new Map()).set(s.address, pinnedAt.size);
    }
  const pinnedPx = (pinnedAt?.size ?? 0) * SlimRailPx;
  // a bridge's band above the section after it in the stack (_spec/render-bridges.md "Render", Bridges): its height and a gap
  const bridgeRoom = input.view.bridges && BridgeHooks.rooms?.(input.view, config);
  // the section before was folded to its line: two lines stack with no gap (F2: two folded sections `2 × section.line`)
  let prevLined = false;
  // a section a reader can fold draws its header line, ▾ and its name (_spec/render-tracks.md "Render", Track groups, A folded
  // section): the view holds one folded to its line, or its own `folded` is set
  let holdsLine = false;
  for (const s of input.view.sections)
    holdsLine ||= linedSection(
      s,
      layouts[sectionLayoutName(s, input.view)] ?? TracksLayout,
      input.viewports?.[s.address] ?? input.viewport,
    );
  for (const section of input.view.sections) {
    const collapsed = collapsedSection(section);
    const own = layoutOf(section);
    const viewport = input.viewports?.[section.address] ?? input.viewport;
    // folded to its line (_spec/render-tracks.md "Render", Track groups, A folded section): a tracks or text section, laid out
    // as tracks; a ring, a plot or blocks have no line form (said below, once)
    const folded = !collapsed && (viewport?.folded ?? section.params.folded === true);
    const lineable = (own === TracksLayout || own.name === 'text') && !section.blocks;
    const lined = linedSection(section, own, viewport);
    const foldable = !collapsed && !lined && lineable && (holdsLine || section.params.folded !== undefined);
    if (anyShown && !collapsed)
      y += (lined && prevLined ? 0 : config.sectionGap) + (bridgeRoom?.get(section.address) ?? 0);
    if (!collapsed) {
      anyShown = true;
      prevLined = lined;
    }
    const axis = axes.get(section.address);
    if (!axis)
      report(
        issueOf(RenderIssues, 'seq.render.axis.pending', 'The section’s length is not known yet', {
          address: section.address,
          hint: RenderIssues.codes['seq.render.axis.pending'].hint,
        }),
      );
    const layout = lined ? TracksLayout : own;
    const lit = lined ? input.lit?.[section.address] : undefined;
    // an unchanged section is not laid out again: its placement and lays are drawn again (_spec/render-rows.md "Render",
    // The key: per section)
    const kept = state.sections.get(section.address);
    // a grid's y: part of its key (a leader it follows may move it alone)
    const gridY = section.y ? yOf(section, axis) : undefined;
    if (
      kept &&
      reusable(kept, section, layout, stamp, y, axis, viewport, input.data) &&
      sameGridY(kept.gridY, gridY) &&
      kept.lit === lit &&
      kept.foldable === foldable
    ) {
      kept.replay(sinks);
      if (layout.window) setWindow(layout, kept.layout.placement, section.address, viewport, followed, input, config);
      sections.push(kept.layout);
      y += kept.layout.height;
      continue;
    }
    // the kept layout's placement, read before the cache starts again
    const was = kept?.layout?.layout === layout ? kept.layout : undefined;
    const prevPlacement = was?.placement;
    const cache = kept ?? new SectionCache();
    cache.begin(input.data, sinks);
    const mine = cache.reads;
    const sectionReport = cache.report;
    const sectionTheme = cache.theme;
    const want = cache.want;
    const sectionTop = y;
    if (folded && !lineable)
      sectionReport(
        issueOf(RenderIssues, 'seq.render.section.fold', `A ${own.name} section is drawn open`, {
          address: section.address,
          hint: RenderIssues.codes['seq.render.section.fold'].hint,
        }),
      );
    // a ruler rail on a linear section (tracks, not a stack of blocks); a slim row of its own when no ruler is shown
    const railable = layout === TracksLayout && !(section.blocks && section.params.arrange === 'stack');
    const railOn = input.rails?.[section.address] !== undefined && railable && !collapsed && !lined;
    // the rail's row (`navigator.railPlace`): `top` above the first track, `bottom` under the last, else below the ruler
    // (a section with none shown takes `bottom`)
    const wanted = railOn ? railRowList(input.rails?.[section.address], input.figure === true) : NoRows;
    const topRail = wanted.includes('top');
    // its header line above its first track, in a layout that draws track headers (_spec/render-tracks.md "Render", Track
    // headers)
    const sectionHeader =
      (layout === TracksLayout || foldable) && !collapsed && !lined
        ? sectionHeaderOf(
            input,
            section,
            sectionId(section),
            y,
            config,
            foldable ? sectionName(input.model, section) : undefined,
          )
        : undefined;
    const headed = sectionHeader ? y + config.header.sectionPx : y;
    const top = topRail ? headed + SlimRailPx : headed;
    // a template is expanded here, over the overlay, into a track per node it selects; its source's region in view is
    // wanted, so the nodes it brings arrive
    // (a section of no template and no group shows its tracks as they are: no list made)
    const indices = indicesOf(section);
    const plain = indices.plain && !section.trackGroups && !lined && axis !== undefined;
    const shown = plain ? (section.tracks as ResolvedTrack[]) : [];
    // each shown track's index in the section's (a template's instance: −1), what a block's layers are kept by, and
    // the section's track it came from (an instance's template)
    const trackOf: number[] = plain ? indices.trackOf : [];
    const sourceOf: ResolvedTrack[] = plain ? shown : [];
    for (let ti = 0; !plain && ti < section.tracks.length; ti++) {
      const track = section.tracks[ti];
      if (!track.template) {
        trackOf[shown.length] = ti;
        sourceOf[shown.length] = track;
        shown.push(track);
        continue;
      }
      if (axis) wantTemplate(input, mine, section, track.template, axis, overlay, want);
      const instances = expandTemplate(input.model, overlay, section, track, config.maxTemplateTracks);
      if (instances.length >= config.maxTemplateTracks && templateNodes(track, overlay).length > instances.length)
        sectionReport(
          issueOf(
            RenderIssues,
            'seq.render.template.limit',
            `The template selects more than ${instances.length} nodes`,
            {
              address: track.address,
              hint: RenderIssues.codes['seq.render.template.limit'].hint,
            },
          ),
        );
      for (const t of instances) {
        // an instance whose node's region is out of view is not laid out: its track goes, its hold with it
        if (axis && !instanceInView(input, mine, section, track.template, axis, overlay, t, state)) continue;
        trackOf[shown.length] = -1;
        sourceOf[shown.length] = track;
        shown.push(t);
      }
    }
    // its groups folded (_spec/render-tracks.md "Render", Track groups): a folded group's tracks give way to its summary bands
    // (a section without groups calls nothing: its layout allocates nothing for them)
    const fold = section.trackGroups && !lined ? GroupsHooks.fold : undefined;
    const folding = fold
      ? fold(
          section,
          shown,
          trackOf,
          sourceOf,
          viewport?.groups ?? input.groups?.[section.address],
          layout === TracksLayout,
          config,
          (l) => firstType(l, types),
          sectionReport,
        )
      : undefined;
    // folded to its line: one band, its first summarized track's layers in their summary forms
    const line = lined ? GroupsHooks.lineBands!(section, shown, config, (l) => firstType(l, types)) : undefined;
    const bands = folding ?? line;
    if (bands) {
      shown.splice(0, shown.length, ...bands.shown);
      trackOf.splice(0, trackOf.length, ...bands.trackOf);
      sourceOf.splice(0, sourceOf.length, ...bands.sourceOf);
    }
    const originals = bands?.originals;
    const leads = folding?.leads;
    // a section that cannot be placed and says why (its issue, not a section still waiting for its source): one row
    // naming it, never a blank well per track (_spec/render-tracks.md "Render", Empty tracks)
    const said =
      !axis && layout === TracksLayout
        ? input.view.issues.find((i) => i.address === section.address && PlacedNowhere.test(i.code))
        : undefined;
    if (said) shown.length = Math.min(shown.length, 1);
    const byType = layout.heights?.(config) ?? config.heights;
    const sizedBands = bandHeights(input, state, config, types, dataW, section, shown, layout, false, sectionReport);
    // the kept heights, copied only where this layout changes them (a rows band's)
    let heights = sizedBands.heights as number[];
    const trackContents = sizedBands.contents;
    let trackEmpties = sizedBands.empties;
    // each track's padding inside its well, `[top, bottom]` a track: its own, else the config's (_spec/render-tracks.md
    // "Render", Tracks layout)
    // (its lists made at their length: a list grown from nothing takes room for seventeen)
    const pads: number[] = new Array(2 * shown.length);
    let padded = false;
    for (let j = 0; j < shown.length; j++) {
      const p = shown[j].padding ?? config.trackPadding;
      pads[2 * j] = p.top;
      pads[2 * j + 1] = p.bottom;
      if (p.top > 0 || p.bottom > 0) padded = true;
    }
    const ruler = wanted.includes('ruler') ? rulerTrack(shown, heights) : -1;
    // the rows drawn: a `ruler` rail with no ruler shown takes the `bottom` row, then duplicates dropped
    // (one row where it stands: the list as it is)
    const asked = wanted.length === 0 || (wanted.length === 1 && (wanted[0] !== 'ruler' || ruler >= 0));
    const rows: RailRow[] = asked ? (wanted as RailRow[]) : [];
    for (let r0 = 0; !asked && r0 < wanted.length; r0++) {
      const r = wanted[r0];
      const row = r === 'ruler' && ruler < 0 ? 'bottom' : r;
      if (!rows.includes(row)) rows.push(row);
    }
    const bottomRail = rows.includes('bottom');
    // the rail draws just below the ruler's bottom border: the ruler's well grows by the rail's row, so it never covers
    // the ticks or labels; only where a rail is drawn live (the canvas with rails on): an export has no row, a figure's
    // rails (navigators included) lie on the border (_spec/render-layout.md "Render", Navigators)
    if (ruler >= 0 && input.figure !== true) {
      pads[2 * ruler + 1] += SlimRailPx;
      padded = true;
    }
    // a rows band that fills (_spec/render-rows.md "Render", The rows layer): the section's room left on the page, at least
    // its default height (a figure, laid out for its content, takes the default)
    // a band of every row in a layout whose bands do not scroll (text: an alignment figure's lines repeat its rows)
    if (layout !== TracksLayout)
      for (let j = 0; j < shown.length; j++) {
        if (typeof shown[j].height === 'number' || rowsFill(shown[j]) === undefined) continue;
        const rows = rowsCount(shown[j], input.model);
        if (rows === undefined) continue;
        if (heights === sizedBands.heights) heights = heights.slice();
        heights[j] = rows * byType.rows + titleRowOf(shown[j], config);
      }
    const fill = shown.findIndex((t) => typeof t.height !== 'number' && rowsFill(t) === 'fill');
    if (fill >= 0 && !input.figure && layout === TracksLayout) {
      let used = 0;
      for (let j = 0; j < heights.length; j++)
        used += (j !== fill ? heights[j] + config.trackGap : 0) + pads[2 * j] + pads[2 * j + 1];
      if (heights === sizedBands.heights) heights = heights.slice();
      const n = rowsShown(shown[fill], input.model, config.rows.pinInPlace);
      const room = height - top - used - config.inset - pinnedPx;
      const filled = rowsFillHeight(heights[fill], room, n, titleRowOf(shown[fill], config));
      // a rows band with no `height` takes its rows up to `rows.maxPx` (then its rows scroll); `height: fill` takes the room
      let explicit = false;
      const fl = shown[fill].layers;
      for (let q = 0; q < fl.length; q++) if (fl[q].type === 'rows' && fl[q].params.height === 'fill') explicit = true;
      // `height: 'content'` on the track: every row, no cap (Track heights); its rows pending, the band's own height, never the room
      heights[fill] =
        shown[fill].height === 'content'
          ? n === undefined
            ? heights[fill]
            : Math.max(heights[fill], n * RowHeight + titleRowOf(shown[fill], config))
          : explicit
            ? filled
            : Math.min(filled, config.rows.maxPx);
    }
    if (said) {
      heights = [config.track.emptyPx];
      trackEmpties = ['note'];
    }
    const nb = shown.length;
    const lays: LayerLayout[][] = axis && layout === TracksLayout && !section.blocks ? new Array(nb) : [];
    const stripBreaks: number[][] = [];
    // one layer's layout into its kept lay (its cache key: the layer's, by strip where a layout has several)
    const layOne = (
      track: ResolvedTrack,
      layer: ResolvedLayer,
      type: LayerType<any, any>,
      cacheKey: string,
      ctx: LayoutContext,
    ): LayerLayout => {
      // a summary layer prepares as its member's (a toggle prepares nothing again)
      const source = originals?.get(layer) ?? layer;
      let prep = state.preps.get(source);
      if (prep === undefined) state.preps.set(source, (prep = type.prepare(source, input.model)));
      // a summary lane's: the member's prep in one lane (its data and extents shared)
      if (source !== layer && layer.params.lanes === 'one') prep = oneLane(prep);
      const keptLay = state.lays.get(cacheKey);
      const lay = type.layout(prep, ctx, mine, overlay, keptLay?.type === type ? keptLay.lay : undefined);
      cache.addUsed(cacheKey);
      // what a shown layer draws and goes through (a node, an item system)
      if (layer.data) cache.addShowing(layer.data.address, layer.data.system);
      const edges = layer.path?.edges;
      if (edges) for (let e = 0; e < edges.length; e++) cache.addShowing(edges[e].from, edges[e].to);
      // its wants refused together: "zoom in" over its band, said once (_spec/render-layer-types.md "Render", Data)
      // a want past its own tile bound at the coarsest level there is (`fittedLevel` found none that fits): the same
      const refused = mine.layerRefused?.(ctx.key) ?? (mine.wantRefused(ctx.key) ? 'tiles' : undefined);
      if (refused) {
        const why = refused === 'tiles' ? 'tiles' : 'read cost';
        ctx.report(
          issueOf(
            RenderIssues,
            'seq.render.zoom_in',
            `The layer's ${why} in view are past the store's bound: zoom in`,
            {
              address: ctx.key,
              hint: RenderIssues.codes['seq.render.zoom_in'].hint,
            },
          ),
        );
        const zoomIn = { key: ctx.key, layer, type, lay, zoomIn: true };
        state.lays.set(cacheKey, zoomIn);
        return zoomIn;
      }
      // the record too, while it says the same
      if (keptLay && keptLay.lay === lay && keptLay.layer === layer && keptLay.key === ctx.key && !keptLay.zoomIn)
        return keptLay;
      const out = { key: ctx.key, layer, type, lay };
      state.lays.set(cacheKey, out);
      return out;
    };
    /** A layer's type: the first of its fallbacks drawn here; none is said. */
    const typeOf = (layer: ResolvedLayer, key: string): LayerType<any, any> | undefined => {
      const type = firstType(layer, types);
      if (!type)
        sectionReport(
          issueOf(RenderIssues, 'seq.render.layer.type', 'No type of the layer’s fallbacks is drawn here', {
            address: key,
            hint: RenderIssues.codes['seq.render.layer.type'].hint,
          }),
        );
      return type;
    };
    /** Band `j`'s label lane, its layers' labels beside sharing it (kept in the state, one a band). */
    const labelLaneOf = (j: number): LabelLane => (state.labelLanes[j] ??= new LabelLane());
    /** A band's own scroll and row zoom (the viewport's `bands`, by track address). */
    const bandOf = (track: ResolvedTrack) => viewport?.bands?.[track.address];
    // one rows layer a section (the cursor has one row order): the first shown, a second said and not drawn
    let firstRows: string | undefined;
    for (const t of shown)
      for (const l of t.layers)
        if (firstRows === undefined && l.type === 'rows' && l.placed && l.params.hidden !== true)
          firstRows = layerKey(t, l);
    // the lays of a strip's bands (_spec/render-layout.md "Render", Section layouts: the lay cache bounded by the strips in view);
    // a `section` layer is laid out once a section, after
    const layStrip = (placement: Placement, i: number, labels?: LabelSink): boolean => {
      let pill = false;
      const strips = placement.strips;
      const a = strips.axes[i];
      const keyed = layout !== TracksLayout || strips.n > 1 || section.blocks !== undefined;
      // a block's strip draws its layers resolved onto the block's system (a path a block)
      const block = section.blocks?.[strips.block[i]];
      const span = stripSpan(strips, i);
      for (let j = 0; j < nb; j++) {
        const k = i * nb + j;
        // the band's last list while it holds the same layers' lays
        const before = was?.lays[k];
        let out = NoSectionLays;
        let n = 0;
        lays[k] = out;
        strips.used[k] = 0;
        const h = strips.bandH[k];
        // a band below the page is not laid out: nothing of it is drawn or asked for
        if (!(strips.bandY[k] + strips.dy[i] < height) || (h <= 0 && (layout !== TracksLayout || block))) continue;
        const track = shown[j];
        const band = bandOf(track);
        if (trackContents[j]) labelLaneOf(j).reset();
        const box = boxOf(was?.boxes[k], a.x0, strips.bandY[k], a.width, h);
        const layers = block && trackOf[j] >= 0 ? block.layers[trackOf[j]] : track.layers;
        for (const layer of layers) {
          if (!layer.placed || layer.params.hidden === true) continue; // a hidden layer is not drawn
          const key = layerKey(track, layer);
          const type = typeOf(layer, key);
          // a layout of two axes lays every layer out a strip at a time, `section` layers too (pairs as dots)
          if (!type || (type.scope === 'section' && !layout.axesY)) continue;
          if (type.name === 'rows' && key !== firstRows) {
            sectionReport(
              issueOf(RenderIssues, 'seq.render.rows.second', 'A section draws one rows layer', {
                address: key,
                hint: RenderIssues.codes['seq.render.rows.second'].hint,
              }),
            );
            continue;
          }
          const ck = colorKey(sourceOf[j], layer);
          const colorIndex = ck === undefined ? undefined : colors.get(ck);
          const ctx: LayoutContext = {
            box,
            axis: a,
            section,
            key,
            dpr,
            config,
            tokens: input.tokens,
            text: input.text,
            settled: input.settled ?? false,
            theme: sectionTheme,
            want,
            report: sectionReport,
            viewWidth: width,
            rulerNumbering: input.rulerNumbering,
            colorIndex,
            content: trackContents[j],
            labelLane: trackContents[j] ? labelLaneOf(j) : undefined,
            strip: i,
            // (every member named, none spread in: a record built by spreads is made over as it grows)
            span: Array.isArray(layer.params.across) ? acrossSpan(strips, i, shown, layer.params.across) : span,
            place: placement,
            labels: labels ?? 'inside',
            bandTop: band?.bandTop,
            rowScale: band?.rowScale,
            rowsZoom: input.rowsZoom,
            folds: band?.folds ?? input.folds?.[track.address],
            images: input.images,
            axisY: strips.ys[i],
            // a chip's pill: its label elided to its slot (its positions' px on its strip: the whole chip's)
            chip:
              block && strips.chip[i]
                ? chipText(input.text, config, block.label, a.scale * blockLength(block))
                : undefined,
            rowColumns: type.name === 'rows' ? grants?.get(key) : undefined,
            treePx: narrow && narrow.tree !== header.tree && type.name === 'rows' ? narrow.tree : undefined,
            treeOpen: narrow?.lacks && band?.tree && type.name === 'rows' ? true : undefined,
          };
          // kept by the strip's first unit, and its block's (a stack's blocks all start at 0)
          let at = block ? `${key}#${strips.block[i]}@${strips.first[i]}` : `${key}@${strips.first[i]}`;
          // a grid over blocks: a strip a pair of blocks, kept by its y block too
          if (block && strips.ys[i]) at += `|${strips.yBlock[i]}@${strips.yFirst[i]}`;
          const l = layOne(track, layer, type, keyed ? at : key, ctx);
          const u = type.used ? type.used(l.lay) : h;
          if (u > strips.used[k]) strips.used[k] = u;
          if (n >= 0 && before && before[n] === l) n++;
          else {
            if (out === NoSectionLays) lays[k] = out = n > 0 ? before!.slice(0, n) : [];
            n = -1;
            out.push(l);
          }
          if (type.name === 'letters' && strips.chip[i]) {
            const ll = l.lay as LettersLay;
            if (ll.isChip && ll.chip !== '' && ll.n > 0) pill = true;
          }
        }
        if (n > 0) lays[k] = n === before!.length ? (before as LayerLayout[]) : before!.slice(0, n);
      }
      return pill;
    };
    /** The `section` layers: once a section, over its box on the page, the placement their reader. */
    const laySection = (placement: Placement, a: AxisTransform): LayerLayout[] => {
      let out = NoSectionLays;
      if (layout.axesY) return out;
      state.takenLabels.reset();
      for (let band = 0; band < shown.length; band++)
        for (const layer of shown[band].layers) {
          const track = shown[band];
          if (!layer.placed || layer.params.hidden === true) continue;
          const key = layerKey(track, layer);
          const type = firstType(layer, types);
          if (type?.scope !== 'section') continue;
          const ctx: LayoutContext = {
            box: placement.box,
            axis: a,
            section,
            key,
            dpr,
            config,
            tokens: input.tokens,
            text: input.text,
            settled: input.settled ?? false,
            theme: sectionTheme,
            want,
            report: sectionReport,
            span: placement.box,
            place: placement,
            labels: 'inside',
            band,
            taken: state.takenLabels,
          };
          if (out === NoSectionLays) out = [];
          out.push(layOne(track, layer, type, `${key}@section`, ctx));
        }
      // the labels the layers offered, the strongest kept (a stub's label clear of every wedge and label kept)
      state.takenLabels.settle();
      return out;
    };
    // a block's band with no item (a stack's rows: `blocks.emptyTracks`): asked of a stack only
    const stacked = section.blocks !== undefined && section.params.arrange === 'stack';
    const emptyCtx = stacked ? { config, text: input.text, fit: 0, labelLane: false } : undefined;
    const bandEmpty = stacked
      ? (b: number, j: number): boolean => {
          const block = section.blocks?.[b];
          if (!block || trackOf[j] < 0) return false;
          for (const l of block.layers[trackOf[j]] ?? []) {
            if (!l.placed || l.params.hidden === true) continue;
            const type = firstType(l, types);
            if (!type?.content) return false;
            let prep = state.preps.get(l);
            if (prep === undefined) state.preps.set(l, (prep = type.prepare(l, input.model)));
            const c = type.content(prep, emptyCtx!);
            if (!c || c.partial || c.lanes > 0) return false;
          }
          // every layer placed here is empty, or none is placed (a layer of another block's system)
          return true;
        }
      : undefined;
    const sectionBox = (cache.box = boxOf(
      cache.box,
      dataX,
      top,
      Math.max(1, width - dataX - config.inset - right),
      Math.max(0, height - top),
    ));
    let placement: Placement;
    let sectionLays: LayerLayout[] = NoSectionLays;
    if (axis) {
      const ctx: PlaceContext = {
        width: layout.name === 'text' ? textWidth : width,
        height,
        dpr,
        config,
        tokens: input.tokens,
        text: input.text,
        model: input.model,
        box: sectionBox,
        axis,
        bands: shown,
        heights,
        pads: padded ? pads : undefined,
        leads,
        layStrip,
        bandEmpty,
        report: sectionReport,
        figure: input.figure ? true : undefined,
        fillHeight: input.fillHeight,
        mostHeight: input.mostHeight,
        textDensity: input.textDensity,
        rulerNumbering: input.rulerNumbering,
        windows: input.windows ? true : undefined,
        windowless:
          layout.window &&
          !(
            (windowActive(section.address, followed, input) || config.rings.window === 'always') &&
            (!input.figure || input.windows === true)
          )
            ? true
            : undefined,
        y: gridY,
      };
      placement = layout.place(line ? line.section : section, ctx, viewport, prevPlacement);
      if (layout.window) setWindow(layout, placement, section.address, viewport, followed, input, config);
      for (let i = 0; i < placement.strips.n; i++) stripBreaks.push(placement.strips.axes[i].breaks([]));
      sectionLays = laySection(placement, axis);
    } else placement = pendingPlacement(top, sectionBox, heights, pads, config, leads);
    // a section that scrolls past its cap (_spec/render-layout.md "Render", Section scroll): its scrolled area
    const scrolls = placement.clip === true && placement.contentHeight > placement.box.height + 0.5;
    const scrollY = placement.scrollY ?? placement.box.y;
    const scrollEnd = placement.scrollEnd || placement.box.y + placement.box.height;
    const fixedBands = placement.fixed ?? 0;
    // the section's tracks as bands of its first strip (on the page: tracks)
    const tracks: TrackLayout[] = new Array(nb);
    const strips = placement.strips;
    let by = top;
    for (let j = 0; j < nb; j++) {
      if (j) by += config.trackGap;
      if (leads) by += leads[j];
      const track = shown[j];
      // a grid's track is its plot (over blocks: its cells together), its well the plot's grown by its padding
      const plot = layout.name === 'grid' && strips.n ? (placement as GridPlacement) : undefined;
      // a stack's track sits in the first row that keeps it (the first block's, unless it left the track out)
      let at = 0;
      if (stacked && strips.n) while (at + 1 < strips.n && strips.bandH[at * nb + j] <= 0) at++;
      const pt = plot ? plot.padTop : strips.n ? strips.padT[at * nb + j] : pads[2 * j];
      const pb = plot ? plot.padBottom : strips.n ? strips.padB[at * nb + j] : pads[2 * j + 1];
      const kept = was?.tracks[j];
      const box = boxOf(
        kept?.box,
        dataX,
        plot ? plot.plotTop : strips.n ? strips.bandY[at * nb + j] + strips.dy[at] : by + pt,
        sectionBox.width,
        // a layout of two axes overlays its bands on the plot
        plot ? plot.plotHeight : heights[j],
      );
      const well = pt > 0 || pb > 0 ? boxOf(kept?.well, box.x, box.y - pt, box.width, box.height + pt + pb) : box;
      by += pt + heights[j] + pb;
      const layers = lays[j] ?? NoLays;
      // its header's line: its states (the "n filtered" chip among them) and slots; the label's room what its states
      // beside it leave (states on a line of their own leave it whole)
      // a folded group's bands: one header line, its first band's, acting on the group
      const fg = folding?.groups ? foldedAt(folding.groups, j) : undefined;
      const inFolded = fg !== undefined;
      const head =
        layout === TracksLayout && (!fg || fg.first === j) && !lined
          ? trackHeaderOf(input, section, sectionId(section), track, layers, sectionLays, well, config, fg?.group)
          : undefined;
      // a track of an open group indented; a folded group's bands leave the column to its header
      const indent = track.group && !track.summaryOf ? config.header.groupIndentPx : 0;
      const room = (head ? head.header.label.width : config.labelWidth) - indent;
      // a layer naming its rows in the column (a matrix's states) leaves it to them: no track label over the names
      const labelText =
        namesRows(layers) || inFolded ? '' : elidedLabel(state, input.text, config.labelFont, track.label, room);
      const labelWidth = input.text.measure(config.labelFont, labelText);
      // a track where it was, its header none: its record as it was (a pan of a view with no label column)
      if (
        kept &&
        !head &&
        !kept.header &&
        !indent &&
        !kept.indent &&
        kept.track === track &&
        kept.box === box &&
        kept.well === well &&
        kept.layers === layers &&
        kept.labelText === labelText &&
        kept.labelWidth === labelWidth
      ) {
        tracks[j] = kept;
        continue;
      }
      tracks[j] = {
        track,
        box,
        well,
        labelText,
        labelWidth,
        // centred on its well (its padding with it), not on its data
        labelY: head ? head.labelY : well.y + well.height / 2 + labelSize * 0.35,
        layers,
        // a header under the fixed head or past the box is neither drawn nor hit (its line wholly in the scrolled area)
        header:
          head &&
          (!scrolls ||
            j < fixedBands ||
            (head.header.line.y >= scrollY && head.header.line.y + head.header.line.height <= scrollEnd))
            ? head.header
            : undefined,
        indent: indent || undefined,
      };
    }
    y = top + placement.box.height;
    // the slim rail's row, under the tracks
    const bottomTop = y;
    if (bottomRail) y += SlimRailPx;
    // the column the emphasis spans with `emphasis.selectionShape: 'column'`: the tracks laid out on the page and the
    // gaps between them
    let bandEnd = -1;
    for (const t of tracks) if (t.box.y < height) bandEnd = Math.max(bandEnd, t.box.y + t.box.height);
    const first = tracks[0]?.box;
    const band =
      first && bandEnd > first.y ? boxOf(was?.band, first.x, first.y, first.width, bandEnd - first.y) : undefined;
    // each band's box and each strip's band column, in the strip's frame (tracks: its first strip's are the page's)
    const boxes: Box[] = new Array(strips.n * nb);
    const columns: (Box | undefined)[] = new Array(strips.n);
    for (let i = 0; i < strips.n; i++) {
      const a = strips.axes[i];
      for (let j = 0; j < nb; j++) {
        const k = i * nb + j;
        boxes[k] =
          i === 0 && layout.fillBands && !layout.axesY
            ? tracks[j].box
            : boxOf(was?.boxes[k], a.x0, strips.bandY[k], a.width, strips.bandH[k]);
      }
      columns[i] = i === 0 && layout.fillBands && !layout.axesY ? band : stripColumn(strips, i, height);
    }
    const text = tracks.length && !lined ? directionMark(section, config) : undefined;
    const mark = text
      ? {
          text,
          x: config.inset + tracks[0].labelWidth + 6,
          width: input.text.measure(config.labelFont, text),
        }
      : undefined;
    // the section's rails, one a row, each on the one window
    let rails: Rail[] | undefined;
    if (railOn && axis) {
      const own = ownPieces(section, input.model, input.data) ?? axis.pieces;
      for (const row of rows) {
        const rail = kept?.layout?.rails?.[rails?.length ?? 0] ?? new Rail();
        placeRail(
          rail,
          section,
          sectionId(section),
          axis,
          own,
          row === 'ruler' && ruler >= 0 ? tracks[ruler].box : undefined,
          row === 'top'
            ? headed
            : row === 'pinned'
              ? height - SlimRailPx * ((pinnedAt?.get(section.address) ?? 0) + 1)
              : bottomTop,
          viewport,
          config,
          input.figure === true,
          row === 'pinned',
        );
        (rails ??= []).push(rail);
      }
    }
    const rail = rails?.[0];
    // the section's own rail while its content scrolls inside its box (_spec/render-layout.md "Render", Section scroll): in the
    // right gutter's rail slot (a rows band's rail inside it moves into its band); a band's rail only while its band
    // reaches the scrolled area
    let sectionRail: Rail | undefined;
    if (scrolls && input.figure !== true) {
      sectionRail = kept?.layout?.sectionRail ?? new Rail();
      placeSectionRail(
        sectionRail,
        width - config.inset - SlimRailPx,
        scrollY,
        scrollEnd,
        section.address,
        sectionId(section),
        // the scrolled content: all of it less the fixed head above and a foot below the scrolled area
        placement.contentHeight - (scrollY - placement.box.y) - (placement.box.y + placement.box.height - scrollEnd),
        placement.top ?? 0,
        config,
      );
    }
    // each rows layer's rail, upright at the right edge (beside its last numbers), along its band's scrolled rows
    let rowsRails: Rail[] | undefined;
    if (input.rails && layout === TracksLayout)
      for (let j = 0; j < tracks.length; j++) {
        const t = tracks[j];
        if (input.rails[t.track.address] === undefined) continue;
        const l = t.layers.find((x) => x.type.name === 'rows');
        const lay = l?.lay as RowsLay | undefined;
        if (!lay || lay.figure || lay.total === undefined || !inScroll(placement, lay.box)) continue;
        const r = kept?.layout?.rowsRails?.[rowsRails?.length ?? 0] ?? new Rail();
        placeRowsRail(
          r,
          lay,
          t.track.address,
          sectionId(section),
          sectionRail ? lay.box.x + lay.box.width - SlimRailPx : width - config.inset - SlimRailPx,
          config,
          input.figure === true,
          input.rowsZoom,
        );
        (rowsRails ??= []).push(r);
      }
    // each ranges band whose lanes scroll inside it: a plain rail at its right edge (not in an export of every lane)
    let lanesRails: Rail[] | undefined;
    if (layout === TracksLayout)
      for (let j = 0; j < tracks.length; j++) {
        const ls = tracks[j].layers;
        for (let k = 0; k < ls.length; k++) {
          const lay = ls[k].lay as RangesLay;
          if (ls[k].type.name !== 'ranges' || !lay.scrolls || !(lay.scrollMax > 0) || !inScroll(placement, lay.box))
            continue;
          const r = kept?.layout?.lanesRails?.[lanesRails?.length ?? 0] ?? new Rail();
          placeLanesRail(
            r,
            lay.box,
            tracks[j].track.address,
            sectionId(section),
            lay.scrollMax + lay.room,
            lay.room,
            lay.top,
            config,
          );
          (lanesRails ??= []).push(r);
          break;
        }
      }
    const groups =
      folding?.groups && folding.groups.length && GroupsHooks.headers
        ? GroupsHooks.headers(
            folding.groups,
            tracks,
            section,
            config,
            (t) => input.text.measure(config.labelFont, t),
            (t, room) => elidedLabel(state, input.text, config.labelFont, t, room),
            // a scrolled section's: a header under the fixed head or past the box is neither drawn nor hit
            scrolls ? { y: scrollY, end: scrollEnd, fixed: fixedBands } : undefined,
            input.figure === true,
          )
        : undefined;
    // a folded section's header over its line: its name, its range in view, its lit item
    const lineHeader =
      lined && tracks.length
        ? GroupsHooks.line!(
            section,
            sectionName(input.model, section),
            tracks[0].well,
            axis,
            lit,
            config,
            (t) => input.text.measure(config.labelFont, t),
            input.figure === true,
          )
        : undefined;
    const sectionLayout: SectionLayout = {
      section,
      id: sectionId(section),
      layout,
      placement,
      axis,
      band,
      rail,
      rails,
      rowsRails,
      lanesRails,
      sectionRail,
      y: sectionTop,
      height: y - sectionTop,
      tracks,
      empties: trackEmpties,
      note: said?.message,
      header: sectionHeader,
      breaks: axis && band ? (stripBreaks[0] ?? NoBreaks) : NoBreaks,
      mark,
      lays,
      stripBreaks,
      boxes,
      columns,
      sectionLays,
      pageHeight: height,
      tokens: input.tokens,
      config,
      groups,
      line: lineHeader,
    };
    sections.push(sectionLayout);
    cache.layout = sectionLayout;
    cache.section = section;
    cache.stamp = stamp;
    cache.y = sectionTop;
    cache.axis = axis;
    cache.gridY = gridY;
    // a copy: a caller may hand the same record again with new numbers (the viewer reuses its own)
    cache.viewport = viewport ? { ...viewport } : undefined;
    cache.lit = lit;
    cache.foldable = foldable;
    state.sections.set(section.address, cache);
  }
  // a section gone from the view lets its cache go
  if (state.sections.size > input.view.sections.length) {
    const here = new Set(input.view.sections.map((s) => s.address));
    for (const k of [...state.sections.keys()]) if (!here.has(k)) state.sections.delete(k);
  }
  // a layer gone from the view lets its last layout go
  for (const key of state.lays.keys()) if (!used.has(key)) state.lays.delete(key);
  // open scales: settled, the union of this layout's extents is held (laid out once more with it where it moved);
  // moving, a scale seen for the first time takes this layout's extent for the next frame
  if (input.domains) {
    // the domains are another layout's: none held here
  } else if (input.settled) {
    let moved = (extents?.size ?? 0) !== state.domains.size;
    for (const [k, e] of extents ?? NoExtents) {
      const h = state.domains.get(k);
      if (!h || h[0] !== e[0] || h[1] !== e[1]) moved = true;
    }
    if (moved) {
      state.domains = extents ?? new Map();
      state.domainsVersion++;
      if (!again) return layoutView(input, state, true);
    }
  } else
    for (const [k, e] of extents ?? NoExtents)
      if (!state.domains.has(k)) {
        state.domains.set(k, e);
        state.domainsVersion++;
      }
  // the bridges, after their sides (the bridge chunk's: a view with one waits for it to land, `bridge-load.ts`)
  const bridges = bridgeRoom && BridgeHooks.layout?.({ input, state, config, theme, sections, wants, report });
  for (const i of overlay.issues) report(i);
  // the tooltips' tables, wanted beside the marks they decorate (Tooltip tables)
  TooltipRender.chunk?.tooltipWants(input.model, input.view, input.data, sections, wants);
  // a source's lanes grew in this layout: its track grows to them in the same frame, once (what is below moves once)
  if (!again && knownVersion(input.types) !== known) return layoutView(input, state, true);
  // a section came past its cap, or none is now: the gutter's rail slot for it, laid out again once
  let slot = false;
  for (let i = 0; i < sections.length; i++) if (sections[i].sectionRail) slot = true;
  if (slot !== state.sectionSlot) {
    state.sectionSlot = slot;
    if (!again) return layoutView(input, state, true);
  }
  const shownNodes = showing ? overlay.holds(showing) : NoNodes;
  return {
    width,
    height,
    dpr,
    tokens: input.tokens,
    config,
    sections,
    wants,
    issues,
    shown: shownNodes,
    narrow,
    pinnedPx: pinnedPx > 0 ? pinnedPx : undefined,
    bridges,
  };
}

const NoBreaks: readonly number[] = [];
const NoNodes: ViewLayout['shown'] = Object.freeze([]);
const NoExtents: ReadonlyMap<string, [number, number]> = new Map();

/** A view's sections by address, once a view (a view is immutable). */
const Sections = new WeakMap<LayoutInput['view'], ReadonlyMap<string, ResolvedSection>>();
function sectionsOf(view: LayoutInput['view']): ReadonlyMap<string, ResolvedSection> {
  let m = Sections.get(view);
  if (!m) Sections.set(view, (m = new Map(view.sections.map((s) => [s.address, s]))));
  return m;
}

/** What a section's own tracks are shown by, once a section: each its index, in order. */
const Indices = new WeakMap<ResolvedSection, { readonly plain: boolean; readonly trackOf: number[] }>();
function indicesOf(section: ResolvedSection) {
  let i = Indices.get(section);
  if (!i)
    Indices.set(
      section,
      (i = { plain: !section.tracks.some((t) => t.template), trackOf: section.tracks.map((_, j) => j) }),
    );
  return i;
}
/** The view's issues that say a section is placed nowhere (an unrelated issue at its address changes nothing). */
const PlacedNowhere = /^seq\.view\.section\.(system|complex)$/;

const NoRows: readonly RailRow[] = [];

/**
 * A placement's window (a ring's), out of its key: set on a kept placement too. Active while something follows the
 * section or it follows (its window then its leader's range); shown when active or `rings.window: 'always'`, in a
 * figure only with `windows`. A function of the module, not a closure a section a frame.
 */
function setWindow(
  layout: SectionLayoutType,
  placement: Placement,
  at: string,
  viewport: Viewport | undefined,
  followed: Map<string, Viewport> | undefined,
  input: LayoutInput,
  config: RenderConfig,
): void {
  const own = followed?.get(at);
  const active = windowActive(at, followed, input);
  const shown = (active || config.rings.window === 'always') && (!input.figure || input.windows === true);
  layout.window!(placement, own ?? viewport, active, shown);
}

/** Whether a section's window is active: it follows (its leader's range) or something follows it. */
function windowActive(at: string, followed: Map<string, Viewport> | undefined, input: LayoutInput): boolean {
  if (followed?.has(at)) return true;
  const sections = input.view.sections;
  for (let i = 0; i < sections.length; i++) if (sections[i].follow?.leader === at) return true;
  return false;
}

/** The members made for a resolved categorical axis (by its object: kept while the view is), with what they were for. */
const MembersOf = new WeakMap<MemberAxis, { model: LayoutInput['model']; n: number; members: Members }>();

/**
 * A categorical axis's members over its whole pieces (their count its length), once the chunk landed; else undefined.
 * Kept by the resolved axis, so a warm frame looks nothing up.
 */
function membersOn(
  model: LayoutInput['model'],
  axis: MemberAxis,
  whole: readonly number[] | undefined,
): Members | undefined {
  const n = whole && whole.length === 2 ? whole[1] - whole[0] : undefined;
  if (n === undefined || n <= 0) return undefined;
  const kept = MembersOf.get(axis);
  if (kept && kept.model === model && kept.n === n) return kept.members;
  const members = MemberHooks.membersOf?.(model, axis, n);
  if (members) MembersOf.set(axis, { model, n, members });
  return members;
}

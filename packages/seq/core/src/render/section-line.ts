/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

import type { ResolvedLayer, ResolvedSection, ResolvedTrack } from '@molstar/seq-core/view';
import type { AxisTransform } from './axis.js';
import type { RenderConfig } from './config.js';
import { Anchor, type PassWriter } from './draw-lists.js';
import { collapseOf, summaryLayer } from './groups.js';
import { ChevronPx } from './groups-hooks.js';
import type { FoldName } from './headers.js';
import { drawFoldName } from './headers-draw.js';
import type { Box, Hit, LayerType } from './layer-type.js';
import { baseSpanText } from './region-hover.js';
import { lanesHeight } from './sizing.js';
import type { SectionLayout } from './tracks-types.js';

// A section folded to one line (_spec/render-tracks.md "Render", Track groups, A folded section): one band `section.line` px high
// (F2: its height fixed while folded) holding its first summarized track's layers in their summary forms (a folded
// group's: a ranges layer in one lane, a values layer as a strip), and over the row's start its header inline: the
// section's name, the chevron ▸ (chrome: a figure draws none), its range in view and its lit item, muted (F1). Part of
// the groups chunk (lazy, `groups-hooks.ts`): a view without a folded section pays nothing for it.

const AnchorStart: number = Anchor.start;
/** Between the parts of the line's header (` · `), and the room the backdrop leaves past its text. */
const Sep = ' · ';
const PadPx = 6;

/** A folded section's line as the layout placed it: its row, its header's parts measured once, its hits made once. */
export interface SectionLine extends FoldName {
  /** The row: the data's x and width, `section.line` px high. */
  readonly box: Box;
  /** The chevron drawn (chrome: an export's figure draws none, the rest right after the name). */
  readonly chevron: boolean;
  /** The header's backdrop over the row's data (its text's extent). */
  readonly backdrop: Box;
  /** After the name and its chevron (`FoldName`), the muted rest (`7.66–7.69 Mb · R175H`). */
  readonly rest: string;
  readonly restWidth: number;
  /** The header's hit (`section-header`: its menu, its keys) and the chevron's (`section-fold`): made once a layout. */
  readonly hit: Hit;
  readonly fold?: Hit;
}

/**
 * What folding a section to its line gives the layout: its one band, the summary layers' originals, and the section
 * as its line places it (its `height` its content's: the line, F2).
 */
export interface LineBands {
  readonly section: ResolvedSection;
  readonly shown: ResolvedTrack[];
  readonly trackOf: number[];
  readonly sourceOf: ResolvedTrack[];
  readonly originals: ReadonlyMap<ResolvedLayer, ResolvedLayer>;
}

/** The band of a section's line, kept by the resolved section while its layers and height hold (a frame's key holds). */
const Bands = new WeakMap<ResolvedSection, { band: ResolvedTrack; out: LineBands }>();

/**
 * A folded section's one band: the track its `summary` names, else its first shown track that has a summary form (a
 * `lane` or a `strip` layer), its layers in those forms, centred in `section.line` px by the band's padding; none such
 * (the named track hidden, or with no such layer), an empty row.
 */
export function lineBands(
  section: ResolvedSection,
  shown: readonly ResolvedTrack[],
  config: RenderConfig,
  typeOf: (layer: ResolvedLayer) => LayerType<any, any> | undefined,
): LineBands {
  const layers: ResolvedLayer[] = [];
  const originals = new Map<ResolvedLayer, ResolvedLayer>();
  let source: ResolvedTrack | undefined;
  let lane = false;
  // the track the section names (`summary`), else its first shown track with a summary form
  const sum = section.params.summary;
  const named = typeof sum === 'string' && sum !== 'auto' ? `${section.address}/${sum}` : undefined;
  for (let j = 0; j < shown.length && !source; j++) {
    const t = shown[j];
    if (t.summaryOf || (named !== undefined && t.address !== named)) continue;
    for (const l of t.layers) {
      if (!l.placed || l.params.hidden === true) continue;
      const form = collapseOf(typeOf(l));
      if (form !== 'lane' && form !== 'strip') continue;
      const s = summaryLayer(l, form, t, '');
      originals.set(s, l);
      layers.push(s);
      if (form === 'lane') lane = true;
      source = t;
    }
  }
  const line = config.section.line;
  const height = Math.min(line, source ? (lane ? lanesHeight(1, config) : config.group.summary.stripPx) : line);
  const top = Math.floor((line - height) / 2);
  const kept = Bands.get(section);
  if (
    kept &&
    kept.band.height === height &&
    kept.band.padding?.top === top &&
    kept.band.layers.length === layers.length &&
    kept.band.layers.every((l, i) => l === layers[i])
  )
    return kept.out;
  const band: ResolvedTrack = {
    address: `${section.address}#line`,
    label: '',
    height,
    padding: { top, bottom: line - height - top },
    layers,
  };
  const placed: ResolvedSection = { ...section, params: { ...section.params, height: 'content' } };
  const out: LineBands = { section: placed, shown: [band], trackOf: [-1], sourceOf: [source ?? band], originals };
  Bands.set(section, { band, out });
  return out;
}

/** The last line of a section (by the resolved section), with what it was laid out from: a pan in place reuses it. */
const Lines = new WeakMap<
  ResolvedSection,
  { box: Box; range: string; lit: string | undefined; figure: boolean; config: RenderConfig; out: SectionLine }
>();

const Visible: number[] = [];

/**
 * A folded section's header over its row: its name (`name`), the chevron, the positions in view and its lit item, cut
 * to the row; measured once a layout, kept while its text and place hold.
 */
export function sectionLine(
  section: ResolvedSection,
  name: string,
  box: Box,
  axis: AxisTransform | undefined,
  lit: string | undefined,
  config: RenderConfig,
  measure: (text: string) => number,
  figure: boolean,
): SectionLine {
  Visible.length = 0;
  if (axis) axis.visible(Visible);
  let lo = Number.POSITIVE_INFINITY;
  let hi = Number.NEGATIVE_INFINITY;
  for (let i = 0; i < Visible.length; i += 2) {
    if (Visible[i] < lo) lo = Visible[i];
    if (Visible[i + 1] > hi) hi = Visible[i + 1];
  }
  const range = hi > lo ? baseSpanText(lo, hi) : '';
  const m = Lines.get(section);
  if (
    m &&
    m.range === range &&
    m.lit === lit &&
    m.figure === figure &&
    m.config === config &&
    m.box.x === box.x &&
    m.box.y === box.y &&
    m.box.width === box.width
  )
    return m.out;
  const chevron = figure ? 0 : ChevronPx;
  const x = box.x + 4;
  const rest = [range, lit ?? ''].filter(Boolean).join(Sep);
  const nameWidth = measure(name);
  const restWidth = rest ? measure(`${Sep}${rest}`) : 0;
  const size = Number.parseFloat(config.labelFont) || 12;
  const id = section.address.slice(section.address.lastIndexOf('/') + 1);
  const width = Math.min(box.width, x - box.x + nameWidth + chevron + restWidth + PadPx);
  const room = Math.max(0, box.x + width - x - chevron);
  const out: SectionLine = {
    box,
    chevron: !figure,
    backdrop: { x: box.x, y: box.y, width, height: box.height },
    baseline: box.y + box.height / 2 + size * 0.35,
    cx: x + Math.min(nameWidth, room),
    x,
    name,
    nameWidth,
    room,
    rest: rest ? `${Sep}${rest}` : '',
    restWidth,
    hit: { layer: section.address, section: id, system: '', target: 'section-header' },
    ...(figure ? {} : { fold: { layer: section.address, section: id, system: '', target: 'section-fold' as const } }),
  };
  Lines.set(section, { box, range, lit, figure, config, out });
  return out;
}

/** A folded section's header in the labels pass: its backdrop over the data, the name, the chevron, the rest muted. */
export function drawSectionLine(out: PassWriter, s: SectionLayout): void {
  const l = s.line!;
  const { tokens, config } = s;
  const g = out.args;
  const b = l.backdrop;
  g[0] = b.x;
  g[1] = b.y;
  g[2] = b.width;
  g[3] = b.height;
  g[4] = tokens.colors['msui-bg'];
  g[5] = 0;
  g[6] = 0;
  g[7] = 0;
  g[8] = 0;
  out.rectArgs();
  drawFoldName(out, l.chevron ? true : undefined, l, tokens, config);
  if (!l.rest) return;
  const from = l.chevron ? l.cx + ChevronPx : l.cx;
  g[0] = from;
  g[2] = l.restWidth;
  g[3] = Math.max(0, b.x + b.width - from);
  g[4] = tokens.colors['msui-text-muted'];
  out.textArgs(l.rest, AnchorStart, config.labelFont);
}

/** The hit of a folded section's header: the chevron's `section-fold`, else on its text `section-header`. */
export function hitSectionLine(s: SectionLayout, x: number, y: number): Hit | undefined {
  const l = s.line!;
  const b = l.backdrop;
  if (y < b.y || y >= b.y + b.height || x < b.x || x >= b.x + b.width) return undefined;
  if (l.fold && x >= l.cx && x < l.cx + ChevronPx) return l.fold;
  return l.hit;
}

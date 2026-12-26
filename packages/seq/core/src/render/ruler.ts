/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

import { issueOf } from '@molstar/core/repr/tree';
import { formatGenomic } from '@molstar/core/util/genomic';
import {
  findNumbering,
  type Numbering,
  type NumberingOf,
  type NumberingRun,
  parseLabel,
  type QuerySystem,
} from '@molstar/seq-core/query';
import type { NumberingEntry, StaticModel } from '@molstar/seq-core/resolve';
import type { ResolvedLayer } from '@molstar/seq-core/view';
import type { AxisTransform } from './axis.js';
import type { PolarWarp } from './layout/warp.js';
import { fontSize } from './config.js';
import { Anchor, drawPass, grown, NoColor, type PassName, type PassWriter, passDraws } from './draw-lists.js';
import { RenderIssues } from './issues.js';
import type { TextMetrics } from './text.js';
import { type Box, type Emphasis, type Hit, type LayerType, type LayoutContext, sectionId } from './layer-type.js';
import { readSourceNumbering } from './numberings.js';
import { mutedInk, type SeqTokens, withAlpha } from './tokens.js';

// the anchor a number read once (see ranges-draw.ts)
const AnchorMiddle: number = Anchor.middle;
const AnchorStart: number = Anchor.start;

// The `ruler` layer type (_spec/render-layer-types.md "Render", Layer types): the section's axis labelled by a numbering. Ticks at
// the labels that are multiples of a step of 1, 2 or 5 × 10ⁿ (the least whose px apart reach the label gap); insertion
// labels (100A, 111.1) are minor ticks, labeled where they clear what is drawn; a label that does not fit is skipped,
// never shrunk.
// It labels the positions where they are, so a reversed axis counts down and a collapsed one labels its pieces. Where a
// numbering has no label (past its coverage: a light chain's constant domain under Kabat) `unnumbered` says what is
// there: `mark` (default) a muted dashed line over the run, one muted note
// at its start and no ticks; `fallback` the run labelled by `fallbackNumbering` (ordinal when absent) in the muted
// style. A run is only the head and the tail past the numbering's labelled extent (its first and last labelled
// position, found once a numbering): a position without a label between them stays blank, as it was.

/** The ruler's own position loop covers this many positions a piece at most; past it labels are looked up by number. */
const LoopLimit = 4096;
/** Insertion labels are minor ticks from this many px a position (a tick at each is a comb below it). */
const MinorScale = 4;
/** The labels' font: tabular figures (`mono`). */
const RulerFont = '10px mono';
const MajorHeight = 6;
const MinorHeight = 3;
/** The px between a tick's end and its label. */
const LabelClear = 3;
/** Half a figure's height above its baseline, in ems. */
const HalfFigure = 0.35;
/** The ruler's text ink per token table: computed once a table, never per layout. */
const RulerInks = new WeakMap<SeqTokens, number>();
function rulerInk(tokens: SeqTokens): number {
  let ink = RulerInks.get(tokens);
  if (ink === undefined) {
    ink = mutedInk(tokens, tokens.colors['seq-ruler'], [tokens.colors['seq-track'], tokens.colors['msui-bg']]);
    RulerInks.set(tokens, ink);
  }
  return ink;
}
/** The muted style of an unnumbered run: its line and fallback ticks, its note and fallback labels (alpha of the ruler's). */
const MutedLine = 0.55;
const Dash = 3;
/** The note over an unnumbered run, its inset from the run's start and the least gap to a label. */
const Note = 'not numbered';
const NoteInset = 4;
const NoteGap = 4;
const LineArgs = new Float64Array(4);

export interface RulerPrep {
  /** The numbering id asked for (`ordinal` when absent). */
  readonly id: string;
  /**
   * The system's numbering of that id; undefined: a source's (`source`, read at layout) or unknown (reported, and
   * `ordinal` is used).
   */
  readonly numbering?: NumberingOf;
  /** A numbering the system declares whose labels are a source's rows: read from the store at layout. */
  readonly source?: { readonly model: StaticModel; readonly entry: NumberingEntry };
  readonly system?: QuerySystem;
  /** `units: bases`: an `ordinal` ruler labels in bp, kb or Mb by its step (_spec/render-layer-types.md "Render", Layer types). */
  readonly bases?: boolean;
  /** `unnumbered`: `mark` (the default, and for anything else) or `fallback`. */
  readonly unnumbered?: 'mark' | 'fallback';
  /** `fallback`: the numbering that labels an unnumbered run (the system's `ordinal` when `fallbackNumbering` is absent). */
  readonly fallback?: NumberingOf;
  /** A `fallbackNumbering` the system does not have: reported, and `mark` is used. */
  readonly unknownFallback?: string;
  /** The layer names no numbering: the host's is used where the system has it (`LayoutContext.rulerNumbering`). */
  readonly unnamed?: boolean;
  /** The host's numbering of the system, found once an id. */
  host?: { readonly id: string; readonly of: NumberingOf | undefined };
  /** The note's text with the track label and the numbering it was made for (made once a label, at layout: a patch of the label remakes it). */
  noteLabel?: string;
  noteId?: string;
  note?: string;
}

export interface RulerLay {
  key: string;
  system: string;
  section: string;
  box: Box;
  axis: AxisTransform;
  tokens: SeqTokens;
  font: string;
  fontSize: number;
  /** The ticks in view: their center x, whether major, and their label (empty: none drawn) with its measured width. */
  n: number;
  x: Float32Array;
  major: Uint8Array;
  labels: string[];
  widths: Float32Array;
  /**
   * On a ring: where each label's baseline middle goes, in the strip's frame (the warp takes it to its place on the
   * page, clear of the ticks); empty on a line, where a label stands over its tick on the one baseline.
   */
  ringX: Float64Array;
  ringY: Float64Array;
  /** Whether the strip is an arc of a ring. */
  ring: boolean;
  /** Whether the section prints a label at each group's end (`group_labels`): the ruler leaves those positions to it. */
  grouped: '' | 'above' | 'inline';
  /** Labels drawn: indices into the ticks, with the room taken. */
  shown: Uint8Array;
  /** Whether a tick (and its label) stands in an unnumbered run, in the fallback's muted style. */
  muted: Uint8Array;
  /** The unnumbered runs in view under `mark`: their left and right x (clipped to the box), pairs. */
  runs: Float32Array;
  nruns: number;
  /** The note over each run: its x (left edge, in `noteX`, NaN when it does not fit), measured width. */
  noteX: Float32Array;
  noteWidth: number;
  /** The ruler's color and its muted one, a tick's and a label's (by `muted`), made at layout: a draw allocates nothing. */
  tickColors: Float64Array;
  inkColors: Float64Array;
  /** The note's text: `not numbered`, with ` by <numbering>` where the track's label does not say it. */
  note: string;
}

export const RulerType: LayerType<RulerPrep, RulerLay> = {
  name: 'ruler',

  prepare(layer: ResolvedLayer, model: StaticModel): RulerPrep {
    const p = layer.params.numbering;
    const id = typeof p === 'string' && p ? p : 'ordinal';
    const system = layer.data ? model.system(layer.data.system) : undefined;
    const numbering = system ? findNumbering(system, id) : undefined;
    const entry = !numbering && system ? model.numberingOf(system.address, id) : undefined;
    const fallbackId = layer.params.fallbackNumbering;
    const named = typeof fallbackId === 'string' && fallbackId ? fallbackId : undefined;
    const fallback = system ? findNumbering(system, named ?? 'ordinal') : undefined;
    return {
      id,
      ...(numbering ? { numbering } : {}),
      ...(entry?.source ? { source: { model, entry } } : {}),
      ...(system ? { system } : {}),
      bases: layer.params.units === 'bases',
      ...(id === p ? {} : { unnamed: true }),
      unnumbered: layer.params.unnumbered === 'fallback' ? 'fallback' : 'mark',
      ...(fallback ? { fallback } : {}),
      ...(named && !fallback ? { unknownFallback: named } : {}),
    };
  },

  layout(prep, ctx: LayoutContext, data, _overlay, prev?: RulerLay): RulerLay {
    const { axis, box, config, tokens } = ctx;
    const lay: RulerLay = prev ?? {
      key: ctx.key,
      system: axis.system,
      section: sectionId(ctx.section),
      box,
      axis,
      tokens,
      font: RulerFont,
      fontSize: fontSize(RulerFont),
      n: 0,
      x: new Float32Array(64),
      major: new Uint8Array(64),
      labels: [],
      widths: new Float32Array(64),
      ringX: new Float64Array(0),
      ringY: new Float64Array(0),
      ring: false,
      shown: new Uint8Array(64),
      muted: new Uint8Array(64),
      runs: new Float32Array(8),
      nruns: 0,
      noteX: new Float32Array(4),
      noteWidth: 0,
      tickColors: new Float64Array(2),
      inkColors: new Float64Array(2),
      note: Note,
      grouped: '',
    };
    lay.key = ctx.key;
    lay.system = axis.system;
    lay.section = sectionId(ctx.section);
    lay.box = box;
    lay.axis = axis;
    lay.tokens = tokens;
    lay.font = RulerFont;
    lay.fontSize = fontSize(RulerFont);
    lay.n = 0;
    lay.nruns = 0;
    // on a ring the labels are fitted where the warp puts them: a px along the outer circle is less at the ruler's own
    const warp = ctx.place?.warpOf?.(ctx.strip ?? 0);
    lay.ring = warp !== undefined;
    const shrink = warp ? Math.max((warp.r0 - box.y - box.height / 2) / warp.r0, 0.05) : 1;
    lay.tickColors[0] = tokens.colors['seq-ruler'];
    lay.tickColors[1] = withAlpha(tokens.colors['seq-ruler'], MutedLine);
    // tick labels and the note hold 4.5:1 on the ruler's well and the page (`mutedInk`); a quieter label is the same ink
    const ink = rulerInk(tokens);
    lay.inkColors[0] = ink;
    lay.inkColors[1] = ink;
    lay.note = Note;
    const gl = axis.gsize > 0 ? ctx.section.params.group_labels : undefined;
    lay.grouped = axis.gsize > 0 && gl !== 'none' ? (gl === 'inline' ? 'inline' : 'above') : '';
    // a source's labels, once every tile of its system is in: no ticks while they come (pending, never ordinals); a
    // blank one is reported and labels by ordinals, as an unknown one does
    const read = prep.source
      ? readSourceNumbering(prep.source.model, prep.source.entry, data, {
          maxPositions: config.maxNumberingPositions,
          want: (w) => ctx.want(w),
        })
      : undefined;
    const fromSource = read?.status === 'held' ? read.numbering : undefined;
    // the host's, where the layer names none and the system has it; a system without it counts its ordinals, no issue
    const host = prep.unnamed && ctx.rulerNumbering !== undefined ? hostNumbering(prep, ctx.rulerNumbering) : undefined;
    const id = host ? host.numbering.id : prep.id;
    // only where the group labels print this ruler's numbering (the text's: its first layer naming one, else ordinals)
    if (
      lay.grouped &&
      (host || prep.numbering || fromSource ? id : 'ordinal') !==
        textNumberingId(ctx.section, prep.system, ctx.rulerNumbering)
    )
      lay.grouped = '';
    // a part of one position on a row of parts (an ion, a ligand's chip) is counted by nobody: no number, no tick
    const one = !!ctx.section.blocks && prep.system?.length === 1;
    if (one || read?.status === 'pending') {
      fit(lay, ctx, undefined, warp);
      return lay;
    }
    if (read?.status === 'held') for (const i of read.issues) ctx.report(i);
    else if (read?.status === 'blank') ctx.report(read.issue);
    else if (!prep.numbering && prep.id !== 'ordinal' && prep.id !== 'index')
      ctx.report(
        issueOf(RenderIssues, 'seq.render.numbering', `The system has no numbering ${prep.id}`, {
          address: ctx.key,
          hint: RenderIssues.codes['seq.render.numbering'].hint,
        }),
      );
    const numbering =
      host ??
      prep.numbering ??
      (fromSource ? { numbering: fromSource, shift: 0 } : undefined) ??
      (prep.system ? findNumbering(prep.system, 'ordinal') : undefined);
    if (prep.unknownFallback !== undefined && prep.unnumbered === 'fallback')
      ctx.report(
        issueOf(
          RenderIssues,
          'seq.render.numbering.fallback',
          `The system has no numbering ${prep.unknownFallback} for the unnumbered positions: they are marked`,
          { address: ctx.key, hint: RenderIssues.codes['seq.render.numbering.fallback'].hint },
        ),
      );
    // a block's ruler in a row of many (a genome's chromosomes, _spec/render-tracks.md "Render", Blocks): ticks as close as half
    // its width, so a block a few labels wide still counts its own positions (its labels still clear each other)
    const gap = ctx.section.blocks ? blockTickGap(axis.width * shrink, config.ruler.labelGap) : config.ruler.labelGap;
    // positions are whole: a short system wide on screen (a 5-residue chain) steps by 1, never 0.2 (1.2, 1.79999…)
    const step = Math.max(1, labelStep(axis.scale * shrink, gap));
    const ranges = axis.inView();
    const bases = prep.bases === true;
    // a numbering of its own (not a built-in, which labels every position) may not reach the whole system: the head
    // and the tail past its labelled extent are unnumbered
    const own =
      numbering && numbering.numbering.id !== 'ordinal' && numbering.numbering.id !== 'index' ? numbering : undefined;
    const fallback = prep.unnumbered === 'fallback' ? prep.fallback : undefined;
    const extent = own ? labelledExtent(own.numbering) : undefined;
    // positions of the system: `[lo, hi)` is labelled; none labelled: the whole system is unnumbered
    const lo = own && extent ? extent[0] + own.shift : Number.POSITIVE_INFINITY;
    const hi = own && extent ? extent[1] + 1 + own.shift : Number.POSITIVE_INFINITY;
    const unnumbered = (from: number, to: number) => {
      if (to <= from) return;
      if (fallback) tickRange(lay, fallback, from, to, step, false, true, true);
      else {
        lay.note = noteFor(prep, ctx, id);
        unnumberedRun(lay, from, to);
      }
    };
    for (let r = 0; r + 1 < ranges.length; r += 2) {
      const a = ranges[r];
      const b = ranges[r + 1];
      if (!own) {
        tickRange(lay, numbering, a, b, step, bases, false, true);
        continue;
      }
      unnumbered(a, Math.min(b, lo));
      // the host's counts beside the sequence it is over: an insertion code there is read on the residue, never a tick
      tickRange(lay, numbering, Math.max(a, lo), Math.min(b, hi), step, bases, false, !host);
      unnumbered(Math.max(a, hi), b);
    }
    fit(lay, ctx, rulerLabelsOf(lay, ctx), warp);
    return lay;
  },

  draw(lay, _pass: PassName, out: PassWriter, emphasis?: Emphasis) {
    drawPass(RulerDraws, lay, out, emphasis);
  },

  hit(lay, at): Hit | undefined {
    const x = at[0];
    const y = at[1];
    const { box } = lay;
    if (y < box.y || y >= box.y + box.height) return undefined;
    const position = lay.axis.positionAt(x);
    if (position < 0) return undefined;
    return { layer: lay.key, section: lay.section, position, system: lay.system };
  },
};

/** The block labels on this ruler's line (`blocks.labels: ruler`, the first track's ruler), when there are. */
const RulerLabels = { spans: [] as ArrayLike<number>, n: 0 };
function rulerLabelsOf(lay: RulerLay, ctx: LayoutContext): typeof RulerLabels | undefined {
  const p = ctx.place;
  if (!p?.rulerLabels || !p.rulerLabelN || p.rulerLabelY === undefined) return undefined;
  if (Math.abs(lay.box.y - p.rulerLabelY) > 0.5) return undefined;
  RulerLabels.spans = p.rulerLabels;
  RulerLabels.n = p.rulerLabelN;
  return RulerLabels;
}

/** The host's numbering of a ruler's system, found once an id (a layout allocates nothing for it). */
function hostNumbering(prep: RulerPrep, id: string): NumberingOf | undefined {
  if (prep.host?.id !== id) prep.host = { id, of: prep.system ? findNumbering(prep.system, id) : undefined };
  return prep.host.of;
}

/**
 * The numbering id a text section's numbers print: its first layer naming one the system has; the host's where none
 * names one; else `ordinal`.
 */
function textNumberingId(
  section: LayoutContext['section'],
  system: QuerySystem | undefined,
  host: string | undefined,
): string {
  for (const t of section.tracks)
    for (const l of t.layers) {
      const id = l.params.numbering;
      if (typeof id !== 'string' || !id || id === 'ordinal') continue;
      return system && findNumbering(system, id) ? id : 'ordinal';
    }
  if (host !== undefined && system && findNumbering(system, host)) return host;
  return 'ordinal';
}

/** The baseline of a ruler's labels in a band at `y` of `height` (what a text's line numbers share). */
export function rulerBaseline(y: number, height: number): number {
  return y + height - MajorHeight - LabelClear;
}

/**
 * The height a ruler needs on a ring for labels up to `width` px: its ticks and an upright label turned any way round
 * them (beside the ring's middle a label lies along the radius, its whole width out from the ticks).
 */
export function ringRulerHeight(width: number): number {
  return Math.ceil(MajorHeight + LabelClear + Math.hypot(width, 2 * HalfFigure * fontSize(RulerFont)));
}

/**
 * The width of a ruler's widest label up to position `n`. In `bases` a label's digits are its step's: `scale` px a
 * position and ticks `gap` px apart at the largest the ruler is drawn, and ten times the step, a smaller one's.
 */
export function rulerLabelWidth(text: TextMetrics, n: number, bases: boolean, scale: number, gap: number): number {
  if (!bases) return text.measure(RulerFont, String(n));
  const step = Math.max(1, labelStep(scale, gap));
  return Math.max(
    text.measure(RulerFont, genomicLabel(n, step)),
    // a coarser step writes some small numbers longer (`60 kb`, `0.06 Mb`); one past `n` labels nothing
    10 * step <= n ? text.measure(RulerFont, genomicLabel(n, 10 * step)) : 0,
  );
}

/** The least px between two ticks of a block's ruler `width` px wide: half its width, at least 24, at most `gap`. */
export function blockTickGap(width: number, gap: number): number {
  return Math.min(gap, Math.max(width / 2, 24));
}

/** The least step of 1, 2, 5 × 10ⁿ whose ticks are at least `gap` px apart at `scale` px a position. */
export function labelStep(scale: number, gap: number): number {
  const want = gap / Math.max(scale, 1e-9);
  const e = 10 ** Math.floor(Math.log10(want));
  for (const m of [1, 2, 5, 10]) if (m * e >= want) return m * e;
  return 10 * e;
}

/** The next tick's index, the arrays grown to hold it. */
function nextTick(lay: RulerLay): number {
  const j = lay.n++;
  if (j >= lay.x.length) {
    lay.x = grown(lay.x, j + 1);
    lay.major = grown(lay.major, j + 1);
    lay.widths = grown(lay.widths, j + 1);
    lay.shown = grown(lay.shown, j + 1);
    lay.muted = grown(lay.muted, j + 1);
  }
  return j;
}

/** The first and last labelled index of a numbering, once (a held numbering is one object); undefined: none labelled. */
const Extents = new WeakMap<Numbering, readonly [number, number] | null>();

function labelledExtent(n: Numbering): readonly [number, number] | undefined {
  let e = Extents.get(n);
  if (e === undefined) {
    if (n.runs) {
      // by run: the first one's start, the last one's end
      const last = Math.min(n.runs.length ? n.runs[n.runs.length - 1].end : 0, n.length) - 1;
      e = last >= 0 ? [n.runs[0].start, last] : null;
      Extents.set(n, e);
      return e ?? undefined;
    }
    let first = 0;
    while (first < n.length && n.labelAt(first) === undefined) first++;
    let last = n.length - 1;
    while (last > first && n.labelAt(last) === undefined) last--;
    e = first < n.length ? [first, last] : null;
    Extents.set(n, e);
  }
  return e ?? undefined;
}

/** The note over an unnumbered run: names the numbering where the ruler's track label does not (made once a label). */
function noteFor(prep: RulerPrep, ctx: LayoutContext, id: string): string {
  let label = '';
  for (const t of ctx.section.tracks) if (t.layers.some((l) => l.address === ctx.key)) label = t.label;
  if (prep.note === undefined || prep.noteLabel !== label || prep.noteId !== id) {
    prep.noteLabel = label;
    prep.noteId = id;
    prep.note = label.toLowerCase().includes(id.toLowerCase()) ? Note : `${Note} by ${id}`;
  }
  return prep.note;
}

/** An unnumbered run of the positions `[a, b)` in view: its x extent clipped to the box (a pair in `runs`). */
function unnumberedRun(lay: RulerLay, a: number, b: number) {
  const axis = lay.axis;
  if (!axis.cell(a)) return;
  let x0 = Math.min(axis.sx0, axis.sx1);
  let x1 = Math.max(axis.sx0, axis.sx1);
  if (!axis.cell(b - 1)) return;
  x0 = Math.min(x0, axis.sx0, axis.sx1);
  x1 = Math.max(x1, axis.sx0, axis.sx1);
  x0 = Math.max(x0, lay.box.x);
  x1 = Math.min(x1, lay.box.x + lay.box.width);
  if (x1 <= x0) return;
  const j = 2 * lay.nruns++;
  if (j + 2 > lay.runs.length) lay.runs = grown(lay.runs, j + 2);
  lay.runs[j] = x0;
  lay.runs[j + 1] = x1;
}

/** A tick at position `p` with a label, when its cell is in view. */
function tickAt(lay: RulerLay, p: number, label: string, major: boolean, muted: boolean) {
  const axis = lay.axis;
  if (!axis.cell(p)) return;
  const x = (axis.sx0 + axis.sx1) / 2;
  if (x < lay.box.x || x > lay.box.x + lay.box.width) return;
  const j = nextTick(lay);
  lay.x[j] = x;
  lay.major[j] = major ? 1 : 0;
  lay.muted[j] = muted ? 1 : 0;
  // a group's end number stands over its last cell: the position carries that label, the tick none (text layout, Numbers)
  lay.labels[j] = lay.grouped && axis.endsGroup(axis.unitAt(x), lay.grouped === 'inline') ? '' : label;
}

/**
 * A label in bases (`formatGenomic`) by its step, then its number, kept between layouts: a pan's frame lays out the
 * same ticks again and formats none of them (a format parsed once now, still building its string: 5 to 6 KB a frame of
 * p53's chromosome, 2026-11-23). Dropped whole past `GenomicLabelsCap` labels.
 */
const GenomicLabels = new Map<number, Map<number, string>>();
const GenomicLabelsCap = 4096;
let genomicLabelCount = 0;

function genomicLabel(n: number, step: number): string {
  let byN = GenomicLabels.get(step);
  if (!byN) {
    byN = new Map();
    GenomicLabels.set(step, byN);
  }
  let label = byN.get(n);
  if (label === undefined) {
    if (genomicLabelCount >= GenomicLabelsCap) {
      for (const m of GenomicLabels.values()) m.clear();
      genomicLabelCount = 0;
    }
    label = formatGenomic(n, step);
    byN.set(n, label);
    genomicLabelCount++;
  }
  return label;
}

/**
 * The ticks of the positions `[a, b)` in view (one piece): the labels that are multiples of the step, the insertions;
 * with `bases`, an `ordinal` ruler's labels in bp, kb or Mb by the step (another numbering keeps its own labels);
 * without `codes`, no insertion's.
 */
function tickRange(
  lay: RulerLay,
  of: NumberingOf | undefined,
  a: number,
  b: number,
  step: number,
  bases: boolean,
  muted: boolean,
  codes: boolean,
) {
  if (!of || b <= a) return;
  const { numbering, shift } = of;
  // an insertion code (100A, 111.1) a minor tick from MinorScale, never in the step's count: the step holds across
  // insertions, and an insertion never stands in for a round value the numbering lacks (an IMGT gap)
  const minors = codes && lay.axis.scale >= MinorScale;
  if (numbering.runs) {
    runTicks(lay, numbering.runs, a, Math.min(b, numbering.length + shift), shift, step, muted, minors);
    return;
  }
  const builtIn = numbering.id === 'ordinal' || numbering.id === 'index';
  if (b - a > LoopLimit || builtIn) {
    // labels by number: every multiple of the step between the piece's first and last label
    const l0 = labelNumber(numbering.labelAt(a - shift), builtIn);
    const l1 = labelNumber(numbering.labelAt(b - 1 - shift), builtIn);
    if (l0 === undefined || l1 === undefined) return;
    const lo = Math.min(l0, l1);
    const hi = Math.max(l0, l1);
    if ((hi - lo) / step > 4 * LoopLimit) return;
    const genomic = bases && numbering.id === 'ordinal';
    for (let n = Math.ceil(lo / step) * step; n <= hi; n += step) {
      const label = genomic ? genomicLabel(n, step) : String(n);
      const i = builtIn ? n - (numbering.id === 'index' ? 0 : 1) : numbering.indexOf(label);
      const p = i + shift;
      if (i >= 0 && p >= a && p < b) tickAt(lay, p, label, true, muted);
    }
    return;
  }
  for (let p = a; p < b; p++) {
    const label = numbering.labelAt(p - shift);
    if (label === undefined) continue;
    const parsed = parseLabel(label);
    if (parsed.int === undefined) tickAt(lay, p, label, true, muted);
    else if (parsed.kind === 0) {
      if (parsed.int % step === 0) tickAt(lay, p, label, true, muted);
    } else if (minors) tickAt(lay, p, label, false, muted);
  }
}

/**
 * The ticks of a numbering's runs over the positions `[a, b)`: in each run the multiples of the step it has, so a jump
 * between two runs is never counted across, and a system of any length costs its runs in view and its ticks.
 */
function runTicks(
  lay: RulerLay,
  runs: readonly NumberingRun[],
  a: number,
  b: number,
  shift: number,
  step: number,
  muted: boolean,
  minors: boolean,
) {
  // the first run that ends past `a`
  let k = 0;
  let to = runs.length;
  while (k < to) {
    const mid = (k + to) >> 1;
    if (runs[mid].end + shift <= a) k = mid + 1;
    else to = mid;
  }
  for (; k < runs.length && runs[k].start + shift < b; k++) {
    const r = runs[k];
    // the number of a position `p` in the run is `p + by`
    const by = r.first - r.start - shift;
    const from = Math.max(a, r.start + shift);
    const end = Math.min(b, r.end + shift);
    if (r.code) {
      if (minors) for (let p = from; p < end; p++) tickAt(lay, p, `${p + by}${r.code}`, false, muted);
      continue;
    }
    for (let n = Math.ceil((from + by) / step) * step; n - by < end; n += step)
      tickAt(lay, n - by, String(n), true, muted);
  }
}

/** A label's number; a built-in numbering's is all of it (no pattern matched a frame). */
function labelNumber(label: string | undefined, builtIn: boolean): number | undefined {
  if (label === undefined) return undefined;
  return builtIn ? Number(label) : parseLabel(label).int;
}

/**
 * Which labels are drawn: majors first, then minors, each only where it clears every one drawn and the data box. The
 * minors in priority order (one rule, the order decides who wins): the nearest a drawn major first, then the shorter
 * label, then by position, so the first insertion after a round value is labelled before the third, and a number
 * stands between every pair of majors where one fits. Decided at layout, never on a hover: no jitter. On a ring (`warp`)
 * each where the warp puts it, `placeOnRing`.
 * @internal
 */
export function fit(
  lay: RulerLay,
  ctx: Pick<LayoutContext, 'config' | 'text'>,
  taken?: { readonly spans: ArrayLike<number>; readonly n: number },
  warp?: PolarWarp,
) {
  if (warp && lay.ringX.length < lay.n + lay.nruns) {
    lay.ringX = grown(lay.ringX, lay.n + lay.nruns);
    lay.ringY = grown(lay.ringY, lay.n + lay.nruns);
  }
  // the gap a field, never an argument: a fractional number passed to a call is boxed
  FitGap[0] = Math.max(4, ctx.config.ruler.labelGap / 8);
  TakenN = 0;
  const seeded = taken ? 2 * taken.n : 0;
  if (Taken.length < 2 * lay.n + seeded) Taken = new Float64Array(Math.max(2 * lay.n + seeded, 2 * Taken.length));
  // what is drawn on the line already (the block labels on it, `blocks.labels: ruler`): the numbers clear it
  for (let k = 0; k < seeded; k++) Taken[TakenN++] = taken!.spans[k];
  // majors first, in tick order; the minors gathered (scratch kept between layouts: a layout allocates none of it)
  if (Minors.length < lay.n) Minors = new Int32Array(Math.max(lay.n, 2 * Minors.length));
  if (Near.length < lay.n) Near = new Float64Array(Math.max(lay.n, 2 * Near.length));
  const minors = Minors;
  const near = Near;
  let m = 0;
  for (let j = 0; j < lay.n; j++) {
    lay.shown[j] = 0;
    if (!lay.labels[j]) continue;
    lay.widths[j] = ctx.text.measure(lay.font, lay.labels[j]);
    if (lay.major[j]) placeLabel(lay, j, warp);
    else minors[m++] = j;
  }
  if (m) {
    // each minor's distance to the nearest drawn major: one sweep each way over the ticks in order
    nearestMajors(lay, near);
    // by priority (nearest a major, then shorter, then by position): an insertion sort, the minors in view are few
    for (let a = 1; a < m; a++) {
      const j = minors[a];
      let b = a - 1;
      while (b >= 0 && before(lay, near, j, minors[b])) {
        minors[b + 1] = minors[b];
        b--;
      }
      minors[b + 1] = j;
    }
    for (let k = 0; k < m; k++) placeLabel(lay, minors[k], warp);
  }
  // one note at the start of each unnumbered run, past any label reaching into it, only where the run holds it
  if (lay.nruns) {
    lay.noteWidth = ctx.text.measure(lay.font, lay.note);
    if (lay.noteX.length < lay.nruns) lay.noteX = new Float32Array(lay.nruns);
    for (let r = 0; r < lay.nruns; r++) {
      const x = (lay.noteX[r] = noteStart(Taken, lay.runs[2 * r], lay.runs[2 * r + 1], lay.noteWidth, TakenN));
      if (warp && !(placeOnRing(lay, lay.n + r, x + lay.noteWidth / 2, lay.noteWidth, warp) > 0))
        lay.noteX[r] = Number.NaN;
    }
  }
}

/** The labels drawn by a fit (start, end pairs), the minors in priority order, their distance to a major: scratch. */
let Taken = new Float64Array(128);
let TakenN = 0;
let Minors = new Int32Array(64);
let Near = new Float64Array(64);

/**
 * Each minor tick's distance to the nearest drawn major (`Infinity` with none), one sweep each way over the ticks in
 * order (the last major's index kept, never its x).
 */
function nearestMajors(lay: RulerLay, near: Float64Array): void {
  let last = -1;
  for (let j = 0; j < lay.n; j++) {
    if (lay.major[j] && lay.shown[j]) last = j;
    else near[j] = last >= 0 ? Math.abs(lay.x[j] - lay.x[last]) : Number.POSITIVE_INFINITY;
  }
  last = -1;
  for (let j = lay.n - 1; j >= 0; j--) {
    if (lay.major[j] && lay.shown[j]) last = j;
    else if (last >= 0) near[j] = Math.min(near[j], Math.abs(lay.x[j] - lay.x[last]));
  }
}

/** Whether minor `a` goes before minor `b`: nearer a drawn major, then shorter, then first. */
function before(lay: RulerLay, near: Float64Array, a: number, b: number): boolean {
  if (near[a] !== near[b]) return near[a] < near[b];
  if (lay.widths[a] !== lay.widths[b]) return lay.widths[a] < lay.widths[b];
  return a < b;
}

/** The gap a label keeps from those drawn (`fit`'s). */
const FitGap = new Float64Array(1);

/** Draws tick `j`'s label where it clears every label drawn (`Taken`) by the gap and stays within the data box. */
function placeLabel(lay: RulerLay, j: number, warp: PolarWarp | undefined): void {
  let gap = FitGap[0];
  let half = lay.widths[j] / 2;
  if (warp) {
    half = placeOnRing(lay, j, lay.x[j], lay.widths[j], warp);
    if (!(half > 0)) return;
    gap *= warp.r0 / Math.max(warp.r0 - lay.ringY[j], 1);
  }
  const a = lay.x[j] - half;
  const b = lay.x[j] + half;
  if (a < lay.box.x || b > lay.box.x + lay.box.width) return;
  for (let k = 0; k + 1 < TakenN; k += 2) if (!(b + gap <= Taken[k] || a >= Taken[k + 1] + gap)) return;
  Taken[TakenN++] = a;
  Taken[TakenN++] = b;
  lay.shown[j] = 1;
}

/**
 * A label of `width` over frame x on a ring: upright, so pushed out from the ticks' ends along its angle by its own box
 * (its half extent that way), its place kept in `ringX`, `ringY` at `j`. Returns the half of its extent along the ring,
 * in the frame's px; NaN where the ruler's ring is not deep enough for it (skipped, never over the ring outside).
 */
function placeOnRing(lay: RulerLay, j: number, x: number, width: number, warp: PolarWarp): number {
  const { box } = lay;
  const w = width / 2;
  const h = HalfFigure * lay.fontSize;
  const t = warp.angleAt(x);
  const sin = Math.sin(t);
  const cos = Math.cos(t);
  const out = w * Math.abs(sin) + h * Math.abs(cos);
  if (!(MajorHeight + LabelClear + 2 * out <= box.height + 0.5)) return Number.NaN;
  // its middle's radius, then its baseline below its middle, back in the frame
  const r = warp.r0 - (box.y + box.height - MajorHeight - LabelClear) + out;
  if (!(r > 0) || !warp.unmap(warp.cx + r * sin, warp.cy - r * cos + h)) return Number.NaN;
  lay.ringX[j] = warp.px;
  lay.ringY[j] = warp.py;
  return ((w * Math.abs(cos) + h * Math.abs(sin)) * warp.r0) / r;
}

/**
 * Where a note of `width` starts in the run `[x0, x1]`: its inset from the run's start, moved past every label
 * (`taken`: start, end pairs in any order, a reversed axis's descending) that reaches it, NaN where it then does not fit.
 */
export function noteStart(taken: ArrayLike<number>, x0: number, x1: number, width: number, n = taken.length): number {
  let x = x0 + NoteInset;
  // a move past one label may land on another: until none reaches it (each move passes a label for good)
  for (let moved = true; moved; ) {
    moved = false;
    for (let k = 0; k + 1 < n; k += 2)
      if (taken[k + 1] + NoteGap > x && taken[k] < x + width + NoteGap && taken[k] < x1) {
        x = taken[k + 1] + NoteGap;
        moved = true;
      }
  }
  return x + width <= x1 - NoteInset ? x : Number.NaN;
}

/** Ticks on the box's bottom edge (toward the data) and labels above them; the dashed line over an unnumbered run. */
function drawTicks(lay: RulerLay, out: PassWriter) {
  const { box } = lay;
  const px = 1 / lay.axis.dpr;
  const g = out.args;
  for (let r = 0; r < lay.nruns; r++) {
    LineArgs[0] = lay.runs[2 * r];
    LineArgs[1] = box.y + box.height - px / 2;
    LineArgs[2] = lay.runs[2 * r + 1];
    LineArgs[3] = LineArgs[1];
    g[4] = NoColor;
    g[5] = lay.tickColors[1];
    g[6] = px;
    g[7] = Dash;
    out.pathArgs(LineArgs, 2, false);
  }
  for (let j = 0; j < lay.n; j++) {
    const h = lay.major[j] ? MajorHeight : MinorHeight;
    g[0] = Math.round(lay.x[j] * lay.axis.dpr) / lay.axis.dpr - px / 2;
    g[1] = box.y + box.height - h;
    g[2] = px;
    g[3] = h;
    g[4] = lay.tickColors[lay.muted[j]];
    g[5] = NoColor;
    g[6] = 0;
    g[7] = 0;
    g[8] = 0;
    out.rectArgs();
  }
}

function drawLabels(lay: RulerLay, out: PassWriter, _emphasis: Emphasis | undefined) {
  const { box } = lay;
  const g = out.args;
  for (let j = 0; j < lay.n; j++) {
    if (!lay.shown[j]) continue;
    g[0] = lay.ring ? lay.ringX[j] : lay.x[j];
    g[1] = lay.ring ? lay.ringY[j] : rulerBaseline(box.y, box.height);
    g[2] = lay.widths[j];
    g[3] = Number.POSITIVE_INFINITY;
    g[4] = lay.inkColors[lay.muted[j]];
    out.textArgs(lay.labels[j], AnchorMiddle, lay.font);
  }
  for (let r = 0; r < lay.nruns; r++) {
    const x = lay.noteX[r];
    if (Number.isNaN(x)) continue;
    g[0] = lay.ring ? lay.ringX[lay.n + r] : x;
    g[1] = lay.ring ? lay.ringY[lay.n + r] : rulerBaseline(box.y, box.height);
    g[2] = lay.noteWidth;
    g[3] = Number.POSITIVE_INFINITY;
    g[4] = lay.inkColors[1];
    out.textArgs(lay.note, lay.ring ? AnchorMiddle : AnchorStart, lay.font);
  }
}

const RulerDraws = passDraws<RulerLay, Emphasis | undefined>({ data: drawTicks, labels: drawLabels });

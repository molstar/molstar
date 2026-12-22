/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

// Blocks in the tracks layout (_spec/render-tracks.md "Render", Blocks): a strip a block in view, each on its own system (its
// transform's), translated by nothing. `row` (the default): the blocks side by side along one axis, one viewport over
// them laid end to end, a gap between two (shrinking when zoomed out so positions keep three quarters of the width,
// the gaps in view sharing the rest, EC-102); `stack`: a block a row of the section's tracks, aligned at their first
// position, one zoom (EC-102, EC-115). Each block's label in a row above its tracks. Its lays are kept by the block
// and its first unit, so a pan keeps them. A one-position block is a chip: a fixed slot its label's width, never a
// position's share (zoom does not scale it), where it stands in a row, in a stack on one row the chips share.

import { blockSpan, piecesTotal, type ResolvedSection } from '@molstar/seq-core/view';
import { AxisTransform, type Viewport } from '../axis.js';
import { fontSize, type RenderConfig } from '../config.js';
import { Anchor, grown, NoColor, type PassName, type PassWriter } from '../draw-lists.js';
import type { LettersLay } from '../letters.js';
import { cutLabel, longestCut } from '../range-labels.js';
import { rulerBaseline } from '../ruler.js';
import { elide, type TextMetrics } from '../text.js';
import { wellCorners } from '../wells.js';
import type { SectionLayout } from '../tracks.js';
import { capScroll, headOf, hiddenAt, PlacePoint, StripPlacement } from './strips.js';
import type { NavContext, PlaceContext } from './types.js';

/** A section's block as the resolved view gives it. */
export type ResolvedBlock = NonNullable<ResolvedSection['blocks']>[number];

// the anchor a number read once: a draw reads no property of an imported object (_spec/render.md "Render", Draw lists)
const AnchorStart: number = Anchor.start;
const AnchorMiddle: number = Anchor.middle;
const AnchorEnd: number = Anchor.end;

/**
 * Fixed sizes (CSS px): the gap between two blocks in a row at most (a boundary that reads), the share of the width
 * the gaps in view may take (a quarter: positions keep three quarters, however many blocks), a chip's padding either
 * side of its label (the text chip's rule), the share of the width (or the circle) the chips may take at most (half:
 * the polymers keep the rest) and the least a chip shrinks to past it.
 */
export const BlockMetrics = { gap: 12, gapShare: 0.25, chipPad: 5, chipShare: 0.5, chipMin: 16 } as const;

/**
 * Whether a block is a chip: its form `whole` (a molecule's default: a ligand, an ion, a glycan, every position of it
 * in one slot), or one position.
 */
export function isChip(block: {
  readonly form?: string;
  readonly axis: { readonly ranges?: readonly number[] };
}): boolean {
  return !!block.axis.ranges && (block.form === 'whole' || piecesTotal(block.axis.ranges) === 1);
}

/** A block's display units: its positions times its `scale` (a chip one at any scale, `blockSpan`; 0 while pending). */
export function blockLength(block: ResolvedBlock): number {
  return blockSpan(block);
}

/**
 * A block's label as a row or a ring draws it (_spec/render-tracks.md "Render", Blocks): with the direction mark where it
 * reads right to left (`chr4 ←`, `axis.directionMark`) and its scale where it is not 1 (`chr17 ×10`).
 */
export function blockLabel(block: ResolvedBlock, config: RenderConfig): string {
  const l = labelParts(block, config.axis.directionMark !== 'none');
  return l.whole;
}

/** A block's label's parts, made once per resolved block and mark setting (a layout builds no string). */
interface LabelParts {
  readonly whole: string;
  /** What is never cut: the direction mark and the scale (` ←`, ` ×10`). */
  readonly suffix: string;
  /** Its first word with the suffix (`chr2 ←` of `chr2 inv ←`), '' for a name of one word. */
  readonly word: string;
  /** Its name less the section's shared prefix with the suffix (`11 ←`), for `shortOf`: made once. */
  short?: string;
  shortOf?: string;
}
const Labels = [new WeakMap<ResolvedBlock, LabelParts>(), new WeakMap<ResolvedBlock, LabelParts>()];

function labelParts(block: ResolvedBlock, marked: boolean): LabelParts {
  const kept = Labels[marked ? 1 : 0];
  let l = kept.get(block);
  if (l) return l;
  const mark = marked && block.axis.dir === -1 ? ' ←' : '';
  const scale = block.scale !== undefined && block.scale !== 1 ? ` ×${+block.scale.toPrecision(3)}` : '';
  const suffix = mark + scale;
  const name = block.label;
  const sp = name.indexOf(' ');
  l = { whole: suffix ? `${name}${suffix}` : name, suffix, word: sp > 0 ? `${name.slice(0, sp)}${suffix}` : '' };
  kept.set(block, l);
  return l;
}

const Prefixes = new WeakMap<readonly ResolvedBlock[], string>();

/**
 * The prefix a section's block names share (`chr` of `chr1`…`chrM`, `Pp` of `Pp01`…), letters only (never a digit of
 * a name: `chr1` and `chr12` share `chr`), and only where every name's tail is non-empty and the tails tell the names
 * apart; '' otherwise. Made once a block list.
 */
export function blockNamePrefix(blocks: readonly ResolvedBlock[]): string {
  const known = Prefixes.get(blocks);
  if (known !== undefined) return known;
  const names = [...new Set(blocks.map((b) => b.label))];
  let p = names.length > 1 ? names[0] : '';
  for (const n of names) while (p && !n.startsWith(p)) p = p.slice(0, -1);
  p = p.replace(/[^A-Za-z]+$/, '');
  if (
    p &&
    (names.some((n) => n.length <= p.length) || new Set(names.map((n) => n.slice(p.length))).size < names.length)
  )
    p = '';
  Prefixes.set(blocks, p);
  return p;
}

/** A block's short label: its name less `prefix`, its direction mark and scale kept (`11 ←`); '' without a prefix. */
export function shortBlockLabel(block: ResolvedBlock, config: RenderConfig, prefix: string): string {
  if (!prefix || !block.label.startsWith(prefix)) return '';
  const l = labelParts(block, config.axis.directionMark !== 'none');
  if (l.shortOf !== prefix) {
    l.shortOf = prefix;
    const tail = block.label.slice(prefix.length);
    const sp = tail.indexOf(' ');
    l.short = `${sp > 0 ? tail.slice(0, sp) : tail}${l.suffix}`;
  }
  return l.short!;
}

/**
 * A block's label in `w` px (_spec/render-tracks.md "Render", Blocks; the author, 2026-11-21: never a cut label): whole; else
 * its first word (`chr2 ←` of `chr2 inv ←`); else short, its name less the names' shared prefix (`11`, `X ←`); else
 * none here (the row's stride may still show it past its block: `thinLabels`). The direction mark and the scale are
 * kept whole after the name.
 */
export function fitBlockLabel(
  text: TextMetrics,
  config: RenderConfig,
  block: ResolvedBlock,
  w: number,
  prefix = '',
  font = config.labelFont,
): string {
  const l = labelParts(block, config.axis.directionMark !== 'none');
  if (text.measure(font, l.whole) <= w) return l.whole;
  if (l.word && text.measure(font, l.word) <= w) return l.word;
  const short = shortBlockLabel(block, config, prefix);
  return short && text.measure(font, short) <= w ? short : '';
}

/** The least px between a label shown by the stride and the next label. */
const StrideGap = 6;

/**
 * The labels a row's blocks are too narrow for, thinned by a regular stride (_spec/render-tracks.md "Render", Blocks; the
 * author, 2026-11-21): the smallest stride of block indices (1, 2, 4 …) whose labels (short, else whole) each have room
 * to the next label shown, a fitted one or another the stride picks, is shown past its block; the rest hidden. By block
 * index, so a pan never makes another block's label show. Never a cut label.
 */
function thinLabels(
  p: BlockPlacement,
  blocks: readonly ResolvedBlock[],
  text: TextMetrics,
  config: RenderConfig,
  prefix: string,
  inset = 0,
  font = config.labelFont,
): void {
  const strips = p.strips;
  const n = strips.n;
  let hidden = 0;
  for (let i = 0; i < n; i++) if (p.strideable[i] && !p.shown[i]) hidden++;
  if (!hidden) return;
  const end = p.row.x0 + p.row.width;
  const want = (i: number) => {
    const b = blocks[strips.block[i]];
    return shortBlockLabel(b, config, prefix) || blockLabel(b, config);
  };
  // each run of hidden labels between two shown (or the row's ends) by its own stride: a run of narrow chromosomes
  // thins, the wide ones around it keep theirs
  for (let a = 0; a < n; ) {
    if (!p.strideable[a] || p.shown[a]) {
      a++;
      continue;
    }
    let e = a;
    while (e + 1 < n && p.strideable[e + 1] && !p.shown[e + 1]) e++;
    const limit = e + 1 < n ? strips.axes[e + 1].x0 : end;
    // the stride from the run's first; its last pick may lack room at the run's end (the row's edge): hidden alone
    let last = -1;
    const nextAt = (i: number, k: number) => {
      for (let j = i + k; j <= e; j += k) if (j !== last) return strips.axes[j].x0;
      return limit;
    };
    // a label on the ruler's line starts `inset` into its block
    const room = (i: number, k: number) => nextAt(i, k) - strips.axes[i].x0 - inset;
    for (let k = 1; k <= 2 * (e - a + 1); k *= 2) {
      last = a + Math.floor((e - a) / k) * k;
      if (text.measure(font, want(last)) + StrideGap <= room(last, k)) last = -1;
      let fits = true;
      for (let i = a; i <= e && fits; i += k)
        if (i !== last) fits = text.measure(font, want(i)) + StrideGap <= room(i, k);
      if (!fits) continue;
      for (let i = a; i <= e; i += k) {
        if (i === last) continue;
        p.labelRoom[i] = room(i, k) - StrideGap;
        p.shown[i] = want(i);
      }
      break;
    }
    a = e + 1;
  }
}

/** A count as a run's label says it ("2,841 contigs"). */
export function runLabel(count: number): string {
  return `${count.toLocaleString('en-US')} ${count === 1 ? 'contig' : 'contigs'}`;
}

/** The closing run's label past `maxAssemblyBlocks` ("+96,312 sequences not shown"). */
export function moreLabel(count: number): string {
  return `+${count.toLocaleString('en-US')} ${count === 1 ? 'sequence' : 'sequences'} not shown`;
}

/** A row's blocks and its config: offsets, lengths (scaled), groups, the gap share, the run and group rules. */
export function rowBlocks(row: BlockRow, blocks: readonly ResolvedBlock[], config: RenderConfig): void {
  row.reset(blocks.length);
  row.gapShare = config.blocks.gapShare;
  row.groupGap = config.blocks.groupGap;
  row.runPx = config.blocks.runPx;
  for (let b = 0; b < blocks.length; b++) {
    row.offset[b] = blocks[b].offset ?? 0;
    row.len[b] = blockLength(blocks[b]);
    row.group[b] = blocks[b].group ?? -1;
  }
}

/** A chip's width, CSS px: its label (its `×N` too) in the label font, `chipPad` either side; zoom never scales it. */
export function chipWidth(text: TextMetrics, config: RenderConfig, label: string): number {
  return text.measure(config.labelFont, label) + 2 * BlockMetrics.chipPad;
}

/**
 * Each block's chip slot (px; 0 for a block that is no chip) within `room` px: its `chipWidth`, all of them shrunk
 * together when they would take more than `chipShare` of the room, never below `chipMin` (their labels then elided).
 */
export function chipSlots(
  text: TextMetrics,
  config: RenderConfig,
  blocks: readonly ResolvedBlock[],
  room: number,
  out: Float64Array,
): Float64Array {
  const slots = grown(out, blocks.length);
  let sum = 0;
  for (let b = 0; b < blocks.length; b++) {
    slots[b] = isChip(blocks[b]) ? chipWidth(text, config, blocks[b].label) : 0;
    sum += slots[b];
  }
  const cap = BlockMetrics.chipShare * room;
  if (sum <= cap) return slots;
  // past the cap: each shrunk by one factor, never below the least (itself less when even the least of them all
  // would pass the cap): the factor whose slots sum to the cap, by bisection
  let n = 0;
  for (let b = 0; b < blocks.length; b++) if (slots[b] > 0) n++;
  const least = Math.min(BlockMetrics.chipMin, cap / n);
  let lo = 0;
  let hi = 1;
  for (let it = 0; it < 40; it++) {
    const k = (lo + hi) / 2;
    let s = 0;
    for (let b = 0; b < blocks.length; b++) if (slots[b] > 0) s += Math.max(least, slots[b] * k);
    if (s > cap) hi = k;
    else lo = k;
  }
  for (let b = 0; b < blocks.length; b++) if (slots[b] > 0) slots[b] = Math.max(least, slots[b] * lo);
  return slots;
}

/**
 * A chip's label as its pill shows it in a slot of `slot` px (less its padding), by the one rule of a label inside a mark
 * (`labelsInside`'s, _spec/render-layout.md "Render", Section layouts): whole; else cut with an ellipsis keeping at least
 * `labels.minChars` letters (a label of so many or fewer only whole); else none, the pill without text (its label in
 * the label row and its card).
 */
export function chipText(text: TextMetrics, config: RenderConfig, label: string, slot: number): string {
  return fitLabel(text, config, label, slot - 2 * BlockMetrics.chipPad);
}

/** A label in `w` px by the rule of a label inside a mark: whole, cut keeping `labels.minChars` letters, or ''. */
function fitLabel(text: TextMetrics, config: RenderConfig, label: string, w: number): string {
  // a chip's slot is its label's width and its pads: the sum taken apart again may fall a rounding short of it
  if (text.measure(config.labelFont, label) <= w + 1e-3) return label;
  const minChars = config.labels.minChars;
  if (label.length <= minChars) return '';
  const cut = longestCut(text, config.labelFont, label, w, Math.max(1, minChars));
  return cut ? cutLabel(label, cut) : '';
}

/**
 * A row's arithmetic (_spec/render-tracks.md "Render", Blocks): its blocks' offsets, lengths and chip slots over a data box,
 * placed for any window (`lay`): the frame's strips, a pan's and a zoom's inverse. Continuous in the window: a chip
 * partly in view takes px by the part of it in view, a gap by its boundary's distance to the nearer edge (none at the
 * edge, whole a gap in), so a pan moves nothing by a jump.
 */
export class BlockRow {
  n = 0;
  offset = new Float64Array(4);
  len = new Float64Array(4);
  /** A chip's px a unit (its slot over its positions: one but for a `whole` chip of several), 0 for no chip. */
  chip = new Float64Array(4);
  /** Each block's group (an assembly of several, EC-210), −1 for none: a wider gap between two groups. */
  group = new Int32Array(4);
  x0 = 0;
  width = 0;
  /** The share of the width the gaps in view take at most, and a group gap in block gaps (`RenderConfig.blocks`). */
  gapShare: number = BlockMetrics.gapShare;
  groupGap = 3;
  /** Below this many px a block is in a run (0: never, `RenderConfig.blocks.runPx`). */
  runPx = 0;
  /** From `lay`: each block's units in view `[vs, ve)` (none when `ve <= vs`), its x and width, its gap's share. */
  vs = new Float64Array(4);
  ve = new Float64Array(4);
  x = new Float64Array(4);
  w = new Float64Array(4);
  f = new Float64Array(4);
  /**
   * Each block's run: the index of its run's first block, −1 when in none (_spec/render-tracks.md "Render", Blocks: two or more
   * consecutive blocks each narrower than `runPx` at the zoom, no gaps inside). Recomputed on a zoom, never on a pan.
   */
  run = new Int32Array(4);
  /** The zoom the runs were found at (px a unit of the window), NaN before. */
  private runScale = Number.NaN;
  /** From `lay`: px a position of the blocks that are no chips, the window. */
  scale = 0;
  u0 = 0;
  u1 = 0;

  reset(n: number): void {
    this.n = n;
    this.offset = grown(this.offset, n);
    this.len = grown(this.len, n);
    this.group = grown(this.group, n);
    this.vs = grown(this.vs, n);
    this.ve = grown(this.ve, n);
    this.x = grown(this.x, n);
    this.w = grown(this.w, n);
    this.f = grown(this.f, n);
    this.run = grown(this.run, n);
    this.group.fill(-1, 0, n);
    this.runScale = Number.NaN;
  }

  /**
   * The runs at a zoom (px a unit, the window's width over its span: the same on a pan): two or more consecutive
   * blocks, no chips, each under `runPx` (a prefix walk over the blocks, O(blocks)).
   */
  private runs(zoom: number): void {
    if (zoom === this.runScale) return;
    this.runScale = zoom;
    const n = this.n;
    const small = this.runPx;
    const tiny = (b: number) => small > 0 && this.chip[b] === 0 && this.len[b] * zoom < small;
    let b = 0;
    while (b < n) {
      if (!tiny(b)) {
        this.run[b++] = -1;
        continue;
      }
      let e = b + 1;
      while (e < n && tiny(e) && this.group[e] === this.group[b]) e++;
      // a run is two or more: a lone small block keeps its gaps
      const v = e - b > 1 ? b : -1;
      for (let k = b; k < e; k++) this.run[k] = v;
      b = e;
    }
  }

  /** Places the blocks for window `[u0, u1)`: into `vs`, `ve`, `x`, `w`, `scale`. */
  lay(u0: number, u1: number): void {
    this.u0 = u0;
    this.u1 = u1;
    const width = this.width;
    const span = Math.max(u1 - u0, 1e-9);
    this.runs(width / span);
    let chipPx = 0;
    let chipU = 0;
    for (let b = 0; b < this.n; b++) {
      const o = this.offset[b];
      const vs = Math.max(u0, o);
      const ve = Math.min(u1, o + this.len[b]);
      this.vs[b] = vs;
      this.ve[b] = ve;
      if (this.chip[b] > 0 && ve > vs) {
        chipPx += this.chip[b] * (ve - vs);
        chipU += ve - vs;
      }
    }
    // a gap by its boundary's distance to the nearer edge at the chips' provisional scale: whole 12 px in; none inside
    // a run; a group's boundary `groupGap` gaps, taken first, fixed
    const prov = Math.max(width - chipPx, 1e-9) / Math.max(span - chipU, 1e-9);
    const groupPx = this.groupGap * BlockMetrics.gap;
    let inner = 0;
    let fixed = 0;
    let cu = 0;
    let cp = 0;
    for (let b = 0; b < this.n; b++) {
      const o = this.offset[b];
      let f = 0;
      if (b > 0 && o > u0 && o < u1 && !(this.run[b] >= 0 && this.run[b] === this.run[b - 1])) {
        const left = (o - u0 - cu) * prov + cp;
        f = Math.min(1, Math.max(0, Math.min(left, width - left) / BlockMetrics.gap));
      }
      // a group boundary: a negative share marks it (its px fixed)
      if (f > 0 && this.group[b] !== this.group[b - 1]) {
        fixed += f * groupPx;
        f = -f;
      } else inner += f;
      this.f[b] = f;
      if (this.chip[b] > 0 && this.ve[b] > this.vs[b]) {
        cu += this.ve[b] - this.vs[b];
        cp += this.chip[b] * (this.ve[b] - this.vs[b]);
      }
    }
    // the groups' gaps first, together within `gapShare` of the width (as a ring's); the rest share what is left of
    // it, at most 12 px each
    const room = this.gapShare * width;
    const groupScale = fixed > room ? room / fixed : 1;
    fixed *= groupScale;
    const groupGap = groupPx * groupScale;
    const gap = Math.min(BlockMetrics.gap, Math.max(0, room - fixed) / Math.max(1, inner));
    const scale = Math.max(width - inner * gap - fixed - chipPx, 1e-9) / Math.max(span - chipU, 1e-9);
    this.scale = scale;
    let gaps = 0;
    let chipsU = 0;
    let chipsPx = 0;
    for (let b = 0; b < this.n; b++) {
      const f = this.f[b];
      gaps += f < 0 ? -f * groupGap : f * gap;
      const vs = this.vs[b];
      const ve = this.ve[b];
      this.x[b] = this.x0 + (vs - u0 - chipsU) * scale + gaps + chipsPx;
      const chip = this.chip[b] > 0;
      this.w[b] = ve > vs ? (chip ? this.chip[b] * (ve - vs) : (ve - vs) * scale) : 0;
      if (chip && ve > vs) {
        chipsU += ve - vs;
        chipsPx += this.w[b];
      }
    }
  }

  /**
   * Each block in view's edges on the device grid (`dpr`), as laid (a chip's kept): a block's cells, its clip and the columns of another
   * row over the same window (a grid's under a tracks section's) then meet on whole device pixels. A block may be left
   * none wide (its strip is then not placed).
   */
  snap(dpr: number): void {
    const d = dpr > 0 ? dpr : 1;
    for (let b = 0; b < this.n; b++) {
      // a chip keeps its slot (its label's width) and its place
      if (this.ve[b] <= this.vs[b] || this.chip[b] > 0) continue;
      const a = Math.round(this.x[b] * d) / d;
      const e = Math.round((this.x[b] + this.w[b]) * d) / d;
      this.x[b] = a;
      this.w[b] = Math.max(0, e - a);
    }
  }

  /** The x of section unit `u` as last laid (past the window: on at the polymers' scale). */
  xOf(u: number): number {
    if (u < this.u0) return this.x0 - (this.u0 - u) * this.scale;
    if (u > this.u1) return this.x0 + this.width + (u - this.u1) * this.scale;
    for (let b = 0; b < this.n; b++) {
      const vs = this.vs[b];
      const ve = this.ve[b];
      // the window's end is the last block's in view (a block before it read past its own end: x past the row)
      if (ve <= vs || u < vs || (u >= ve && ve < this.u1)) continue;
      // the block's own px per unit as laid: its edges snapped to the device grid move them off the row's scale
      return this.x[b] + ((u - vs) * this.w[b]) / (ve - vs);
    }
    return this.x0 + this.width;
  }

  /**
   * `xOf(u)` written into `out[k]` (a hot loop's: a number returned from a call not inlined is boxed, a typed array's
   * slot never is).
   */
  xInto(u: number, out: Float64Array, k: number): void {
    // `xOf`'s arithmetic inline (a call returning a number would box it where the compiler does not inline it)
    if (u < this.u0) {
      out[k] = this.x0 - (this.u0 - u) * this.scale;
      return;
    }
    if (u > this.u1) {
      out[k] = this.x0 + this.width + (u - this.u1) * this.scale;
      return;
    }
    for (let b = 0; b < this.n; b++) {
      const vs = this.vs[b];
      const ve = this.ve[b];
      if (ve <= vs || u < vs || (u >= ve && ve < this.u1)) continue;
      out[k] = this.x[b] + ((u - vs) * this.w[b]) / (ve - vs);
      return;
    }
    out[k] = this.x0 + this.width;
  }

  /** The section unit at x as last laid (in a gap: the next block's first). */
  unitAt(x: number): number {
    for (let b = 0; b < this.n; b++) {
      if (this.ve[b] <= this.vs[b]) continue;
      if (x < this.x[b]) return this.vs[b];
      if (x < this.x[b] + this.w[b]) return this.vs[b] + ((x - this.x[b]) * (this.ve[b] - this.vs[b])) / this.w[b];
    }
    return this.u1;
  }

  /** The block under x as last laid, a block in a run too (strip or none), or −1 in a gap or outside. */
  blockAt(x: number): number {
    for (let b = 0; b < this.n; b++) {
      if (this.ve[b] <= this.vs[b]) continue;
      if (x < this.x[b]) return -1;
      if (x < this.x[b] + this.w[b]) return b;
    }
    return -1;
  }

  /** The px from x to the next block's first when x is in a gap as last laid (0 on a block). */
  gapAfter(x: number): number {
    for (let b = 0; b < this.n; b++) {
      if (this.ve[b] <= this.vs[b]) continue;
      if (x < this.x[b]) return this.x[b] - x;
      if (x < this.x[b] + this.w[b]) return 0;
    }
    return 0;
  }

  /** The window's start, `w` units wide, that puts unit `u` at `x`: a bisection (x of `u` falls as the start grows). */
  startFor(w: number, u: number, x: number): number {
    let lo = u - w;
    let hi = u;
    for (let k = 0; k < 52 && hi - lo > 1e-9; k++) {
      const mid = (lo + hi) / 2;
      this.lay(mid, mid + w);
      if (this.xOf(u) > x) lo = mid;
      else hi = mid;
    }
    return (lo + hi) / 2;
  }
}

/** A section of blocks placed: its strips by x (a row) or by y (a stack), each strip's units its block's. */
export class BlockPlacement extends StripPlacement {
  stacked = false;
  /** The label row above each block's tracks: its height and the labels' baseline in it. */
  labelRow = 0;
  /**
   * The labels on the first track's ruler line instead (`blocks.labels: ruler`, a row whose first track is a ruler):
   * that band's top, NaN otherwise; each label's x span (`[start, end, …]`), what the ruler's numbers clear.
   */
  rulerLabelY = Number.NaN;
  rulerLabelH = 0;
  /** The px a name on the ruler's line keeps from its block's start: clear of the ruler well's corner (`rulerInset`). */
  rulerInset = 0;
  /** The label font's size as the layout read it (a draw parses no font). */
  labelSize = 0;
  rulerLabels = new Float64Array(8);
  rulerLabelN = 0;
  /** Each strip's block's label (and the block's first unit: `strips.first`). */
  labels: string[] = [];
  /** Each strip's label as drawn: elided to its strip's width ('' when nothing fits: dropped); a chip's in its slot. */
  shown: string[] = [];
  /** Each strip's label's room (px from its x: its block's width, or to the next label shown when the stride shows it). */
  labelRoom = new Float64Array(4);
  /** On the ruler's line: a chip's label's px from its slot's start (it stands in the middle), by strip. */
  chipInset = new Float64Array(4);
  /** Whether a strip's label may be shown past its block by the stride (1: not a chip's, not in a run). */
  strideable = new Uint8Array(4);
  /** A stack's bands left out of a block's row (`blocks * bands`, 1: out), and those every chip leaves out. */
  gone = new Uint8Array(0);
  chipGone = new Uint8Array(0);
  /** A row's arithmetic (pan and zoom through its inverse). */
  readonly row = new BlockRow();
  private slots: Float64Array = new Float64Array(4);
  /** The tracks' top and bottom on the page (below the label row): where a run's band is drawn. */
  tracksTop = 0;
  tracksBottom = 0;
  /**
   * The runs in view as laid: each its first and last block, its x and width, its label as drawn ('' when it has no
   * room); kept frame to frame.
   */
  runN = 0;
  runFirst = new Int32Array(4);
  runLast = new Int32Array(4);
  runX = new Float64Array(4);
  runW = new Float64Array(4);
  runText: string[] = [];
  /** The row under the tracks for group brackets and the closing run (0 when none), and what it draws. */
  footRow = 0;
  groupN = 0;
  groupX = new Float64Array(4);
  groupW = new Float64Array(4);
  groupText: string[] = [];
  moreText = '';

  /**
   * The block under a page point inside a run, and the run's count (_spec/render-tracks.md "Render", Blocks: its hover names
   * the block, "one of 2,841"): into `out` (`[block, count]`), false when the point is in no run.
   */
  runAt(x: number, out: Int32Array | number[]): boolean {
    if (this.stacked) return false;
    for (let r = 0; r < this.runN; r++) {
      if (x < this.runX[r] || x >= this.runX[r] + this.runW[r]) continue;
      const b = this.row.blockAt(x);
      out[0] = b >= 0 ? b : this.runFirst[r];
      out[1] = this.runLast[r] - this.runFirst[r] + 1;
      return true;
    }
    return false;
  }

  /** Whether strip `i` starts its row (a stack's chips share one): its row's fill and track labels drawn once. */
  rowStart(i: number): boolean {
    const s = this.strips;
    return i === 0 || s.top[i] !== s.top[i - 1];
  }

  /** The strip at a page point: by x in a row, by its rows' extent in a stack (the chips' row by x too); −1 when none. */
  private stripOf(x: number, y: number): number {
    const s = this.strips;
    if (!this.stacked) return s.atX(x);
    let row = -1;
    for (let i = 0; i < s.n; i++) {
      if (y < s.top[i] || y >= s.top[i] + s.height[i]) continue;
      if (!s.chip[i]) return i;
      if (x >= s.axes[i].x0 && x < s.axes[i].x0 + s.axes[i].width) return i;
      if (row < 0) row = i;
    }
    return row;
  }

  override at(p: ArrayLike<number>, out: PlacePoint): boolean {
    const x = p[0];
    const y = p[1];
    const b = this.box;
    out.strip = -1;
    out.band = -1;
    out.kind = 'empty';
    out.offset = -1;
    if (y < b.y || y >= b.y + b.height) return false;
    const s = this.strips;
    const i = this.stripOf(x, y);
    const first = s.n ? s.axes[0].x0 : 0;
    if (i < 0) {
      out.kind = x < first ? 'gutter' : 'gap';
      return true;
    }
    const a = s.axes[i];
    out.strip = i;
    out.x = x;
    out.y = y;
    for (let j = 0; j < s.bands; j++) {
      const k = i * s.bands + j;
      // a scrolled band outside the scrolled area is hidden there (_spec/render-layout.md "Render", Section scroll)
      if (this.clip && j >= this.fixed && hiddenAt(this, y)) continue;
      if (s.bandH[k] > 0 && y >= s.bandY[k] && y < s.bandY[k] + s.bandH[k]) {
        out.band = j;
        break;
      }
    }
    if (x < a.x0) out.kind = 'gutter';
    else if (x >= a.x0 + a.width) out.kind = this.stacked ? 'gap' : 'gutter';
    else if (out.band < 0) out.kind = 'gap';
    else {
      out.kind = 'data';
      out.offset = s.first[i] + a.unitAt(x) * s.scale[i];
    }
    return true;
  }

  override offsetAt(x: number, y: number): number {
    const s = this.strips;
    if (!s.n) return -1;
    let i = this.stripOf(x, y);
    if (i < 0 && !this.stacked) i = s.nearestX(x);
    else if (i < 0) {
      // a stack's nearest row by y
      let best = Infinity;
      for (let k = 0; k < s.n; k++) {
        const d = Math.min(Math.abs(y - s.top[k]), Math.abs(y - s.top[k] - s.height[k]));
        if (d < best) [best, i] = [d, k];
      }
    }
    return s.offsetIn(i, x);
  }

  override place(offset: number, out: PlacePoint): boolean {
    return this.strips.placeAcross(offset, out);
  }

  /** The row's chip slots for the section's blocks (kept: a placement a frame). */
  slotsFor(ctx: PlaceContext, blocks: readonly ResolvedBlock[], room: number): Float64Array {
    this.slots = chipSlots(ctx.text, ctx.config, blocks, room, this.slots);
    return this.slots;
  }
}

/**
 * A pan of a row through its inverse (_spec/render-tracks.md "Render", Blocks): the unit `dx` px right of a reference point
 * comes to it (the window's middle less half the move, both in view), so what is under the pointer moves with it over
 * chips and gaps; undefined past a box's width (the caller pans linearly). With the pointer's px `x` (from the axis's
 * left) the reference is the pointer, within the box the move keeps in view: the content under it follows it, not the
 * window's middle.
 */
export function rowPan(row: BlockRow, v: Viewport, dx: number, x?: number): Viewport | undefined {
  if (!(Math.abs(dx) < row.width) || !dx) return undefined;
  const w = v.end - v.start;
  row.lay(v.start, v.end);
  let ref = row.x0 + row.width / 2 - dx / 2;
  if (x !== undefined && Number.isFinite(x)) {
    const lo = row.x0 + Math.max(0, -dx);
    const hi = row.x0 + row.width - Math.max(0, dx);
    ref = Math.min(Math.max(row.x0 + x, lo), Math.max(lo, hi));
  }
  // a point in a gap has no unit of its own: both points moved on to the next block's first px
  ref += row.gapAfter(ref + dx);
  const u = row.unitAt(ref + dx);
  const start = row.startFor(w, u, ref);
  return { ...v, start, end: start + w };
}

/** A zoom of a row about unit `at`, its px kept where it is (chips entering or leaving the view move it not). */
export function rowZoom(row: BlockRow, c: NavContext, v: Viewport, factor: number, at: number): Viewport {
  row.lay(v.start, v.end);
  const x = row.xOf(at);
  const total = c.total;
  const w = Math.min(Math.max((v.end - v.start) / factor, Math.min(c.width / c.maxScale, total)), total);
  const start = row.startFor(w, at, x);
  return { ...v, start, end: start + w };
}

/** Whether a track's layers draw a ruler (a shown one). */
function drawsRuler(layers: ResolvedSection['tracks'][number]['layers']): boolean {
  for (const l of layers) if (l.type === 'ruler' && l.placed && l.params.hidden !== true) return true;
  return false;
}

/** The least px a label on the ruler's line keeps from its block's start (a square well). */
const RulerLabelInset = 2;

/**
 * The px a name on the ruler's line keeps from its block's start: clear of the ruler well's rounded corner (the squircle
 * rule over the well's height), as a letter sits inside its cell; at least `RulerLabelInset`. One value from the well's
 * shape, so the name never sits on the well's edge (the author, 2026-12-01: "why is the A so close to the edge").
 */
export function rulerInset(config: RenderConfig, wellHeight: number): number {
  if (config.trackShape !== 'squircle' || wellHeight < config.squircleMin) return RulerLabelInset;
  return Math.max(RulerLabelInset, Math.min(wellHeight * config.squircleRatio, config.squircleMax, wellHeight / 2));
}
/**
 * A block's name on the ruler's line: the ruler's figures' size, bold (the author, 2026-12-01: "smaller and bold"), so
 * the name and the numbers read as one line, the name the stronger.
 */
export const RulerNameFont = 'bold 10px sans';

/**
 * The labels on the first track's ruler line (`blocks.labels: ruler`): that band's top and each shown label's x span,
 * which the ruler's numbers clear (layer `ruler`, `fit`). A chip's is in its letters' pill where its slot holds it
 * (`pilled`: letters are drawn), else on the line in the middle of its slot, over its one tick, no number under it.
 */
function rulerLabelSpans(p: BlockPlacement, ctx: PlaceContext, blocks: readonly ResolvedBlock[]): void {
  const { text, config } = ctx;
  const strips = p.strips;
  const pilled = ctx.bands.some(
    (t, j) => ctx.heights[j] > 0 && t.layers.some((l) => l.type === 'letters' && l.placed && l.params.hidden !== true),
  );
  if (p.rulerLabels.length < 2 * strips.n) p.rulerLabels = new Float64Array(2 * strips.n);
  p.chipInset = grown(p.chipInset, strips.n);
  p.chipInset.fill(0, 0, strips.n);
  let n = 0;
  for (let i = 0; i < strips.n; i++) {
    const label = p.shown[i];
    if (!label) continue;
    const a = strips.axes[i];
    const w = text.measure(RulerNameFont, label);
    let x = a.x0 + p.rulerInset;
    if (strips.chip[i]) {
      const block = blocks[strips.block[i]];
      if (pilled && chipText(text, config, block.label, a.scale * blockLength(block))) continue;
      x = a.x0 + Math.max(0, (a.width - w) / 2);
      p.chipInset[i] = x - a.x0;
    }
    p.rulerLabels[2 * n] = x;
    p.rulerLabels[2 * n + 1] = x + w;
    n++;
  }
  p.rulerLabelN = n;
}

/** Places a section's blocks in a row or a stack over the section's window (`ctx.axis`'s). */
export function placeBlocks(
  section: ResolvedSection,
  ctx: PlaceContext,
  prev?: BlockPlacement,
  scrollTop?: number,
): BlockPlacement {
  const p = prev ?? new BlockPlacement();
  const blocks = section.blocks!;
  const { config, axis } = ctx;
  const strips = p.strips;
  const nb = ctx.bands.length;
  strips.reset(nb);
  p.labels.length = 0;
  p.shown.length = 0;
  p.stacked = section.params.arrange === 'stack';
  // `labels: none` (a navigator's zoom strip, whose context names its blocks): no label row; on the ruler's line (a
  // row whose first track draws a ruler, `blocks.labels: ruler`): none either, the labels drawn on that line
  const named = section.params.labels !== 'none';
  const onRuler = named && !p.stacked && config.blocks.labels === 'ruler' && nb > 0 && drawsRuler(ctx.bands[0].layers);
  p.labelSize = fontSize(config.labelFont);
  p.labelRow = named && !onRuler ? p.labelSize + 4 : 0;
  p.rulerLabelN = 0;
  const top = ctx.box.y;
  // the ruler band's top and height (its row's first band, below no label row): where the labels and the runs' are
  p.rulerLabelY = onRuler ? top + (ctx.pads ? ctx.pads[0] : 0) : Number.NaN;
  p.rulerLabelH = onRuler ? ctx.heights[0] : 0;
  p.rulerInset = onRuler
    ? rulerInset(config, ctx.heights[0] + (ctx.pads ? ctx.pads[0] + ctx.pads[1] : 0))
    : RulerLabelInset;
  const u0 = axis.u0;
  const u1 = axis.u1;
  const x0 = axis.x0;
  const width = axis.width;
  // the chips' slots: at most half the width together
  const slots = p.slotsFor(ctx, blocks, width);
  // the names' shared prefix (`chr`): a narrow block's label drops it (`11`, `X`)
  const prefix = blockNamePrefix(blocks);
  p.labelRoom = grown(p.labelRoom, blocks.length + 1);
  p.strideable = grown(p.strideable, blocks.length + 1);
  const row = p.row;
  rowBlocks(row, blocks, config);
  // a stack has no runs: every block its own row
  if (p.stacked) row.runPx = 0;
  row.x0 = x0;
  row.width = width;
  row.chip = grown(row.chip, blocks.length);
  // a chip's slot shared by its positions (a `whole` chip of several: each a part of its one slot)
  for (let b = 0; b < blocks.length; b++) row.chip[b] = slots[b] > 0 ? slots[b] / Math.max(1, row.len[b]) : 0;
  // a row's gaps and chips take their px from the width (the row's x is not linear over them, EC-102)
  // the blocks' edges on the device grid, as a grid's under them (its columns align with these)
  if (!p.stacked) {
    row.lay(u0, u1);
    row.snap(ctx.dpr);
  }
  // a stack: no gaps, one scale
  const scale = Math.max(width, 1e-9) / (u1 - u0);
  // the rows' height: the label row, then the tracks
  let rows = p.labelRow;
  const pads = ctx.pads;
  for (let j = 0; j < nb; j++)
    rows += (j ? config.trackGap : 0) + ctx.heights[j] + (pads ? pads[2 * j] + pads[2 * j + 1] : 0);
  let y = top;
  // a stack's bands with no item for a block are left out of its row (`blocks.emptyTracks`, the first block's too: a
  // track's label and well sit in the first row that keeps it), a track with any layer of no known content kept; the
  // chips share a row, left out of it where every chip is empty
  // (kept in the placement, grown and cleared: only a stack asks)
  let gone = p.gone;
  if (p.stacked) {
    p.gone = gone = grown(gone, blocks.length * nb);
    gone.fill(0, 0, blocks.length * nb);
  }
  if (p.stacked && nb > 0 && config.blocks.emptyTracks === 'collapse' && ctx.bandEmpty) {
    p.chipGone = grown(p.chipGone, nb);
    const chips = p.chipGone;
    chips.fill(1, 0, nb);
    let anyChip = false;
    for (let b = 0; b < blocks.length; b++) {
      if (!blocks[b].axis.ranges) continue;
      if (slots[b] > 0) {
        anyChip = true;
        for (let j = 0; j < nb; j++) if (!ctx.bandEmpty(b, j)) chips[j] = 0;
      } else for (let j = 0; j < nb; j++) gone[b * nb + j] = ctx.bandEmpty(b, j) ? 1 : 0;
    }
    if (anyChip)
      for (let b = 0; b < blocks.length; b++)
        if (slots[b] > 0) for (let j = 0; j < nb; j++) gone[b * nb + j] = chips[j];
  }
  // a stack: the other blocks a row each, then the chips' one row, side by side from the first position's x
  let stackRows = 0;
  let chipRow = -1;
  let chipX = x0;
  let rowH = rows;
  let chipRowH = rows;
  for (let round = 0; round < (p.stacked ? 2 : 1); round++)
    for (let b = 0; b < blocks.length; b++) {
      const block = blocks[b];
      const chip = slots[b] > 0;
      const sc = block.scale ?? 1;
      if (p.stacked && chip !== (round === 1)) continue;
      let rowTop = y;
      if (p.stacked && (!chip || chipRow < 0)) {
        if (stackRows++) y += config.sectionGap;
        rowTop = y;
        // the label row, then the bands kept with a gap between
        rowH = p.labelRow;
        let kept = 0;
        for (let j = 0; j < nb; j++) {
          if (gone[b * nb + j]) continue;
          rowH += (kept++ ? config.trackGap : 0) + ctx.heights[j] + (pads ? pads[2 * j] + pads[2 * j + 1] : 0);
        }
        y += rowH;
        if (chip) {
          chipRow = rowTop;
          chipRowH = rowH;
        }
      } else if (p.stacked) rowTop = chipRow;
      if (!block.axis.ranges) continue;
      const o = p.stacked ? 0 : row.offset[b];
      let a: AxisTransform;
      if (p.stacked && chip) {
        // a stack's chips are on their row whatever the window, each its slot over its one position
        a = AxisTransform.on(block.axis, block.axis.ranges, chipX, slots[b], ctx.dpr, { start: 0, end: row.len[b] });
        chipX += slots[b] + BlockMetrics.gap;
      } else if (p.stacked) {
        const vs = Math.max(u0, 0);
        const ve = Math.min(u1, row.len[b]);
        if (ve <= vs) continue;
        a = AxisTransform.on(block.axis, block.axis.ranges, x0 + (vs - u0) * scale, (ve - vs) * scale, ctx.dpr, {
          start: vs / sc,
          end: ve / sc,
        });
      } else {
        const vs = row.vs[b];
        const ve = row.ve[b];
        // in view but none wide once snapped: no strip (nothing of it is drawn or hit)
        if (ve <= vs || row.w[b] <= 0) continue;
        // inside a run a block is read and drawn while at least `readPx` device px wide (the joint rule): under it,
        // its stretch of the run shows the run's band alone
        if (row.run[b] >= 0 && row.w[b] * ctx.dpr < config.blocks.readPx) continue;
        // a chip partly in view takes px by the part of it in view (a pan moves it continuously); a block's
        // transform over its positions, its units those times its scale
        const k = chip ? 1 : sc;
        a = AxisTransform.on(block.axis, block.axis.ranges, row.x[b], row.w[b], ctx.dpr, {
          start: (vs - o) / k,
          end: (ve - o) / k,
        });
      }
      const i = strips.add(a, b, 0, 0, o);
      if (chip) strips.chip[i] = 1;
      else strips.scale[i] = sc;
      const label = blockLabel(block, config);
      p.labels[i] = label;
      // a label whole, its first word or short (its name less the names' shared prefix) where it fits its block, else
      // the stride's below (never cut); a chip's by the pill's rule (whole, or cut keeping `labels.minChars` letters, or
      // none); a block in a run has none (the run's)
      const inRun = !p.stacked && row.run[b] >= 0;
      p.shown[i] = chip
        ? fitLabel(ctx.text, config, label, Math.min(a.width, slots[b]))
        : inRun
          ? ''
          : onRuler
            ? fitBlockLabel(ctx.text, config, block, a.width - p.rulerInset, prefix, RulerNameFont)
            : fitBlockLabel(ctx.text, config, block, a.width, prefix);
      p.labelRoom[i] = a.width;
      p.strideable[i] = chip || inRun || p.stacked ? 0 : 1;
      strips.top[i] = rowTop;
      strips.height[i] = p.stacked && !chip ? rowH : p.stacked ? chipRowH : rows;
      let by = rowTop + p.labelRow;
      let kept = 0;
      for (let j = 0; j < nb; j++) {
        if (gone[b * nb + j]) {
          // left out: no height, drawn and hit nowhere
          strips.bandY[i * nb + j] = by;
          continue;
        }
        if (kept++) by += config.trackGap;
        // a band inside its well (_spec/render-tracks.md "Render", Tracks layout)
        const pt = pads ? pads[2 * j] : 0;
        const pb = pads ? pads[2 * j + 1] : 0;
        strips.padT[i * nb + j] = pt;
        strips.padB[i * nb + j] = pb;
        strips.bandY[i * nb + j] = by + pt;
        strips.bandH[i * nb + j] = ctx.heights[j];
        by += pt + ctx.heights[j] + pb;
      }
    }
  if (!p.stacked && (p.labelRow || onRuler))
    thinLabels(
      p,
      blocks,
      ctx.text,
      config,
      prefix,
      onRuler ? p.rulerInset : 0,
      onRuler ? RulerNameFont : config.labelFont,
    );
  if (onRuler && strips.n) rulerLabelSpans(p, ctx, blocks);
  // past its cap its tracks scroll (_spec/render-layout.md "Render", Section scroll): a row's below its label row and ruler,
  // its foot kept below the box; a stack's rows whole
  const fixed = p.stacked ? 0 : headOf(ctx.bands, ctx.heights);
  let head = p.stacked ? top : top + p.labelRow;
  if (fixed > 0 && strips.n) head = strips.bandY[fixed - 1] + strips.bandH[fixed - 1] + strips.padB[fixed - 1];
  const content = p.stacked ? y - top : rows;
  const capped = capScroll(p, ctx, section.params.height, top, content, fixed, head, p.stacked, scrollTop);
  if (p.clip && !p.stacked) p.scrollEnd = top + capped;
  p.tracksTop = top + p.labelRow;
  p.tracksBottom = top + (p.stacked ? rows : capped);
  // the runs in view, their labels where they have room; the groups' brackets and the closing run in a row under
  layRuns(p, ctx, blocks);
  const foot = p.stacked ? 0 : layFoot(p, section, ctx, blocks);
  p.footRow = foot;
  const height = capped + foot;
  // all of it (an export's figure, the rail's extent): the tracks whole and the foot
  p.contentHeight = content + foot;
  p.box = { x: config.inset, y: top, width: ctx.width - 2 * config.inset, height };
  for (let i = 0; i < strips.n; i++) ctx.layStrip(p, i);
  return p;
}

/** The runs in view as laid (a row's): each its blocks, extent and label ('' when it has no room). */
function layRuns(p: BlockPlacement, ctx: PlaceContext, blocks: readonly ResolvedBlock[]): void {
  const row = p.row;
  p.runN = 0;
  if (p.stacked) return;
  for (let b = 0; b < blocks.length; b++) {
    if (row.run[b] !== b) continue;
    let e = b;
    while (e + 1 < blocks.length && row.run[e + 1] === b) e++;
    // its extent in view: its first block in view to its last
    let x0 = Infinity;
    let x1 = -Infinity;
    for (let k = b; k <= e; k++) {
      if (row.ve[k] <= row.vs[k]) continue;
      x0 = Math.min(x0, row.x[k]);
      x1 = Math.max(x1, row.x[k] + row.w[k]);
    }
    if (!(x1 > x0)) continue;
    const r = p.runN++;
    if (r >= p.runFirst.length) {
      p.runFirst = grown(p.runFirst, r + 1);
      p.runLast = grown(p.runLast, r + 1);
      p.runX = grown(p.runX, r + 1);
      p.runW = grown(p.runW, r + 1);
    }
    p.runFirst[r] = b;
    p.runLast[r] = e;
    p.runX[r] = x0;
    p.runW[r] = x1 - x0;
    const text = runLabel(e - b + 1);
    p.runText[r] = ctx.text.measure(ctx.config.labelFont, text) + 8 <= x1 - x0 ? text : '';
  }
}

/**
 * The row under a row of blocks (_spec/render-tracks.md "Render", Blocks): a bracket a group in view with its assembly's name
 * (a section of several assemblies, EC-210), and the closing run's label past `maxAssemblyBlocks` at its end. Its
 * height (0 when it has neither).
 */
function layFoot(
  p: BlockPlacement,
  section: ResolvedSection,
  ctx: PlaceContext,
  blocks: readonly ResolvedBlock[],
): number {
  const row = p.row;
  const groups = section.groups;
  p.groupN = 0;
  p.groupText.length = 0;
  p.moreText = section.more ? moreLabel(section.more) : '';
  if (groups && groups.length > 1)
    for (const g of groups) {
      let x0 = Infinity;
      let x1 = -Infinity;
      for (let k = g.first; k < g.first + g.count && k < blocks.length; k++) {
        if (row.ve[k] <= row.vs[k]) continue;
        x0 = Math.min(x0, row.x[k]);
        x1 = Math.max(x1, row.x[k] + row.w[k]);
      }
      if (!(x1 > x0)) continue;
      const i = p.groupN++;
      if (i >= p.groupX.length) {
        p.groupX = grown(p.groupX, i + 1);
        p.groupW = grown(p.groupW, i + 1);
      }
      p.groupX[i] = x0;
      p.groupW[i] = x1 - x0;
      p.groupText[i] = elide(ctx.text, ctx.config.labelFont, g.label, Math.max(0, x1 - x0 - 8));
    }
  return p.groupN || p.moreText ? fontSize(ctx.config.labelFont) + 10 : 0;
}

/** A block's label above its tracks (the labels pass), faded at its strip's width; a stack's rows filled as tracks. */
export function blockChrome(
  s: SectionLayout,
  p: BlockPlacement,
  pass: PassName,
  out: PassWriter,
  strip: number,
  band: number,
): void {
  const strips = p.strips;
  if (pass === 'data' && band >= 0 && strip > 0 && p.stacked) {
    // a row's ground once, before its first strip's layers: never over a strip drawn before it (a chip's pill)
    if (!p.rowStart(strip)) return;
    const k = strip * strips.bands + band;
    // a band left out of this row has no ground
    if (strips.bandH[k] <= 0) return;
    const well = s.tracks[band]?.well;
    // its well, as the first row's (_spec/render.md "Render", Shapes): through `args`, nothing boxed
    const g = out.args;
    g[0] = well?.x ?? 0;
    g[1] = strips.bandY[k] - strips.padT[k];
    g[2] = well?.width ?? 0;
    g[3] = strips.bandH[k] + strips.padT[k] + strips.padB[k];
    wellCorners(g, 7, s.config);
    g[4] = s.tokens.colors['seq-track'];
    g[5] = NoColor;
    g[6] = 0;
    out.rectArgs();
    return;
  }
  if (band >= 0) return;
  if (pass === 'data' && strip < 0) {
    drawRuns(s, p, out);
    return;
  }
  if (pass !== 'labels') return;
  const onRuler = !Number.isNaN(p.rulerLabelY);
  const g = out.args;
  // the label font's size as the layout read it (its row less 4 px): a draw parses no font (a regex's match allocates)
  const size = p.labelRow - 4;
  // `labels: none`: nothing of the labels (a navigator's zoom strip)
  if (!p.labelRow && !onRuler) return;
  // the runs' labels in the label row, or on the ruler's line; the foot's brackets and closing run either way
  if (strip < 0)
    drawRunLabels(s, p, out, onRuler ? rulerBaseline(p.rulerLabelY, p.rulerLabelH) : p.tracksTop - p.labelRow + size);
  for (let i = 0; i < strips.n; i++) {
    // a chip's label is in its letters' pill where the pill is drawn
    if (strips.chip[i] && hasPill(s, i)) continue;
    const label = p.shown[i];
    if (!label) continue;
    const a = strips.axes[i];
    // on the ruler's line: at the numbers' baseline, in the text's ink (a name, the numbers muted beside it)
    // (a chip's in the middle of its slot, over its tick)
    const inset = !onRuler ? 0 : strips.chip[i] ? p.chipInset[i] : p.rulerInset;
    g[0] = a.x0 + inset;
    g[1] = onRuler
      ? rulerBaseline(strips.bandY[i * strips.bands], strips.bandH[i * strips.bands])
      : strips.top[i] + size;
    g[2] = 0;
    g[3] = Math.max(0, p.labelRoom[i] - inset);
    g[4] = s.tokens.colors[onRuler ? 'msui-text' : 'msui-text-muted'];
    out.textArgs(label, AnchorStart, onRuler ? RulerNameFont : s.config.labelFont);
  }
}

/**
 * The runs' bands under the tracks' data (the data pass, once a section): each a band in `seq-wash` over its extent with a
 * hairline at each end (_spec/render-tracks.md "Render", Blocks); through `args`, nothing boxed.
 */
function drawRuns(s: SectionLayout, p: BlockPlacement, out: PassWriter): void {
  const g = out.args;
  const h = p.tracksBottom - p.tracksTop;
  if (!(h > 0)) return;
  for (let r = 0; r < p.runN; r++) {
    g[0] = p.runX[r];
    g[1] = p.tracksTop;
    g[2] = p.runW[r];
    g[3] = h;
    g[4] = s.tokens.colors['seq-wash'];
    g[5] = NoColor;
    g[6] = 0;
    g[7] = 0;
    out.rectArgs();
    for (let e = 0; e < 2; e++) {
      g[0] = e ? p.runX[r] + p.runW[r] - 1 : p.runX[r];
      g[1] = p.tracksTop;
      g[2] = 1;
      g[3] = h;
      g[4] = s.tokens.colors['msui-text-muted'];
      g[7] = 0;
      out.rectArgs();
    }
  }
}

/**
 * The runs' labels in the label row, the groups' brackets with their assemblies' names and the closing run's label in
 * the row under the tracks (the labels pass, once a section).
 */
function drawRunLabels(s: SectionLayout, p: BlockPlacement, out: PassWriter, labelY: number): void {
  const g = out.args;
  const muted = s.tokens.colors['msui-text-muted'];
  const font = s.config.labelFont;
  const size = p.labelSize;
  for (let r = 0; r < p.runN; r++) {
    const text = p.runText[r];
    if (!text) continue;
    g[0] = p.runX[r] + 4;
    g[1] = labelY;
    g[2] = 0;
    g[3] = Math.max(0, p.runW[r] - 8);
    g[4] = muted;
    out.textArgs(text, AnchorStart, font);
  }
  if (!p.footRow) return;
  const y = p.tracksBottom + 4;
  for (let i = 0; i < p.groupN; i++) {
    // a bracket: a hairline across the group, a tick up at each end, its name in the middle below it
    g[0] = p.groupX[i];
    g[1] = y;
    g[2] = p.groupW[i];
    g[3] = 1;
    g[4] = muted;
    g[5] = NoColor;
    g[6] = 0;
    g[7] = 0;
    out.rectArgs();
    for (let e = 0; e < 2; e++) {
      g[0] = e ? p.groupX[i] + p.groupW[i] - 1 : p.groupX[i];
      g[1] = y - 4;
      g[2] = 1;
      g[3] = 5;
      g[4] = muted;
      g[7] = 0;
      out.rectArgs();
    }
    if (!p.groupText[i]) continue;
    g[0] = p.groupX[i] + p.groupW[i] / 2;
    g[1] = y + size + 3;
    g[2] = 0;
    g[3] = p.groupW[i];
    g[4] = s.tokens.colors['msui-text'];
    out.textArgs(p.groupText[i], AnchorMiddle, font);
  }
  if (p.moreText) {
    const a = p.row;
    g[0] = a.x0 + a.width;
    g[1] = y + size + 3;
    g[2] = 0;
    g[3] = a.width;
    g[4] = muted;
    out.textArgs(p.moreText, AnchorEnd, font);
  }
}

/** Whether a chip's strip draws its label in a pill: a letters layer that drew one on a band with height. */
export function hasPill(s: SectionLayout, strip: number): boolean {
  const nb = s.placement.strips.bands;
  for (let j = 0; j < nb; j++) {
    const k = strip * nb + j;
    if (!(s.placement.strips.bandH[k] > 0)) continue;
    const lays = s.lays[k];
    for (let i = 0; lays && i < lays.length; i++) {
      if (lays[i].type.name !== 'letters') continue;
      // drawn: a chip's label and a letter laid out (none while its tile is pending, at bars, or with no letter)
      const l = lays[i].lay as LettersLay;
      if (l.chip !== '' && l.n > 0) return true;
    }
  }
  return false;
}

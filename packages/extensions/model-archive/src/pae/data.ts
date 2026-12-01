/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

// A model's predicted aligned error (PAE): an n × n grid over its residues, drawn as one pixel a cell and named in
// hover and selection texts. No file reading here (`struct/matrix.ts` fills the grid) and no DOM (the plot owns the
// canvas). Files often store half the grid; where a cell is empty, its transpose stands in for it.

/** A residue of the matrix, by its author numbering. */
export interface PaeResidue {
  readonly chain: string;
  readonly seq: number;
  /** The insertion code, or ''. */
  readonly insCode: string;
  /** Its three-letter name, such as `LYS`. */
  readonly name: string;
}

export interface PaeMatrix {
  /** What the file calls the metric (Model Archive files often say `PAE`). */
  readonly name: string;
  /** Residues on a side. */
  readonly size: number;
  /**
   * Row-major, `size`²: the cell at row `i`, column `j` is the error (Å) at residue `j` (scored, x) when the model is
   * aligned on residue `i` (aligned, y). NaN where the file has none.
   */
  readonly values: Float32Array;
  /** The value at the light end of the scale. */
  readonly max: number;
  /** The residue of each index. */
  readonly residues: readonly PaeResidue[];
  /** pLDDT a residue (0–100, NaN for none), for the plot's strip. */
  readonly plddt?: Float32Array;
}

/** The scale's ends, AlphaFold DB's greens: dark for a small error, near white for the largest. */
export const PaeColors = { low: [0x00, 0x44, 0x1b], high: [0xf7, 0xfc, 0xf5] } as const;
/** The same, as CSS colors. */
export const PaeColorStyles = { low: '#00441b', high: '#f7fcf5' } as const;

/** The value at row `i`, column `j`, or its mirror's when it has none; NaN for neither. */
export function paeValue(m: PaeMatrix, i: number, j: number): number {
  const { values, size } = m;
  const v = values[i * size + j];
  return Number.isNaN(v) ? values[j * size + i] : v;
}

/**
 * The picture: a pixel a cell, row `i` from the top and column `j` from the left, RGBA. Fills `out` when it has the
 * size (a canvas's image data), a new buffer otherwise. A cell without a value is transparent.
 */
export function paeImage(m: PaeMatrix, out?: Uint8ClampedArray): Uint8ClampedArray {
  const n = m.size;
  const length = n * n * 4;
  const image = out && out.length === length ? out : new Uint8ClampedArray(length);
  const scale = m.max > 0 ? 1 / m.max : 0;
  const [r0, g0, b0] = PaeColors.low;
  const dr = PaeColors.high[0] - r0;
  const dg = PaeColors.high[1] - g0;
  const db = PaeColors.high[2] - b0;
  for (let i = 0; i < n; i++) {
    for (let j = 0; j < n; j++) {
      const o = 4 * (i * n + j);
      const v = paeValue(m, i, j);
      if (Number.isNaN(v)) {
        image[o + 3] = 0;
        continue;
      }
      const t = Math.min(1, Math.max(0, v * scale));
      // the clamped array rounds each channel
      image[o] = r0 + dr * t;
      image[o + 1] = g0 + dg * t;
      image[o + 2] = b0 + db * t;
      image[o + 3] = 255;
    }
  }
  return image;
}

/** The grid index under a plot coordinate in [0, 1), or -1 off the grid (NaN included). */
const indexAt = (f: number, size: number) => (f >= 0 && f < 1 ? Math.floor(f * size) : -1);

/** The cell under a plot position, x (`fx`) choosing the column and y (`fy`) the row; undefined off the plot. */
export function paeCellAt(m: PaeMatrix, fx: number, fy: number): { i: number; j: number } | undefined {
  const i = indexAt(fy, m.size);
  const j = indexAt(fx, m.size);
  return i < 0 || j < 0 ? undefined : { i, j };
}

/** The address a target uses for a residue, chain and number: `C:7`, or `C:7B` with an insertion code. */
export const paeAddress = (r: PaeResidue): string => `${r.chain}:${r.seq}${r.insCode}`;

/** A cell's target: its row residue and its column residue, written once on the diagonal. */
export function paePairTarget(m: PaeMatrix, i: number, j: number): string {
  const addresses = new Set([paeAddress(m.residues[i]), paeAddress(m.residues[j])]);
  return [...addresses].join(', ');
}

const residueWords = (r: PaeResidue) => `${r.chain} ${r.seq}${r.insCode} ${r.name}`;

/** A cell for a tooltip, row residue first: `B 31 LYS · B 77 TRP · 12.6 Å`, or `no value` for an empty cell. */
export function paeCellLabel(m: PaeMatrix, i: number, j: number): string {
  const v = paeValue(m, i, j);
  const value = Number.isNaN(v) ? 'no value' : `${v.toFixed(1)} Å`;
  return `${residueWords(m.residues[i])} · ${residueWords(m.residues[j])} · ${value}`;
}

/** The runs of consecutive indices of one chain, `to` exclusive. */
export function paeChains(m: PaeMatrix): { label: string; from: number; to: number }[] {
  const runs: { label: string; from: number; to: number }[] = [];
  const { residues, size } = m;
  let from = 0;
  for (let k = 1; k <= size; k++) {
    if (k === size || residues[k].chain !== residues[from].chain) {
      runs.push({ label: residues[from].chain, from, to: k });
      from = k;
    }
  }
  return runs;
}

const TickSteps = [1, 2, 5, 10, 20, 25, 50, 100, 200, 250, 500, 1000];

/**
 * Axis ticks: residue numbers on a round step giving at most `count` of them, residues without an insertion code, kept
 * a third of a step away from their chain's ends.
 */
export function paeTicks(m: PaeMatrix, count = 6): { at: number; label: string }[] {
  const step = TickSteps.find((s) => m.size / s <= count) ?? 1000;
  const margin = Math.max(1, Math.round(step / 3));
  const ticks: { at: number; label: string }[] = [];
  for (const { from, to } of paeChains(m)) {
    for (let k = from + margin; k <= to - margin; k++) {
      const r = m.residues[k];
      if (r.seq % step === 0 && !r.insCode) ticks.push({ at: k, label: String(r.seq) });
    }
  }
  return ticks;
}

/**
 * The chain runs (`paeChains`) cut to an index range given in either order, both ends included and clipped to the
 * grid: the first and last residue of each run inside it.
 */
function pieces(m: PaeMatrix, from: number, to: number): { first: PaeResidue; last: PaeResidue }[] {
  const lo = Math.max(0, Math.min(from, to));
  const hi = Math.min(m.size - 1, Math.max(from, to));
  return paeChains(m)
    .filter((run) => run.from <= hi && run.to > lo)
    .map((run) => ({ first: m.residues[Math.max(run.from, lo)], last: m.residues[Math.min(run.to - 1, hi)] }));
}

/** A range's target, a span a chain: `C:12-48`, or `C:90-97, D:1-5` across a chain break. */
export function paeRangeTarget(m: PaeMatrix, from: number, to: number): string {
  return pieces(m, from, to)
    .map(({ first, last }) => (first === last ? paeAddress(first) : `${paeAddress(first)}-${last.seq}${last.insCode}`))
    .join(', ');
}

/** A range for a label, with an en dash: `C 12–48`, or `C 90–97, D 1–5`. */
export function paeRangeLabel(m: PaeMatrix, from: number, to: number): string {
  return pieces(m, from, to)
    .map(({ first, last }) =>
      first === last
        ? `${first.chain} ${first.seq}${first.insCode}`
        : `${first.chain} ${first.seq}${first.insCode}–${last.seq}${last.insCode}`,
    )
    .join(', ');
}

/** The cells of a box, row by row; its corners in either order, both included. */
function* boxCells(i0: number, i1: number, j0: number, j1: number): Generator<[number, number]> {
  const [top, bottom] = i0 <= i1 ? [i0, i1] : [i1, i0];
  const [leftmost, rightmost] = j0 <= j1 ? [j0, j1] : [j1, j0];
  for (let i = top; i <= bottom; i++) for (let j = leftmost; j <= rightmost; j++) yield [i, j];
}

/** The average error over a box of cells (a dragged selection), empty cells skipped; NaN when all are empty. */
export function paeBoxMean(m: PaeMatrix, i0: number, i1: number, j0: number, j1: number): number {
  const filled: number[] = [];
  for (const [i, j] of boxCells(i0, i1, j0, j1)) {
    const v = paeValue(m, i, j);
    if (!Number.isNaN(v)) filled.push(v);
  }
  let total = 0;
  for (const v of filled) total += v;
  return filled.length ? total / filled.length : Number.NaN;
}

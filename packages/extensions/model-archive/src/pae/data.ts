/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

// The predicted aligned error (PAE) of a model as a square matrix over its residues, its picture and the words for its
// cells and ranges. Data only: `struct/matrix.ts` builds a matrix from a file, the plot puts the picture on a canvas.
// A file may give one triangle only: a cell without a value reads its mirror (`j, i`).

/** A residue of the matrix, by its author numbering. */
export interface PaeResidue {
  readonly chain: string;
  readonly seq: number;
  /** The insertion code, or ''. */
  readonly insCode: string;
  /** The residue name, e.g. `ALA`. */
  readonly name: string;
}

export interface PaeMatrix {
  /** The metric's name in the file, e.g. `PAE`. */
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

/** The cell at a point of the plot (`fx`, `fy` in 0..1, x across), or undefined outside it. */
export function paeCellAt(m: PaeMatrix, fx: number, fy: number): { i: number; j: number } | undefined {
  if (!(fx >= 0 && fx < 1 && fy >= 0 && fy < 1)) return undefined;
  return { i: Math.floor(fy * m.size), j: Math.floor(fx * m.size) };
}

/** A residue as a target address: `A:120`, `B:120A`. */
export const paeAddress = (r: PaeResidue): string => `${r.chain}:${r.seq}${r.insCode}`;

/** The two residues of a cell as targets (one when the same). */
export function paePairTarget(m: PaeMatrix, i: number, j: number): string {
  const a = paeAddress(m.residues[i]);
  const b = paeAddress(m.residues[j]);
  return a === b ? a : `${a}, ${b}`;
}

const residueWords = (r: PaeResidue) => `${r.chain} ${r.seq}${r.insCode} ${r.name}`;

/** A cell in words: `A 12 ALA · A 40 GLY · 3.2 Å`. */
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

/** The residues of an index range (either order, both ends included, clipped), in pieces of one chain. */
function pieces(m: PaeMatrix, from: number, to: number): { first: PaeResidue; last: PaeResidue }[] {
  const lo = Math.max(0, Math.min(from, to));
  const hi = Math.min(m.size - 1, Math.max(from, to));
  const out: { first: PaeResidue; last: PaeResidue }[] = [];
  for (let k = lo; k <= hi; k++) {
    const r = m.residues[k];
    const piece = out[out.length - 1];
    if (piece && piece.first.chain === r.chain) piece.last = r;
    else out.push({ first: r, last: r });
  }
  return out;
}

/** An index range as targets: `A:55-208`, `A:300-343, B:1-20`. */
export function paeRangeTarget(m: PaeMatrix, from: number, to: number): string {
  return pieces(m, from, to)
    .map(({ first, last }) => (first === last ? paeAddress(first) : `${paeAddress(first)}-${last.seq}${last.insCode}`))
    .join(', ');
}

/** An index range in words: `A 55–208`, `A 300–343, B 1–20`. */
export function paeRangeLabel(m: PaeMatrix, from: number, to: number): string {
  return pieces(m, from, to)
    .map(({ first, last }) =>
      first === last
        ? `${first.chain} ${first.seq}${first.insCode}`
        : `${first.chain} ${first.seq}${first.insCode}–${last.seq}${last.insCode}`,
    )
    .join(', ');
}

/** The mean value of a box of cells (rows `i0…i1`, columns `j0…j1`, either order, ends included); NaN if none has one. */
export function paeBoxMean(m: PaeMatrix, i0: number, i1: number, j0: number, j1: number): number {
  let sum = 0;
  let count = 0;
  for (let i = Math.min(i0, i1), ie = Math.max(i0, i1); i <= ie; i++) {
    for (let j = Math.min(j0, j1), je = Math.max(j0, j1); j <= je; j++) {
      const v = paeValue(m, i, j);
      if (Number.isNaN(v)) continue;
      sum += v;
      count++;
    }
  }
  return count ? sum / count : Number.NaN;
}

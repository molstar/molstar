/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

// The Model Archive mock's fake data: two predicted models (a ModelArchive ModelCIF whose PAE is in its associated
// files, an AlphaFold DB entry whose PAE is fetched), their per-residue confidence (pLDDT), a QMEAN score where the model
// carries one, and their PAE matrices. The colors are the extension's data colors (its pLDDT bands, its PAE scale).

import { hash2 } from '@molstar/core/data/util/hash-functions';
import type { Target } from '../../support/fake-plugin.js';

export type Service = 'Model Archive' | 'AlphaFold DB';

/** A chain as a run of the matrix: residues `from` to `from + length - 1`, numbered 1… in the chain. */
export interface ChainRun {
  readonly id: string;
  readonly from: number;
  readonly length: number;
}

export interface MaStructure {
  readonly id: string;
  readonly label: string;
  /** Where its PAE comes from: the ModelCIF's associated files, or AlphaFold DB. */
  readonly service: Service;
  readonly chains: readonly ChainRun[];
  /** Residues in all. */
  readonly n: number;
  /** pLDDT, 0–100, per residue. */
  readonly plddt: Float32Array;
  /** QMEAN's local score, 0–1, per residue; absent: the model carries none (the theme does not apply). */
  readonly qmean?: Float32Array;
  /** Row-major: the error of residue j aligned on residue i (Å). */
  readonly pae: Float32Array;
  readonly paeMax: number;
  /** The PAE is there when the story starts (read from the file's associated files). */
  readonly paeAtStart: boolean;
}

// --- Data colors ---

/** The extension's pLDDT bands (highest first): a score above `above` is in the band. */
export const PlddtBands = [
  { label: 'Very high', range: '> 90', above: 90, color: '#0053d6' },
  { label: 'Confident', range: '70–90', above: 70, color: '#65cbf3' },
  { label: 'Low', range: '50–70', above: 50, color: '#ffdb13' },
  { label: 'Very low', range: '< 50', above: Number.NEGATIVE_INFINITY, color: '#ff7d45' },
] as const;

export const plddtColor = (score: number) => (PlddtBands.find((b) => score > b.above) ?? PlddtBands[3]).color;

/** QMEAN's scale: orange up to 0.5, blue at 1. */
export const QmeanLow = '#ff5000';
export const QmeanHigh = '#025afd';
export function qmeanColor(score: number): string {
  const t = Math.max(0, Math.min(1, (score - 0.5) / 0.5));
  const a = [0xff, 0x50, 0x00];
  const b = [0x02, 0x5a, 0xfd];
  return `#${a
    .map((v, k) =>
      Math.round(v + (b[k] - v) * t)
        .toString(16)
        .padStart(2, '0'),
    )
    .join('')}`;
}

/** The PAE scale (AlphaFold DB's greens, ColorBrewer's Greens reversed): dark at 0 Å, near white at the highest. */
export const PaeStops: readonly { t: number; color: string }[] = [
  { t: 0, color: '#00441b' },
  { t: 0.25, color: '#238b45' },
  { t: 0.5, color: '#74c476' },
  { t: 0.75, color: '#c7e9c0' },
  { t: 1, color: '#f7fcf5' },
];
const paeRgb = PaeStops.map((p) => [1, 3, 5].map((k) => Number.parseInt(p.color.slice(k, k + 2), 16)));
export function paeRgba(v: number, max: number): [number, number, number] {
  const t = Math.max(0, Math.min(1, v / max));
  let k = 0;
  while (k < PaeStops.length - 2 && t > PaeStops[k + 1].t) k++;
  const f = (t - PaeStops[k].t) / (PaeStops[k + 1].t - PaeStops[k].t);
  const a = paeRgb[k];
  const b = paeRgb[k + 1];
  return [0, 1, 2].map((c) => Math.round(a[c] + (b[c] - a[c]) * f)) as [number, number, number];
}

const ChainColors = ['#4f8cff', '#f2a03d', '#9b6cd8'];
export const chainColor = (s: MaStructure, i: number) => ChainColors[s.chains.indexOf(chainAt(s, i)) % 3];

/** The highlight cues on the fake canvas and the band (data: the mock's picture of the channels). */
export const HOVER = '#ff4fd8';
export const SELECTED = '#38c172';
/** A box's two ranges (the extension's two tones): the aligned residues (rows) yellow, the scored (columns) orange. */
export const ALIGNED = '#ffd23f';
export const SCORED = '#e0782b';

// --- Residues and addresses ---

export const chainAt = (s: MaStructure, i: number) => s.chains.find((c) => i >= c.from && i < c.from + c.length)!;
export const residueName = (s: MaStructure, i: number) => {
  const c = chainAt(s, i);
  return `${c.id} ${i - c.from + 1}`;
};
/** A residue's key across structures: `<structure>:<index>`. */
export const keyOf = (s: string, i: number) => `${s}:${i}`;

/** A range as an address (`A:12-20`), split by chain. */
export function rangeAddress(s: MaStructure, from: number, to: number): string {
  const out: string[] = [];
  for (const c of s.chains) {
    const lo = Math.max(from, c.from);
    const hi = Math.min(to, c.from + c.length - 1);
    if (lo > hi) continue;
    out.push(`${c.id}:${lo - c.from + 1}${hi > lo ? `-${hi - c.from + 1}` : ''}`);
  }
  return out.join(', ');
}

/** A range in words: "A 55–70", "A 88–92, B 1–6". */
export const rangeLabel = (s: MaStructure, from: number, to: number) =>
  rangeAddress(s, from, to).replaceAll(':', ' ').replaceAll('-', '–');

export function targetOf(s: MaStructure, ranges: readonly (readonly [number, number])[]): Target {
  return { structures: [s.id], select: { address: ranges.map(([a, b]) => rangeAddress(s, a, b)).join(', ') } };
}

/** The residues a target names, as keys (the mock's targets are addresses in one structure). */
export function keysOf(structures: readonly MaStructure[], t: Target | null | undefined): string[] {
  if (!t || !('address' in t.select) || !Array.isArray(t.structures)) return [];
  const s = structures.find((x) => x.id === t.structures?.[0]);
  if (!s) return [];
  const out: string[] = [];
  for (const m of t.select.address.matchAll(/([A-Z]):(\d+)(?:-(\d+))?/g)) {
    const c = s.chains.find((x) => x.id === m[1]);
    if (!c) continue;
    const hi = Number(m[3] ?? m[2]);
    for (let k = Number(m[2]); k <= hi; k++) out.push(keyOf(s.id, c.from + k - 1));
  }
  return out;
}

// --- The fake models ---

/** A number in [0, 1) from two integers (the core's hash). */
const noise = (i: number, j: number) => ((hash2(i, j) >>> 0) % 10007) / 10007;

interface Domain {
  readonly from: number;
  readonly to: number;
}

function makeStructure(spec: {
  id: string;
  label: string;
  service: Service;
  chains: readonly [string, number][];
  domains: readonly Domain[];
  /** Pairs of domains (by index) that pack against each other. */
  contacts: readonly [number, number][];
  qmean: boolean;
  paeAtStart: boolean;
}): MaStructure {
  const chains: ChainRun[] = [];
  let n = 0;
  for (const [id, length] of spec.chains) {
    chains.push({ id, from: n, length });
    n += length;
  }
  const domainOf = (i: number) => spec.domains.findIndex((d) => i >= d.from && i <= d.to);
  const plddt = new Float32Array(n);
  const qmean = spec.qmean ? new Float32Array(n) : undefined;
  for (let i = 0; i < n; i++) {
    const inside = domainOf(i) >= 0;
    plddt[i] = inside ? 86 + 11 * noise(i, 1) : 32 + 34 * noise(i, 2);
    if (qmean) qmean[i] = inside ? 0.74 + 0.18 * noise(i, 3) : 0.36 + 0.22 * noise(i, 4);
  }
  const paeMax = 30;
  const pae = new Float32Array(n * n);
  const chainIndex = (i: number) => chains.findIndex((c) => i >= c.from && i < c.from + c.length);
  for (let i = 0; i < n; i++) {
    for (let j = 0; j < n; j++) {
      const di = domainOf(i);
      const dj = domainOf(j);
      let base: number;
      if (di >= 0 && di === dj) base = 1.2 + Math.abs(i - j) * 0.04;
      else if (di >= 0 && dj >= 0 && spec.contacts.some(([a, b]) => (a === di && b === dj) || (a === dj && b === di)))
        base = 6.5;
      else if (di >= 0 && dj >= 0 && chainIndex(i) === chainIndex(j)) base = 13;
      else base = 22;
      pae[i * n + j] = Math.min(paeMax, base + 3 * noise(i, j + 7));
    }
  }
  return {
    id: spec.id,
    label: spec.label,
    service: spec.service,
    chains,
    n,
    plddt,
    qmean,
    pae,
    paeMax,
    paeAtStart: spec.paeAtStart,
  };
}

/** A ModelArchive model (ModelCIF): two chains, 92 + 57 = 149 residues, its PAE in the file's associated files. */
export const maModel = makeStructure({
  id: 'ma-bak-cepc-0944',
  label: 'ma-bak-cepc-0944',
  service: 'Model Archive',
  chains: [
    ['A', 92],
    ['B', 57],
  ],
  domains: [
    { from: 3, to: 40 },
    { from: 46, to: 88 },
    { from: 96, to: 143 },
  ],
  contacts: [[1, 2]],
  qmean: true,
  paeAtStart: true,
});

/** An AlphaFold DB entry: one chain, 120 residues, its PAE fetched from AlphaFold DB. */
export const afModel = makeStructure({
  id: 'AF-Q8W3K0-F1',
  label: 'AF-Q8W3K0-F1',
  service: 'AlphaFold DB',
  chains: [['A', 120]],
  domains: [
    { from: 6, to: 54 },
    { from: 64, to: 111 },
  ],
  contacts: [],
  qmean: false,
  paeAtStart: false,
});

/** The mean error over a box (rows aligned, columns scored, both ends in). */
export function boxMean(s: MaStructure, rows: readonly [number, number], cols: readonly [number, number]): number {
  let sum = 0;
  let count = 0;
  for (let i = rows[0]; i <= rows[1]; i++) {
    for (let j = cols[0]; j <= cols[1]; j++) {
      sum += s.pae[i * s.n + j];
      count++;
    }
  }
  return count ? sum / count : Number.NaN;
}

/** "149 residues · 2 chains" (the scene row's line once the PAE is there). */
export const paeSizeLine = (s: MaStructure) =>
  `${s.n} residues · ${s.chains.length} chain${s.chains.length === 1 ? '' : 's'}`;

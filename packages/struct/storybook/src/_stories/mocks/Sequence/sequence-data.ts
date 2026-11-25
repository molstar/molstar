/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

// The Sequence mock's fake data: structures with chains, their sequences, secondary structure and the values the
// tracks show, and the data colors the fake canvas and the band draw (hover, selection, chains, secondary structure).
// Seeded, so every story shows the same thing.

import type { Target } from '../../support/fake-plugin.js';

// --- Data colors (data, not UI: the UI around them is tokens) ---

export const HOVER = '#ff4fa3';
export const SELECTED = '#4cb782';
export const HELIX = '#e07a5f';
export const STRAND = '#3d85c6';
export const ChainColors = ['#5b8fd6', '#e3b04b', '#d4667f', '#5fae8b', '#9a7bd1', '#c98a4b'];
const hydrophobic = '#c98a4b';
const polar = '#5b8fd6';
const charged = '#d4667f';

export const chainColor = (index: number) => ChainColors[index % ChainColors.length];

/** The letter schemes' paint, for their swatches: plain, residue type (hydrophobic, polar, charged), secondary structure. */
export const LetterSwatches = {
  plain: ['#9aa3ad'],
  residue: [hydrophobic, polar, charged],
  secondary: [HELIX, STRAND, '#9aa3ad'],
} as const;

/** The letters' color by residue type: the "Residue type" scheme. */
export function residueColor(letter: string): string {
  if ('AVILMFWC'.includes(letter)) return hydrophobic;
  if ('DEKRH'.includes(letter)) return charged;
  return polar;
}

// --- The structures ---

export interface ChainData {
  id: string;
  entity: string;
  seq: string;
  /** One of H (helix), E (strand), C (coil) per residue. */
  ss: string;
  /** 0..1 per residue (an extension's track). */
  conservation: readonly number[];
  /** 0..100 per residue (an extension's track). */
  confidence: readonly number[];
  /** Residues in contact with the ligand (a feature track). */
  contacts: readonly boolean[];
}

export interface Entity {
  name: string;
  chains: number;
  length: number;
}

export interface StructureData {
  id: string;
  label: string;
  facts: string;
  chains: readonly ChainData[];
  /** Frames of a trajectory, and what a frame is called. */
  frames?: number;
  frameWord?: 'Model' | 'Frame';
  /** Past the size gate: the chains are too many to list (EC-350) and whole chains light (EC-125). */
  big?: { entities: readonly Entity[]; total: number };
}

function rng(seed: number): () => number {
  let a = seed >>> 0;
  return () => {
    a = (a + 0x6d2b79f5) | 0;
    let t = Math.imul(a ^ (a >>> 15), 1 | a);
    t = (t + Math.imul(t ^ (t >>> 7), 61 | t)) ^ t;
    return ((t ^ (t >>> 14)) >>> 0) / 4294967296;
  };
}

const AA = 'ACDEFGHIKLMNPQRSTVWY';

export function makeChain(id: string, entity: string, length: number, seed: number, seq?: string): ChainData {
  const r = rng(seed);
  const letters = seq ?? Array.from({ length }, () => AA[Math.floor(r() * AA.length)]).join('');
  let ss = '';
  while (ss.length < letters.length) {
    const p = r();
    const kind = p < 0.4 ? 'H' : p < 0.65 ? 'E' : 'C';
    const run =
      kind === 'H' ? 8 + Math.floor(r() * 8) : kind === 'E' ? 4 + Math.floor(r() * 4) : 3 + Math.floor(r() * 4);
    ss += kind.repeat(run);
  }
  ss = ss.slice(0, letters.length);
  const phase = r() * 6;
  const conservation = Array.from({ length: letters.length }, (_, i) =>
    Math.min(1, Math.max(0, 0.55 + 0.35 * Math.sin(i / 7 + phase) + (r() - 0.5) * 0.3)),
  );
  const confidence = Array.from({ length: letters.length }, (_, i) =>
    Math.min(
      100,
      Math.max(35, 88 + 12 * Math.sin(i / 11 + phase) - (i < 6 || i > letters.length - 7 ? 30 : 0) + (r() - 0.5) * 8),
    ),
  );
  const site = Math.floor(r() * (letters.length - 14));
  const contacts = Array.from(
    { length: letters.length },
    (_, i) => (i >= site && i < site + 3) || (i >= site + 9 && i < site + 12),
  );
  return { id, entity, seq: letters, ss, conservation, confidence, contacts };
}

const ubiquitin = 'MQIFVKTLTGKTITLEVEPSDTIENVKAKIQDKEGIPPDQQRLIFAGKQLEDGRTLSDYNIQKESTLHLVLRLRGG';

export const cbs: StructureData = {
  id: 's1',
  label: '1CBS',
  facts: '1,642 atoms · 2 chains',
  chains: [
    makeChain('A', 'Retinoic acid-binding protein', 96, 11),
    makeChain('B', 'Retinoic acid-binding protein', 96, 12),
  ],
};

export const hemoglobin: StructureData = {
  id: 's2',
  label: '4HHB',
  facts: '4,779 atoms · 4 chains',
  chains: [
    makeChain('A', 'Hemoglobin alpha', 72, 21),
    makeChain('B', 'Hemoglobin beta', 76, 22),
    makeChain('C', 'Hemoglobin alpha', 72, 23),
    makeChain('D', 'Hemoglobin beta', 76, 24),
  ],
};

export const simulation: StructureData = {
  id: 's3',
  label: 'Adenylate kinase',
  facts: '3,341 atoms · 1 chain',
  chains: [makeChain('A', 'Adenylate kinase', 92, 31)],
  frames: 120,
  frameWord: 'Frame',
};

export const nmr: StructureData = {
  id: 's4',
  label: '1D3Z',
  facts: '602 atoms · 1 chain',
  chains: [makeChain('A', 'Ubiquitin', ubiquitin.length, 41, ubiquitin)],
  frames: 10,
  frameWord: 'Model',
};

const capsidEntities: readonly Entity[] = [
  { name: 'Capsid protein', chains: 1152, length: 231 },
  { name: 'Nucleocapsid protein', chains: 400, length: 123 },
  { name: 'Matrix protein', chains: 384, length: 132 },
  { name: 'Envelope glycoprotein', chains: 150, length: 160 },
];

export const capsid: StructureData = {
  id: 's5',
  label: 'HIV capsid',
  facts: '2.4 M atoms · 2,086 chains',
  chains: [],
  big: { entities: capsidEntities, total: capsidEntities.reduce((n, e) => n + e.chains, 0) },
};

/** A chain of the big structure is made when it is opened: "0.7" is the 7th chain of the first entity. */
export function bigChain(structure: StructureData, id: string): ChainData {
  const [e, n] = id.split('.').map(Number);
  const entity = structure.big!.entities[e];
  return makeChain(id, entity.name, entity.length, 100 + e * 1000 + n);
}

export const bigChainName = (structure: StructureData, id: string) => {
  const [e, n] = id.split('.').map(Number);
  return `${structure.big!.entities[e].name} ${n}`;
};

// --- Addresses: a residue or a whole chain as the one Target shape ---

export interface Spot {
  structure: string;
  chain: string;
  /** 0-based residue; undefined: the whole chain. */
  index?: number;
}

export const keyOf = (s: Spot) => `${s.structure}|${s.chain}|${s.index ?? '*'}`;

/** selection.md's address: `A:12` is chain A, residue 12 (1-based, as people count), `A` the whole chain. */
export function targetOf(s: Spot): Target {
  return {
    structures: [s.structure],
    select: { address: s.index === undefined ? s.chain : `${s.chain}:${s.index + 1}` },
  };
}

export function spotOf(t: Target | undefined | null): Spot | undefined {
  if (!t || !('address' in t.select) || !Array.isArray(t.structures) || !t.structures.length) return undefined;
  const [chain, residue] = t.select.address.split(':');
  return { structure: t.structures[0], chain, index: residue === undefined ? undefined : Number(residue) - 1 };
}

/** Where a structure's residues sit on the fake canvas (a coil per chain), in the canvas's 600 × 400 box. */
export function dotPosition(
  structure: string,
  chainIndex: number,
  chainCount: number,
  i: number,
  length: number,
  frame = 0,
  frames = 1,
): [number, number] {
  const centers: Record<string, [number, number]> = {
    s1: [170, 220],
    s2: [440, 220],
    s3: [300, 220],
    s4: [300, 220],
  };
  const [cx, cy] = centers[structure] ?? [300, 220];
  const angle = (chainIndex / chainCount) * Math.PI * 2;
  const ox = Math.cos(angle) * (chainCount > 1 ? 52 : 0);
  const oy = Math.sin(angle) * (chainCount > 1 ? 40 : 0);
  const t = (i / length) * Math.PI * 5;
  // A frame moves the chain a little: the same residues, new places.
  const wob = frames > 1 ? Math.sin((frame / frames) * Math.PI * 2 + i / 9) * 7 : 0;
  return [
    cx + ox + Math.cos(t + chainIndex) * (34 + (i / length) * 22) + wob,
    cy + oy + (i / length - 0.5) * 150 + Math.sin(t + chainIndex) * 18 - wob * 0.5,
  ];
}

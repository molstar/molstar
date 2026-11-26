/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

// Painted thumbnails (plugin › Presets › Menu): a preset's or a style's picture for its menu row, an SVG data URL painted
// from what it shows (each component's representation type and coloring) on a schematic structure: two chains and a
// ligand. Data colors only, the same in every UI theme. A string, so it exists in Node and in a test.

/** What a thumbnail paints: a part of the schematic structure as a representation type, colored by a theme. */
export interface PaintedPart {
  readonly part: 'polymer' | 'ligand' | 'all';
  /** A representation type (`cartoon`, `ball-and-stick`, `spacefill`, `molecular-surface`, …). */
  readonly type: string;
  /** A color theme name, or a color (`#rrggbb`) for a uniform one. */
  readonly color?: string;
}

/** A style's picture: its parts, and the canvas's effects over them. */
export interface PaintedLook {
  readonly parts: readonly PaintedPart[];
  readonly outline?: boolean;
  readonly flat?: boolean;
}

// the schematic's data colors
const ChainA = '#4e79a7';
const ChainB = '#f28e2b';
const LigandC = '#59a14f';
const Grey = '#9a9a9a';
const Ink = '#262626';

const ChainPaths = [
  'M8 54 C 18 6, 40 6, 48 36 S 78 64, 92 18',
  'M10 24 q 7 -12 14 0 t 14 0 t 14 0 t 14 0 t 14 0',
] as const;
const LigandAtoms = [
  [46, 55],
  [52, 59],
  [57, 53],
  [53, 64],
] as const;

type Look = 'cartoon' | 'ball-and-stick' | 'spacefill' | 'surface';

function lookOf(type: string): Look {
  if (type.includes('surface') || type === 'gaussian-volume') return 'surface';
  if (type === 'spacefill') return 'spacefill';
  if (type === 'ball-and-stick' || type === 'line' || type === 'carbohydrate') return 'ball-and-stick';
  return 'cartoon';
}

/** A chain's color under a theme: by chain or entity each its own, element and others one color. */
function chainColor(color: string | undefined, chain: number): string {
  if (color?.startsWith('#')) return color;
  if (!color || color === 'chain-id' || color === 'entity-id' || color === 'polymer-id' || color === 'polymer-index')
    return chain === 0 ? ChainA : ChainB;
  if (color === 'element-symbol' || color === 'uniform' || color === 'illustrative') return Grey;
  // a property along the sequence: a gradient's two ends
  return chain === 0 ? '#3b6fb6' : '#d1495b';
}

function chain(look: Look, d: string, c: string, outline: boolean): string {
  const stroke = (w: number, color: string, extra = '') =>
    `<path d="${d}" fill="none" stroke="${color}" stroke-width="${w}" stroke-linecap="round" stroke-linejoin="round"${extra}/>`;
  const edge = outline ? stroke(look === 'surface' ? 13 : look === 'spacefill' ? 8.4 : 6.4, Ink) : '';
  switch (look) {
    case 'cartoon':
      return edge + stroke(4.5, c);
    case 'ball-and-stick':
      return stroke(0.9, outline ? Ink : c) + stroke(2.4, c, ' stroke-dasharray="0 3.4"');
    case 'spacefill':
      return edge + stroke(6.5, c, ' stroke-dasharray="0 2.8"');
    case 'surface':
      return edge + stroke(11, c, outline ? '' : ' opacity="0.55"') + stroke(2, c);
  }
}

function ligand(look: Look, color: string | undefined, outline: boolean): string {
  const atoms = LigandAtoms.map(([x, y], i) => {
    const r = look === 'spacefill' ? 4 : look === 'surface' ? 5 : 2.2;
    const c = color?.startsWith('#') ? color : i % 2 ? LigandC : Grey;
    const edge = outline ? ` stroke="${Ink}" stroke-width="0.9"` : '';
    const fade = look === 'surface' && !outline ? ' opacity="0.55"' : '';
    return `<circle cx="${x}" cy="${y}" r="${r}" fill="${c}"${edge}${fade}/>`;
  }).join('');
  const bonds = `<path d="M46 55 L52 59 L57 53 M52 59 L53 64" fill="none" stroke="${Ink}" stroke-width="0.9" stroke-linecap="round"/>`;
  return look === 'spacefill' || look === 'surface' ? atoms : bonds + atoms;
}

/** The inner SVG (viewBox 100 × 70) of a look. */
export function paintLook(look: PaintedLook): string {
  const outline = !!look.outline;
  return look.parts
    .map((p) => {
      const l = lookOf(p.type);
      const polymer = ChainPaths.map((d, i) => chain(l, d, chainColor(p.color, i), outline)).join('');
      if (p.part === 'ligand') return ligand(l, p.color, outline);
      return p.part === 'all' ? polymer + ligand(l, p.color, outline) : polymer;
    })
    .join('');
}

/** A look's thumbnail: an SVG data URL on a quiet ground (a flat look on a lighter one). */
export function thumbnailOf(look: PaintedLook): string {
  const ground = look.flat ? '#f4f1ea' : '#e9ebee';
  const svg = `<svg xmlns="http://www.w3.org/2000/svg" viewBox="0 0 100 70"><rect width="100" height="70" fill="${ground}"/>${paintLook(look)}</svg>`;
  return `data:image/svg+xml,${encodeURIComponent(svg)}`;
}

/** The built-in presets' pictures, by id (a pure preset's result by kind; a wrapped one's as the engine builds it). */
export const PresetLooks: Readonly<Record<string, PaintedLook>> = {
  auto: {
    parts: [
      { part: 'polymer', type: 'cartoon' },
      { part: 'ligand', type: 'ball-and-stick' },
    ],
  },
  empty: { parts: [] },
  'atomic-detail': { parts: [{ part: 'all', type: 'ball-and-stick', color: 'element-symbol' }] },
  'polymer-cartoon': { parts: [{ part: 'polymer', type: 'cartoon' }] },
  'polymer-and-ligand': {
    parts: [
      { part: 'polymer', type: 'cartoon' },
      { part: 'ligand', type: 'ball-and-stick', color: 'element-symbol' },
    ],
  },
  'protein-and-nucleic': {
    parts: [
      { part: 'polymer', type: 'cartoon' },
      { part: 'ligand', type: 'gaussian-surface' },
    ],
  },
  'coarse-surface': { parts: [{ part: 'polymer', type: 'gaussian-surface' }] },
  'molecular-surface': {
    parts: [
      { part: 'polymer', type: 'molecular-surface' },
      { part: 'ligand', type: 'ball-and-stick', color: 'element-symbol' },
    ],
  },
  illustrative: { parts: [{ part: 'all', type: 'spacefill', color: 'illustrative' }], outline: true, flat: true },
  'auto-lod': { parts: [{ part: 'polymer', type: 'gaussian-surface' }] },
  mesoscale: { parts: [{ part: 'all', type: 'spacefill' }], outline: true, flat: true },
};

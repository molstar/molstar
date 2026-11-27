/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

// Painted thumbnails (plugin › Presets › Menu): a preset's or a style's picture for its menu row, an SVG data URL painted
// from what it shows (each component's representation type and coloring) on a small reference structure: hemoglobin's
// α and β chains and their hemes, projected once. Data colors only, the same in every UI theme. A string, so it exists in Node and in a test.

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

// the data colors (chains, the ligand's elements)
const ChainA = '#4e79a7';
const ChainB = '#f28e2b';
const LigandC = '#59a14f';
const Grey = '#9a9a9a';
const Ink = '#262626';
const Elements: Readonly<Record<string, string>> = { C: Grey, N: '#3050f8', O: '#ff0d0d', FE: '#e06633' };

/**
 * The reference structure the thumbnails paint (a small real one, so each preset's look is recognisable): hemoglobin's
 * α and β chains (PDB 4HHB, A and B, every third Cα) and their hemes (every second atom), projected once on their plane
 * of largest spread into the 100 × 70 box: `x,y,z` (z: depth, -4…4, far first), a heme's atoms with their element.
 */
const ChainPoints = [
  '41,57,1 41,63,-1 38,58,-1 39,52,-2 39,50,-3 36,47,-4 27,42,-4 28,35,-3 32,34,-2 37,31,-2 41,26,-1 42,20,-1 41,19,0 34,20,1 28,20,1 24,18,0 31,14,-2 26,19,-2 27,24,-2 24,29,-1 23,35,-1 24,41,-2 27,46,-2 30,52,-1 31,56,0 28,53,1 22,51,0 18,44,1 21,41,2 25,37,3 24,30,2 35,31,3 39,31,1 43,32,0 45,35,0 44,39,-2 42,39,-3 43,37,-4 48,46,-4 52,49,-3 47,51,-2 45,52,-1 44,49,0 41,45,1 36,42,1 30,42,2 27,43,3',
  '61,14,0 55,8,-1 55,13,-2 56,16,-3 61,19,-4 66,23,-4 68,33,-4 68,40,-3 68,43,-2 65,43,-1 60,44,-1 54,48,0 60,51,1 67,51,2 73,55,1 74,59,-1 63,61,-1 61,57,-2 64,52,-2 75,51,-2 72,46,-2 71,41,-2 72,35,-1 74,29,-1 74,23,-2 71,17,-2 67,11,0 71,19,1 74,24,1 77,29,1 79,33,2 78,36,3 73,41,3 64,35,2 63,34,1 60,37,0 56,38,-1 52,36,-2 51,33,-3 53,32,-4 50,26,-4 44,23,-2 50,25,-2 56,23,-1 59,22,-1 61,22,1 63,25,2 67,28,2 70,29,3',
] as const;
const HemePoints = [
  'C24,32,0 C32,35,1 C24,33,0 C24,36,0 C23,37,0 C20,35,0 O18,33,0 C28,37,0 C31,37,0 C29,39,0 C33,39,0 C33,32,1 C30,31,1 C32,29,1 C27,30,1 C24,29,1 C26,27,1 C23,28,0 O20,27,0 N25,34,0 N30,32,1 FE27,33,1',
  'C77,38,0 C68,36,0 C76,37,0 C77,34,0 C77,33,0 C80,35,0 O82,37,0 C72,34,0 C69,33,0 C71,31,0 C67,32,0 C68,39,1 C70,40,1 C68,42,1 C73,41,1 C76,41,1 C74,44,1 C78,43,0 O80,44,0 N75,36,0 N71,38,1 FE73,37,0',
] as const;

type Point = readonly [x: number, y: number, z: number];
type Atom = readonly [element: string, x: number, y: number, z: number];

let reference: { chains: readonly Point[][]; hemes: readonly Atom[][] } | undefined;
/** The reference read once (at the first thumbnail). */
function referenceStructure() {
  reference ??= {
    chains: ChainPoints.map((c) => c.split(' ').map((t) => t.split(',').map(Number) as unknown as Point)),
    hemes: HemePoints.map((h) =>
      h.split(' ').map((t) => {
        const [, e, rest] = /^([A-Z]+)(.*)$/.exec(t)!;
        const [x, y, z] = rest.split(',').map(Number);
        return [e, x, y, z] as const;
      }),
    ),
  };
  return reference;
}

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

const circle = (x: number, y: number, r: number, fill: string, extra = '') =>
  `<circle cx="${x}" cy="${y}" r="${r}" fill="${fill}"${extra}/>`;

/** Balls far first (a spacefill's, a surface's blob): each a radius, an edge for an outline. */
function balls(
  points: readonly (readonly [x: number, y: number, z: number, color: string])[],
  r: number,
  outline: boolean,
  edge: number,
) {
  const sorted = [...points].sort((a, b) => a[2] - b[2]);
  // an outline is a silhouette: every ball once more, wider, in ink, under the colored ones
  const under = outline ? sorted.map(([x, y]) => circle(x, y, r + 0.9, Ink)).join('') : '';
  const lines = edge > 0 ? ` stroke="${Ink}" stroke-opacity="0.35" stroke-width="${edge}"` : '';
  return under + sorted.map(([x, y, , c]) => circle(x, y, r, c, lines)).join('');
}

/** A chain as its look: a ribbon through its Cαs, balls and sticks, spheres, or a surface's blob. */
function chain(look: Look, points: readonly Point[], c: string, outline: boolean): string {
  if (look === 'spacefill')
    return balls(
      points.map(([x, y, z]) => [x, y, z, c] as const),
      3.1,
      outline,
      0.4,
    );
  if (look === 'surface')
    return balls(
      points.map(([x, y, z]) => [x, y, z, c] as const),
      5.4,
      outline,
      0,
    );
  // a smooth path through the points (a quadratic through each one's midpoints)
  let d = `M${points[0][0]} ${points[0][1]}`;
  for (let i = 1; i < points.length - 1; i++) {
    const [x, y] = points[i];
    const [nx, ny] = points[i + 1];
    d += ` Q${x} ${y} ${(x + nx) / 2} ${(y + ny) / 2}`;
  }
  const last = points[points.length - 1];
  d += ` L${last[0]} ${last[1]}`;
  const stroke = (w: number, color: string) =>
    `<path d="${d}" fill="none" stroke="${color}" stroke-width="${w}" stroke-linecap="round" stroke-linejoin="round"/>`;
  if (look === 'cartoon') return (outline ? stroke(3.8, Ink) : '') + stroke(2.6, c);
  return stroke(0.7, outline ? Ink : c) + points.map(([x, y]) => circle(x, y, 1.15, c)).join('');
}

/** A heme as its look: its atoms by element (or the theme's color), bonded where they are close. */
function heme(look: Look, atoms: readonly Atom[], color: string | undefined, outline: boolean): string {
  const colorOf = (e: string) =>
    color?.startsWith('#')
      ? color
      : color === 'element-symbol'
        ? (Elements[e] ?? Grey)
        : e === 'C'
          ? LigandC
          : (Elements[e] ?? LigandC);
  const points = atoms.map(([e, x, y, z]) => [x, y, z, colorOf(e)] as const);
  if (look === 'spacefill') return balls(points, 1.9, outline, 0.3);
  if (look === 'surface') return balls(points, 2.6, outline, 0);
  let bonds = '';
  for (let i = 0; i < atoms.length; i++)
    for (let j = i + 1; j < atoms.length; j++) {
      const [, x1, y1] = atoms[i];
      const [, x2, y2] = atoms[j];
      if ((x1 - x2) ** 2 + (y1 - y2) ** 2 <= 10) bonds += `M${x1} ${y1}L${x2} ${y2}`;
    }
  const sticks = `<path d="${bonds}" fill="none" stroke="${Ink}" stroke-width="0.6" stroke-linecap="round"/>`;
  return (
    sticks +
    points.map(([x, y, , c]) => circle(x, y, 1, c, outline ? ` stroke="${Ink}" stroke-width="0.5"` : '')).join('')
  );
}

/** The inner SVG (viewBox 100 × 70) of a look: its parts painted on the reference structure. */
export function paintLook(look: PaintedLook): string {
  const outline = !!look.outline;
  const ref = referenceStructure();
  return look.parts
    .map((p) => {
      const l = lookOf(p.type);
      const polymer = ref.chains.map((points, i) => chain(l, points, chainColor(p.color, i), outline)).join('');
      const ligand = ref.hemes.map((atoms) => heme(l, atoms, p.color, outline)).join('');
      if (p.part === 'ligand') return ligand;
      return p.part === 'all' ? polymer + ligand : polymer;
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

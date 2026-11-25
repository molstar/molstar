/** @jsxImportSource @molstar/ui/dom */

/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

// The Snapshots mock's fake canvas: a drawn structure (two chains, a pocket, a ligand) that follows the camera, the
// scene's look and the `link` highlight channel, and the small pictures of the same scene a row and an archive image
// show. Drawn in the picture's own ink (data colors), as the plugin's canvas will be; the UI around it is tokens.

import type { ReadonlyState } from '@molstar/core/reactive';
import { watch } from '@molstar/ui/dom';
import type { Look, Part, View } from './snapshots-data.js';

const ink = {
  a: '#4e79a7',
  b: '#f28e2b',
  ligand: '#59a14f',
  helix: '#e15759',
  strand: '#edc948',
  coil: '#9c9c9c',
  uniform: '#8a8f98',
  residue: '#76b7b2',
  glow: '#ffd54a',
};

const pathA = 'M20 100 C 30 20, 80 20, 100 70 S 150 120, 180 50';
const pathAHelix = 'M20 100 C 30 20, 80 20, 100 70';
const pathAStrand = 'M100 70 S 150 120, 180 50';
const pathB = 'M25 40 q 12 -26 24 0 t 24 0 t 24 0 t 24 0';
const pathLid = 'M25 40 q 12 -26 24 0 t 24 0';
const ligandAtoms = [
  [92, 70],
  [98, 72],
  [104, 68],
  [100, 78],
] as const;
const residues = Array.from({ length: 7 }, (_, i) => [
  96 + 24 * Math.cos((i / 7) * Math.PI * 2),
  70 + 24 * Math.sin((i / 7) * Math.PI * 2),
]);

const stroke = (d: string, color: string, w: number, extra = '') =>
  `<path d="${d}" stroke="${color}" stroke-width="${w}" fill="none" stroke-linecap="round" stroke-linejoin="round" ${extra}/>`;

/** The picture's inner SVG for a look, the camera and the parts the `link` channel lights (a 200 × 140 box). */
export function sceneMarkup(look: Look, view: View, lit: ReadonlySet<Part> = new Set()): string {
  const chainA = (d: string, w: number, color: string) => stroke(d, color, w);
  const colorA = look.color === 'uniform' ? ink.uniform : ink.a;
  const colorB = look.color === 'uniform' ? ink.uniform : ink.b;
  const a =
    look.color === 'secondary-structure'
      ? chainA(pathA, 6, ink.coil) + chainA(pathAHelix, 6, ink.helix) + chainA(pathAStrand, 6, ink.strand)
      : chainA(pathA, 6, colorA);
  const b = look.color === 'secondary-structure' ? stroke(pathB, ink.helix, 4) : stroke(pathB, colorB, 4);
  const glow: string[] = [];
  if (lit.has('chainA') || lit.has('pocket'))
    glow.push(lit.has('chainA') ? stroke(pathA, ink.glow, 16, 'opacity="0.7"') : '');
  if (lit.has('chainB')) glow.push(stroke(pathB, ink.glow, 14, 'opacity="0.7"'));
  if (lit.has('helix')) glow.push(stroke(pathLid, ink.glow, 15, 'opacity="0.8"'));
  if (lit.has('pocket')) glow.push(`<circle cx="96" cy="70" r="26" fill="${ink.glow}" opacity="0.4"/>`);
  if (lit.has('lig'))
    for (const [x, y] of ligandAtoms) glow.push(`<circle cx="${x}" cy="${y}" r="9" fill="${ink.glow}" opacity="0.8"/>`);
  const surface = look.surface
    ? `<ellipse cx="98" cy="72" rx="74" ry="46" fill="${ink.uniform}" fill-opacity="0.28" stroke="${ink.uniform}" stroke-opacity="0.6" stroke-width="1.5"/>`
    : '';
  const dots = residues
    .map(([x, y]) => `<circle cx="${x.toFixed(1)}" cy="${y.toFixed(1)}" r="2.4" fill="${ink.residue}"/>`)
    .join('');
  const ligand = look.ligand
    ? `<g>${stroke('M92 70 L98 72 L104 68 M98 72 L100 78', ink.ligand, 2)}${ligandAtoms
        .map(([x, y]) => `<circle cx="${x}" cy="${y}" r="3.2" fill="${ink.ligand}"/>`)
        .join('')}</g>`
    : '';
  const k = view.scale;
  // Lines and atoms grow with the zoom more slowly than the picture (a camera, not a stretch).
  const sk = 1 / Math.sqrt(k);
  const inner = `${surface}${glow.join('')}${a}${b}${dots}${ligand}`
    .replace(/stroke-width="([\d.]+)"/g, (_, w) => `stroke-width="${(Number(w) * sk).toFixed(2)}"`)
    .replace(/ r="([\d.]+)"/g, (_, r) => ` r="${(Number(r) * sk).toFixed(2)}"`);
  return `<g transform="translate(100 70) scale(${k}) translate(${-view.cx} ${-view.cy})">${inner}</g>`;
}

const svgAttrs = 'viewBox="0 0 200 140" xmlns="http://www.w3.org/2000/svg"';

/** A picture of a step as a data URI (an archive's image). */
export function pictureUri(look: Look, view: View): string {
  const svg = `<svg ${svgAttrs} width="400" height="280"><rect width="200" height="140" fill="#ffffff"/>${sceneMarkup(look, view)}</svg>`;
  return `data:image/svg+xml,${encodeURIComponent(svg)}`;
}

/** The canvas: fills its box, follows the camera, the look and the highlight. */
export function FakeCanvas(props: {
  look: ReadonlyState<Look>;
  view: ReadonlyState<View>;
  lit: ReadonlyState<ReadonlySet<Part>>;
}) {
  const svg = (
    <svg
      role="img"
      aria-label="The structure"
      style="position: absolute; inset: 0; width: 100%; height: 100%; display: block;"
      viewBox="0 0 200 140"
      preserveAspectRatio="xMidYMid meet"
    />
  ) as unknown as SVGElement;
  watch([props.look, props.view, props.lit], () => {
    svg.innerHTML = sceneMarkup(props.look.value, props.view.value, props.lit.value);
  });
  return svg as unknown as HTMLElement;
}

/** An expanded row's thumbnail: the step's own picture, filling the row's media slot (64 × 44, styles §8.5). */
export function Thumb(props: { look: Look; view: View }) {
  const el = (
    <svg
      role="img"
      aria-hidden="true"
      viewBox="0 0 200 140"
      preserveAspectRatio="xMidYMid slice"
      style="display: block; width: 100%; height: 100%;"
    />
  ) as unknown as SVGElement;
  el.innerHTML = `<rect width="200" height="140" fill="#ffffff"/>${sceneMarkup(props.look, props.view)}`;
  return el;
}

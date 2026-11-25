/** @jsxImportSource @molstar/ui/dom */

/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

// The Presets mock's fake picture: the structure painted by its components' looks (data colors only), used on the fake
// canvas, under a preview, and as a preset's painted thumbnail. In the product the canvas is the plugin's and a
// thumbnail is painted from the preset's own result (presets.md, the registry).

import { derive } from '@molstar/core/reactive';
import { Show, watch } from '@molstar/ui/dom';
import { ViewHeading } from '@molstar/ui/shell/view-frame';
import { type Comp, type Look, type PresetNode, type PresetsMock, resultOf } from './presets-model.js';

// Data colors: the picture's chains, ligand and a person's own stretch.
const chainA = '#4e79a7';
const chainB = '#f28e2b';
const ligandC = '#59a14f';
const ink = '#262626';
const mineC = '#b07aa1';

const chainPaths = [
  { d: 'M8 54 C 18 6, 40 6, 48 36 S 78 64, 92 18', color: chainA },
  { d: 'M10 24 q 7 -12 14 0 t 14 0 t 14 0 t 14 0 t 14 0', color: chainB },
];
const ligandAtoms = [
  [46, 55],
  [52, 59],
  [57, 53],
  [53, 64],
] as const;
const minePath = 'M20 24 q 6 -12 12 0 t 12 0';

type Painted = Pick<Comp | PresetNode, 'key' | 'look' | 'theme'>;

function chain(look: Look, d: string, color: string): string {
  const stroke = (w: number, c: string, extra = '') =>
    `<path d="${d}" fill="none" stroke="${c}" stroke-width="${w}" stroke-linecap="round" stroke-linejoin="round" ${extra}/>`;
  switch (look) {
    case 'cartoon':
      return stroke(4.5, color);
    case 'ball-and-stick':
      return stroke(0.9, color) + stroke(2.4, color, 'stroke-dasharray="0 3.4"');
    case 'spacefill':
      return stroke(6.5, color, 'stroke-dasharray="0 2.8"');
    case 'surface':
      return stroke(11, color, 'opacity="0.55"') + stroke(2, color);
    case 'outline':
      return stroke(6.4, ink) + stroke(4, color);
  }
}

function cluster(look: Look): string {
  const atoms = ligandAtoms
    .map(([x, y], i) => {
      const r = look === 'spacefill' ? 4 : look === 'surface' ? 5 : look === 'outline' ? 2.8 : 2.2;
      const c = i % 2 ? ligandC : '#909090';
      const attrs = look === 'outline' ? ` stroke="${ink}" stroke-width="0.9"` : '';
      const fill = look === 'surface' ? ' opacity="0.55"' : '';
      return `<circle cx="${x}" cy="${y}" r="${r}" fill="${c}"${attrs}${fill}/>`;
    })
    .join('');
  const bonds = `<path d="M46 55 L52 59 L57 53 M52 59 L53 64" fill="none" stroke="${ink}" stroke-width="0.9" stroke-linecap="round"/>`;
  return look === 'spacefill' || look === 'surface' ? atoms : bonds + atoms;
}

/** The inner SVG of the picture (viewBox 100 × 70) for these components, in order. */
export function paint(items: readonly Painted[]): string {
  return items
    .map((c) => {
      if (c.key === 'ligand') return cluster(c.look);
      if (c.key === 'mine') return chain(c.look, minePath, mineC);
      return chainPaths.map((p) => chain(c.look, p.d, p.color)).join('');
    })
    .join('');
}

/** A preset's painted thumbnail: its result on a quiet ground (presets.md, a tile with a painted thumbnail). */
export function Thumb(props: { nodes: readonly PresetNode[] }) {
  const svg = (
    <svg
      viewBox="0 0 100 70"
      role="img"
      aria-label="The preset's look, painted"
      style="display: block; width: 100%; height: auto; aspect-ratio: 100 / 70;"
    />
  ) as unknown as SVGElement;
  svg.innerHTML = `<rect width="100" height="70" style="fill: var(--msui-surface-sunken)"/>${paint(props.nodes)}`;
  return svg as unknown as HTMLElement;
}

/**
 * The fake canvas: the structure as it is, or, while a pure preset rests on its row, as the preset would make it (a
 * transient overlay, never a commit: it goes when the highlight moves). A wrapped preset never draws here.
 */
export function PresetCanvas(props: { mock: PresetsMock }) {
  const { mock } = props;
  const drawn = derive([mock.comps, mock.preview], (comps, preview) => ({
    comps: preview ? resultOf(preview.def, preview.mode, comps) : comps,
    title: preview?.def.title,
  }));
  const svg = (
    <svg
      viewBox="0 0 100 70"
      data-mock="canvas"
      style="position: absolute; inset: 0; width: 100%; height: 100%; display: block;"
      preserveAspectRatio="xMidYMid meet"
    />
  ) as unknown as SVGElement;
  watch([drawn], () => {
    svg.innerHTML = paint(drawn.value.comps);
  });
  return (
    <>
      {svg}
      <Show when={derive(drawn, (d) => d.title)}>
        {(title) => (
          <div
            style="position: absolute; left: var(--msui-space-3); top: var(--msui-space-3);"
            data-mock="preview-chip"
          >
            <ViewHeading>Preview: {title}</ViewHeading>
          </div>
        )}
      </Show>
    </>
  );
}

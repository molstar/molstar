/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

// SNFG's symbols (https://www.ncbi.nlm.nih.gov/glycans/snfg.html) for the scene's sugar rows (viewer › Scene › Tree,
// SNFG symbols): drawn through ui's `Icon` as a caller's glyph, so sized as an icon (ui's styles §4.1).

import type { SnfgShape } from '@molstar/struct-plugin';
import { Icon } from '@molstar/ui/components/icon/icon';

export interface SnfgGlyphProps {
  readonly shape: SnfgShape;
  /** CSS colors: the fill, and a divided shape's second half (SNFG draws it white). */
  readonly colors: readonly string[];
  /** An accessible name (`β-D-mannose (MAN)`); without it the glyph is decorative. */
  readonly label?: string;
  /** Width and height in pixels; without it sized as an icon by its context (styles §4.1). */
  readonly size?: number;
}

type Points = readonly (readonly [number, number])[];

const star = (() => {
  const out: [number, number][] = [];
  for (let i = 0; i < 10; i++) {
    const r = i % 2 === 0 ? 9 : 3.8;
    const a = -Math.PI / 2 + (i * Math.PI) / 5;
    out.push([12 + r * Math.cos(a), 12.6 + r * Math.sin(a)]);
  }
  return out;
})();

const pentagon = (() => {
  const out: [number, number][] = [];
  for (let i = 0; i < 5; i++) {
    const a = -Math.PI / 2 + (i * 2 * Math.PI) / 5;
    out.push([12 + 8.6 * Math.cos(a), 12.8 + 8.6 * Math.sin(a)]);
  }
  return out;
})();

/** Each shape's outline on a 24 grid, and a divided shape's first (colored) part: SNFG's halves. */
const Shapes: Readonly<Record<SnfgShape, { outline: Points | 'circle'; first?: Points }>> = {
  sphere: { outline: 'circle' },
  cube: {
    outline: [
      [4, 4],
      [20, 4],
      [20, 20],
      [4, 20],
    ],
  },
  // a square split by its diagonal: the lower left colored (SNFG's hexosamines)
  'crossed-cube': {
    outline: [
      [4, 4],
      [20, 4],
      [20, 20],
      [4, 20],
    ],
    first: [
      [4, 4],
      [20, 20],
      [4, 20],
    ],
  },
  // a diamond split across: the upper half colored (SNFG's hexuronates)
  'divided-diamond': {
    outline: [
      [12, 3],
      [21, 12],
      [12, 21],
      [3, 12],
    ],
    first: [
      [12, 3],
      [21, 12],
      [3, 12],
    ],
  },
  cone: {
    outline: [
      [12, 4],
      [20, 20],
      [4, 20],
    ],
  },
  // a triangle split down: the left half colored (SNFG's deoxyhexNAcs)
  'divided-cone': {
    outline: [
      [12, 4],
      [20, 20],
      [4, 20],
    ],
    first: [
      [12, 4],
      [12, 20],
      [4, 20],
    ],
  },
  'flat-box': {
    outline: [
      [3, 8],
      [21, 8],
      [21, 16],
      [3, 16],
    ],
  },
  star: { outline: star },
  diamond: {
    outline: [
      [12, 3],
      [21, 12],
      [12, 21],
      [3, 12],
    ],
  },
  'flat-diamond': {
    outline: [
      [12, 7],
      [21, 12],
      [12, 17],
      [3, 12],
    ],
  },
  'flat-hexagon': {
    outline: [
      [3, 12],
      [7.5, 7],
      [16.5, 7],
      [21, 12],
      [16.5, 17],
      [7.5, 17],
    ],
  },
  pentagon: { outline: pentagon },
};

/** A CSS color as an attribute's value: what would end the attribute or start markup is escaped. */
const attr = (value: string) => value.replace(/&/g, '&amp;').replace(/"/g, '&quot;').replace(/</g, '&lt;');

/** A shape's markup: filled and unstroked, or (`fill` none) the outline in the glyph's `currentColor`. */
function shape(points: Points | 'circle', fill: string, outline = false): string {
  const paint = outline
    ? 'fill="none" stroke-width="1.5" stroke-linejoin="round"'
    : `fill="${attr(fill)}" stroke-width="0"`;
  if (points === 'circle') return `<circle cx="12" cy="12" r="8" ${paint}/>`;
  return `<polygon points="${points.map(([x, y]) => `${+x.toFixed(2)},${+y.toFixed(2)}`).join(' ')}" ${paint}/>`;
}

/**
 * A saccharide's SNFG symbol as an inline SVG (its shape, its colors, a divided shape in two), outlined in
 * `currentColor`; sized as an icon (ui's styles §4.1) or by `size`. The mapping from a residue to its symbol is the
 * plugin's (`SceneSaccharide`).
 */
export function SnfgGlyph(props: SnfgGlyphProps): SVGSVGElement {
  const def = Shapes[props.shape] ?? Shapes['flat-hexagon'];
  const [first, second = '#ffffff'] = props.colors;
  const fills = def.first
    ? shape(def.outline, second) + shape(def.first, first ?? second)
    : shape(def.outline, first ?? '#ffffff');
  const svg = Icon({
    name: `${fills}${shape(def.outline, 'none', true)}` as `<${string}`,
    ...(props.size !== undefined ? { size: props.size } : {}),
    ...(props.label !== undefined ? { label: props.label } : {}),
  });
  svg.dataset.snfg = props.shape;
  return svg;
}

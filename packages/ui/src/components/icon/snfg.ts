/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

import { classes } from './_generated/icon.module.css.js';

/** SNFG's symbol shapes (https://www.ncbi.nlm.nih.gov/glycans/snfg.html); `flat-hexagon` is its unknown. */
export type SnfgShape =
  | 'sphere'
  | 'cube'
  | 'crossed-cube'
  | 'divided-diamond'
  | 'cone'
  | 'divided-cone'
  | 'flat-box'
  | 'star'
  | 'diamond'
  | 'flat-diamond'
  | 'flat-hexagon'
  | 'pentagon';

export interface SnfgGlyphProps {
  readonly shape: SnfgShape;
  /** CSS colors: the fill, and a divided shape's second half (SNFG draws it white). */
  readonly colors: readonly string[];
  /** An accessible name (`β-D-mannose (MAN)`); without it the glyph is decorative. */
  readonly label?: string;
  /** Width and height in pixels; without it sized as an icon by its context (styles §4.1). */
  readonly size?: number;
}

const SVG_NS = 'http://www.w3.org/2000/svg';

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

function shape(points: Points | 'circle', fill: string): SVGElement {
  if (points === 'circle') {
    const c = document.createElementNS(SVG_NS, 'circle');
    c.setAttribute('cx', '12');
    c.setAttribute('cy', '12');
    c.setAttribute('r', '8');
    c.setAttribute('fill', fill);
    return c;
  }
  const p = document.createElementNS(SVG_NS, 'polygon');
  p.setAttribute('points', points.map(([x, y]) => `${+x.toFixed(2)},${+y.toFixed(2)}`).join(' '));
  p.setAttribute('fill', fill);
  return p;
}

/**
 * A saccharide's SNFG symbol as an inline SVG (its shape, its colors, a divided shape in two), outlined in
 * `currentColor`; sized as an icon (styles §4.1) or by `size`. The mapping from a residue to its symbol is the host's.
 */
export function SnfgGlyph(props: SnfgGlyphProps): SVGSVGElement {
  const svg = document.createElementNS(SVG_NS, 'svg');
  svg.setAttribute('viewBox', '0 0 24 24');
  svg.setAttribute('focusable', 'false');
  svg.setAttribute('class', classes.icon);
  svg.dataset.snfg = props.shape;
  if (props.size !== undefined) {
    svg.style.width = `${props.size}px`;
    svg.style.height = `${props.size}px`;
  }
  const def = Shapes[props.shape] ?? Shapes['flat-hexagon'];
  const [first, second = '#ffffff'] = props.colors;
  if (def.first) {
    svg.append(shape(def.outline, second), shape(def.first, first ?? second));
  } else svg.append(shape(def.outline, first ?? '#ffffff'));
  const outline = shape(def.outline, 'none');
  outline.setAttribute('stroke', 'currentColor');
  outline.setAttribute('stroke-width', '1.5');
  outline.setAttribute('stroke-linejoin', 'round');
  svg.append(outline);
  if (props.label !== undefined) {
    svg.setAttribute('role', 'img');
    svg.setAttribute('aria-label', props.label);
  } else svg.setAttribute('aria-hidden', 'true');
  return svg;
}

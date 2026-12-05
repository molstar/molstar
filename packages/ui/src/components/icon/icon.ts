/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

import { classes } from './_generated/icon.module.css.js';
import { LucideIcons } from './_generated/lucide.js';
import { MolecularIcons } from './molecular.js';

export type IconName = keyof typeof LucideIcons | keyof typeof MolecularIcons;

/**
 * A glyph an icon set does not have: the inner markup of an SVG on the 24x24 grid (strokes only, drawn to the rules in
 * `molecular.ts`), which starts with `<`. An extension carries its own for what it shows on the toolbar. Parsed as SVG
 * and cut to an allowlist of shapes and attributes (`appendGlyph`): code the extension ships, still never trusted markup.
 */
export type IconGlyph = `<${string}`;

/** What draws an icon: a name of the set, or a glyph of the caller's. */
export type IconRef = IconName | IconGlyph;

export interface IconProps {
  name: IconRef;
  /**
   * Width and height in pixels, overriding the context's size. Without it the icon takes `--msui-icon-size` from where
   * it sits (a button, a slot, a header), else `--msui-icon` (16px).
   */
  size?: number;
  /** An accessible name; without it the icon is decorative (`aria-hidden`). */
  label?: string;
  class?: string;
}

const SVG_NS = 'http://www.w3.org/2000/svg';

const markups: Readonly<Record<string, string>> = { ...LucideIcons, ...MolecularIcons };
const templates = new Map<string, SVGSVGElement>();

/** The shapes a glyph may draw: no script, image, foreignObject, use, style or text. */
const GlyphElements: ReadonlySet<string> = new Set([
  'path',
  'rect',
  'circle',
  'ellipse',
  'line',
  'polyline',
  'polygon',
  'g',
]);
/** What a shape of a glyph may say: geometry and the stroke (no href, no style, no `on*` handler). */
const GlyphAttributes: ReadonlySet<string> = new Set([
  'd',
  'x',
  'y',
  'width',
  'height',
  'rx',
  'ry',
  'cx',
  'cy',
  'r',
  'x1',
  'y1',
  'x2',
  'y2',
  'points',
  'transform',
  'fill',
  'stroke-width',
  'stroke-linecap',
  'stroke-linejoin',
  'stroke-miterlimit',
  'opacity',
]);

/** A glyph's shapes, parsed as an SVG document and copied only as far as the allowlists reach; anything else throws. */
function appendGlyph(svg: SVGSVGElement, glyph: string): void {
  let doc: Document;
  try {
    doc = new DOMParser().parseFromString(`<svg xmlns="${SVG_NS}">${glyph}</svg>`, 'image/svg+xml');
  } catch (e) {
    throw new Error(`Invalid icon glyph "${glyph}": ${e instanceof Error ? e.message : e}`);
  }
  if (doc.getElementsByTagName('parsererror').length > 0)
    throw new Error(`Invalid icon glyph "${glyph}": not well-formed`);
  const copy = (from: Element, into: Element) => {
    for (const child of Array.from(from.children)) {
      if (child.namespaceURI !== SVG_NS || !GlyphElements.has(child.localName)) {
        throw new Error(`Invalid icon glyph: <${child.localName}> is not allowed (${[...GlyphElements].join(', ')})`);
      }
      const node = document.createElementNS(SVG_NS, child.localName);
      for (const attr of Array.from(child.attributes)) {
        if (attr.namespaceURI !== null || !GlyphAttributes.has(attr.name)) {
          throw new Error(`Invalid icon glyph: "${attr.name}" is not allowed on <${child.localName}>`);
        }
        node.setAttribute(attr.name, attr.value);
      }
      copy(child, node);
      into.append(node);
    }
  };
  copy(doc.documentElement, svg);
}

/** The icon's parsed `<svg>`, created once per name or glyph; `Icon` clones it. */
function template(name: IconRef): SVGSVGElement {
  let svg = templates.get(name);
  if (svg) return svg;
  const glyph = typeof name === 'string' && name.startsWith('<');
  const markup = glyph || typeof name !== 'string' || !Object.hasOwn(markups, name) ? undefined : markups[name];
  if (!glyph && markup === undefined) throw new Error(`Unknown icon "${String(name)}"`);
  svg = document.createElementNS(SVG_NS, 'svg');
  svg.setAttribute('viewBox', '0 0 24 24');
  svg.setAttribute('fill', 'none');
  svg.setAttribute('stroke', 'currentColor');
  svg.setAttribute('stroke-width', '2');
  svg.setAttribute('stroke-linecap', 'round');
  svg.setAttribute('stroke-linejoin', 'round');
  svg.setAttribute('focusable', 'false');
  if (glyph) appendGlyph(svg, name);
  else svg.innerHTML = markup!;
  templates.set(name, svg);
  return svg;
}

/**
 * A stroke icon (Lucide, a molecular glyph or a glyph of the caller's) in `currentColor`, sized by its context
 * (styles §4.1) or `size`. A glyph keeps only shapes and their geometry and stroke attributes; others throw.
 */
export function Icon(props: IconProps): SVGSVGElement {
  const svg = template(props.name).cloneNode(true) as SVGSVGElement;
  // Sized by where it sits (styles §4.1: `--msui-icon-size`, set by a button, a slot, a header); `size` overrides it.
  if (props.size !== undefined) {
    svg.style.width = `${props.size}px`;
    svg.style.height = `${props.size}px`;
  }
  svg.setAttribute('class', props.class ? `${classes.icon} ${props.class}` : classes.icon);
  if (props.label !== undefined) {
    svg.setAttribute('role', 'img');
    svg.setAttribute('aria-label', props.label);
  } else {
    svg.setAttribute('aria-hidden', 'true');
  }
  return svg;
}

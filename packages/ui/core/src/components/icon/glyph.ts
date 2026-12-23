/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

// One icon by itself (styles §4.1): a glyph's markup as an `<svg>`, with no set of icons behind it. `Icon` draws by name
// and brings the set; a page that shows an icon or two imports each (`components/icon/lucide/<name>`) and draws it here.

import type { IconGlyph } from '../../icons.js';
import { classes } from './_generated/icon.module.css.js';

/** How an icon is drawn, whatever it is. */
export interface IconLook {
  /**
   * Width and height in pixels, overriding the context's size. Without it the icon takes `--msui-icon-size` from where
   * it sits (a button, a slot, a header), else `--msui-icon` (16px).
   */
  size?: number;
  /** An accessible name; without it the icon is decorative (`aria-hidden`). */
  label?: string;
  class?: string;
}

export interface GlyphProps extends IconLook {
  /** Markup on the 24-unit grid: an icon of the set imported by itself, or the caller's own. */
  glyph: IconGlyph;
}

const SVG_NS = 'http://www.w3.org/2000/svg';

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

/** An `<svg>` a stroke icon's shapes go into. */
export function strokeSvg(): SVGSVGElement {
  const svg = document.createElementNS(SVG_NS, 'svg');
  svg.setAttribute('viewBox', '0 0 24 24');
  svg.setAttribute('fill', 'none');
  svg.setAttribute('stroke', 'currentColor');
  svg.setAttribute('stroke-width', '2');
  svg.setAttribute('stroke-linecap', 'round');
  svg.setAttribute('stroke-linejoin', 'round');
  svg.setAttribute('focusable', 'false');
  return svg;
}

/** The parsed `<svg>` by a glyph's markup. */
const templates = new Map<string, SVGSVGElement>();

/** A copy of a drawn icon with its look: its class, its size (else its context's, styles §4.1), its name. */
export function withLook(template: SVGSVGElement, look: IconLook): SVGSVGElement {
  const svg = template.cloneNode(true) as SVGSVGElement;
  if (look.size !== undefined) {
    svg.style.width = `${look.size}px`;
    svg.style.height = `${look.size}px`;
  }
  svg.setAttribute('class', look.class ? `${classes.icon} ${look.class}` : classes.icon);
  if (look.label !== undefined) {
    svg.setAttribute('role', 'img');
    svg.setAttribute('aria-label', look.label);
  } else {
    svg.setAttribute('aria-hidden', 'true');
  }
  return svg;
}

/**
 * One icon from its markup, in `currentColor`: `<Glyph glyph={lucideEye} />`, or `Glyph({ glyph: lucideEye })` where there
 * is no JSX: it gives the element. It keeps only shapes and their geometry and stroke attributes; others throw.
 */
export function Glyph(props: GlyphProps): SVGSVGElement {
  let svg = templates.get(props.glyph);
  if (!svg) {
    svg = strokeSvg();
    appendGlyph(svg, props.glyph);
    templates.set(props.glyph, svg);
  }
  return withLook(svg, props);
}

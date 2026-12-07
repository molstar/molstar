/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

import { type IconGlyph, type IconName, registeredIcon, reserveIconNames } from '../../icons.js';
import { classes } from './_generated/icon.module.css.js';
import { LucideIcons } from './_generated/lucide.js';

export { type AppIconNames, type IconGlyph, type IconName, registerIcons } from '../../icons.js';

/** The library's own mark (styles §4.1): the outline of Mol*'s eight-armed star, sharp corners as in the logo. */
const LibraryIcons = {
  molstar:
    '<path stroke-linejoin="miter" d="M10.07 3.1h3.86v4.24l3-3 2.73 2.73-3 3h4.24v3.86h-4.24l3 3-2.73 2.73-3-3v4.24h-3.86v-4.24l-3 3-2.73-2.73 3-3H3.1v-3.86h4.24l-3-3 2.73-2.73 3 3z"/>',
} as const;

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

const markups: Readonly<Record<string, string>> = { ...LucideIcons, ...LibraryIcons };
reserveIconNames(Object.keys(markups));
/** The parsed `<svg>` by a name of the set or by a glyph's markup (a caller's, or an app's registered one). */
const templates = new Map<string, SVGSVGElement>();
/** The unknown names already warned about (`Icon` draws `circle-help` for them). */
const warnedUnknown = new Set<string>();
/** What an unknown name draws. */
const UnknownIcon = 'circle-help';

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

/**
 * The icon's parsed `<svg>`, created once per name or glyph; `Icon` clones it. A name not in the set nor registered
 * draws `circle-help`, warned once a name: an app that forgot to register still draws.
 */
function template(ref: IconRef): SVGSVGElement {
  const isString = typeof ref === 'string';
  const inSet = isString && Object.hasOwn(markups, ref);
  // an app's glyph is cached by its markup, so a name removed and registered again draws what it names now
  const key: unknown = isString && !inSet && !ref.startsWith('<') ? (registeredIcon(ref) ?? ref) : ref;
  let svg = templates.get(key as string);
  if (svg) return svg;
  const glyph = typeof key === 'string' && key.startsWith('<') ? key : undefined;
  const markup = inSet ? markups[ref] : undefined;
  if (glyph === undefined && markup === undefined) {
    const name = String(ref);
    if (!warnedUnknown.has(name)) {
      warnedUnknown.add(name);
      console.warn(`Unknown icon "${name}": drawn as "${UnknownIcon}" (register an app's glyphs with registerIcons)`);
    }
    return template(UnknownIcon);
  }
  svg = document.createElementNS(SVG_NS, 'svg');
  svg.setAttribute('viewBox', '0 0 24 24');
  svg.setAttribute('fill', 'none');
  svg.setAttribute('stroke', 'currentColor');
  svg.setAttribute('stroke-width', '2');
  svg.setAttribute('stroke-linecap', 'round');
  svg.setAttribute('stroke-linejoin', 'round');
  svg.setAttribute('focusable', 'false');
  if (glyph !== undefined) appendGlyph(svg, glyph);
  else svg.innerHTML = markup!;
  templates.set(key as string, svg);
  return svg;
}

/**
 * A stroke icon (Lucide, the library's mark, an app's registered glyph or a glyph of the caller's) in `currentColor`,
 * sized by its context (styles §4.1) or `size`. A glyph keeps only shapes and their geometry and stroke attributes;
 * others throw.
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

/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

import { type IconGlyph, type IconName, registeredIcon, reserveIconNames } from '../../icons.js';
import { LucideIcons } from './_generated/lucide.js';
import { Glyph, type IconLook, strokeSvg, withLook } from './glyph.js';

export { type AppIconNames, type IconGlyph, type IconName, registerIcons } from '../../icons.js';

/** What draws an icon: a name of the set, or a glyph of the caller's. */
export type IconRef = IconName | IconGlyph;

export interface IconProps extends IconLook {
  name: IconRef;
}

const markups: Readonly<Record<string, string>> = LucideIcons;
reserveIconNames(Object.keys(markups));
/** The parsed `<svg>` by a name of the set. */
const templates = new Map<string, SVGSVGElement>();
/** The unknown names already warned about (`Icon` draws `circle-help` for them). */
const warnedUnknown = new Set<string>();
/** What an unknown name draws. */
const UnknownIcon = 'circle-help';

/** An icon of the set, parsed once a name. */
function ofSet(name: string): SVGSVGElement {
  let svg = templates.get(name);
  if (!svg) {
    svg = strokeSvg();
    svg.innerHTML = markups[name];
    templates.set(name, svg);
  }
  return svg;
}

/**
 * A stroke icon by name (Lucide's, the library's mark, an app's registered glyph) or a glyph of the caller's, in
 * `currentColor`, sized by its context (styles §4.1) or `size`. A name not in the set nor registered draws `circle-help`,
 * warned once a name: an app that forgot to register still draws. A name can be any of the set, so this loads the whole
 * set; `Glyph` (`glyph.ts`) draws one icon without it.
 */
export function Icon(props: IconProps): SVGSVGElement {
  const { name } = props;
  if (Object.hasOwn(markups, name)) return withLook(ofSet(name), props);
  // an app's glyph is found by its markup, so a name removed and registered again draws what it names now
  const glyph = String(name).startsWith('<') ? (name as IconGlyph) : registeredIcon(name);
  if (glyph !== undefined) return Glyph({ ...props, glyph });
  if (!warnedUnknown.has(name)) {
    warnedUnknown.add(name);
    console.warn(`Unknown icon "${name}": drawn as "${UnknownIcon}" (register an app's glyphs with registerIcons)`);
  }
  return withLook(ofSet(UnknownIcon), props);
}

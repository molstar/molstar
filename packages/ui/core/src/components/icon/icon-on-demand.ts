/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

// An icon by name or glyph without the set (styles §4.1), for a part whose `icon` may be any name and that a small page
// takes alone (a button, a tree): `Icon` with the set, 23 kB, is `icon.ts`. A name of the set draws at once where
// anything of the page has it (`Icon`, `set.ts`), else the set loads when a name first needs it.

import { derive, isState } from '@molstar/core/reactive';
import type { Child } from '../../dom/jsx-types.js';
import { type IconGlyph, type IconName, registeredIcon } from '../../icons.js';
import { LoadOnce } from '../../load-once.js';
import { Glyph, type IconLook, strokeSvg, withLook } from './glyph.js';

/** What draws an icon: a name of the set, or a glyph of the caller's. */
export type IconRef = IconName | IconGlyph;

/**
 * What a part's `icon` takes: a name or a glyph, drawn here, a state of one (`iconOf` follows it), or a node of the
 * caller's; a string of no icon is none.
 */
export type IconOrNode = IconRef | Exclude<Child, string>;

export interface IconProps extends IconLook {
  name: IconRef;
}

/** The set's markup by name, once it is here. */
let markups: Readonly<Record<string, string>> | undefined;
/** The set's module, for a page that did not import it; a load that fails is warned once, the next icon asks again. */
const setModule = new LoadOnce(() =>
  import('./set.js').catch((e) => {
    console.warn('The icons did not load', e);
    throw e;
  }),
);
/** The icons drawn as their box, for the set to fill however it comes; held weakly, as one may be gone before it does. */
let waiting: { readonly svg: WeakRef<SVGSVGElement>; readonly name: string }[] = [];
/** The parsed `<svg>` by a name of the set. */
const templates = new Map<string, SVGSVGElement>();
/** The unknown names already warned about (`Icon` draws `circle-help` for them). */
const warnedUnknown = new Set<string>();
/** What an unknown name draws. */
const UnknownIcon = 'circle-help';

/** The set's icons (`set.ts` gives them as it loads): the boxes are filled, and from now on every name draws at once. */
export function provideIconSet(set: Readonly<Record<string, string>>): void {
  if (markups) return;
  markups = set;
  const boxes = waiting;
  waiting = [];
  for (const { svg, name } of boxes) {
    const box = svg.deref();
    if (!box) continue;
    try {
      // as it would be drawn now: an app may have registered the name since
      box.append(...IconOnDemand({ name: name as IconName }).childNodes);
    } catch (e) {
      // an app's glyph that is refused: its own box stays empty, not the others'
      console.warn(`The icon "${name}" is not drawn`, e);
    }
  }
}

/** An icon of the set, parsed once a name; one of no name of it is `circle-help`, warned once a name. */
function ofSet(set: Readonly<Record<string, string>>, name: string): SVGSVGElement {
  if (!Object.hasOwn(set, name)) {
    if (!warnedUnknown.has(name)) {
      warnedUnknown.add(name);
      console.warn(`Unknown icon "${name}": drawn as "${UnknownIcon}" (register an app's glyphs with registerIcons)`);
    }
    name = UnknownIcon;
  }
  let svg = templates.get(name);
  if (!svg) {
    svg = strokeSvg();
    svg.innerHTML = set[name];
    templates.set(name, svg);
  }
  return svg;
}

/** A name's icon while the set is on its way: its box, at its size and with its name, the shapes put in as it comes. */
function later(props: IconProps): SVGSVGElement {
  const svg = withLook(strokeSvg(), props);
  waiting.push({ svg: new WeakRef(svg), name: String(props.name) });
  setModule.load().catch(() => {});
  return svg;
}

/**
 * `Icon`, not bringing the set: a name of the set draws at once where the set is there or the name registered
 * (`registerIcons`), else its box, the shapes as the set comes.
 */
export function IconOnDemand(props: IconProps): SVGSVGElement {
  const { name } = props;
  // an app's glyph goes before the set's of its name, so what is drawn does not depend on whether the set is here; it
  // is found by its markup, so a name removed and registered again draws what it names now
  const glyph = String(name).startsWith('<') ? (name as IconGlyph) : registeredIcon(name);
  if (glyph !== undefined) return Glyph({ ...props, glyph });
  return markups ? withLook(ofSet(markups, name), props) : later(props);
}

/** A part's `icon` as its slot draws it: a name or a glyph as its icon, a state of them as it moves, a node as it is. */
export function iconOf(icon: IconOrNode): Child {
  if (typeof icon === 'string') return IconOnDemand({ name: icon as IconRef });
  return isState(icon) ? derive(icon, (i) => iconOf(i as IconOrNode)) : icon;
}

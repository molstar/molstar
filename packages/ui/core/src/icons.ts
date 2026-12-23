/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

// The icon names and an app's named glyphs (styles §4.1), headless: no DOM, no markup of the set, so a headless host
// (a plugin whose commands carry icon names) registers its glyphs without loading a view; `Icon`
// (`components/icon/icon.ts`) reads them when it draws.

import type { LucideName } from './icons/_generated/names.js';

/**
 * The names an app registers (`registerIcons`), as keys of this interface the app augments, so a registered name
 * type-checks and a misspelt one does not: `declare module '@molstar/ui/icons' { interface AppIconNames { 'my-glyph':
 * true } }`.
 */
export interface AppIconNames {}

/**
 * A name `Icon` draws: Lucide's, or one an app registered.
 */
export type IconName = LucideName | keyof AppIconNames;

/**
 * A glyph an icon set does not have: the inner markup of an SVG on the 24x24 grid (strokes only, drawn to the rule for
 * an app's glyphs, styles §4.1), which starts with `<`. An extension carries its own for what it shows on the toolbar.
 * Parsed as SVG and cut to an allowlist of shapes and attributes when drawn: code the app ships, still never trusted
 * markup.
 */
export type IconGlyph = `<${string}`;

/** The glyphs apps registered, by name. */
const registered = new Map<string, IconGlyph>();
/** What `Icon`'s own set draws (Lucide's), by name, once it has loaded. */
let reserved: ReadonlyMap<string, string> = new Map();

const taken = (name: string) => console.warn(`registerIcons: the icon "${name}" is taken; the first kept`);

/**
 * An app's named glyphs, once at its composition: `Icon` draws them by name. A name the set or another registration
 * already has is warned and the first kept; the same glyph under the same name again is a no-op (an app composed twice
 * on a page). A page with a few of the set's icons registers those (`{ 'undo-2': lucideUndo2 }`): they draw at once and
 * the set is never loaded. Returns what removes the names this call added (a test that registers its own restores: files
 * share their worker's registry).
 */
export function registerIcons(glyphs: Readonly<Record<string, IconGlyph>>): () => void {
  const added: string[] = [];
  for (const [name, glyph] of Object.entries(glyphs)) {
    if (registered.get(name) === glyph || reserved.get(name) === glyph) continue;
    if (reserved.has(name) || registered.has(name)) {
      taken(name);
      continue;
    }
    registered.set(name, glyph);
    added.push(name);
  }
  return () => {
    for (const name of added) registered.delete(name);
  };
}

/** The glyph an app registered under `name`, if any. */
export function registeredIcon(name: string): IconGlyph | undefined {
  return registered.get(name);
}

/**
 * `Icon`'s own set, by name (its module calls this when it loads): a registration of one of its names is dropped, the
 * set's kept, and warned unless it is the same glyph; also one made before the set loaded.
 */
export function reserveIcons(set: Readonly<Record<string, string>>): void {
  reserved = new Map(Object.entries(set));
  for (const [name, markup] of reserved) {
    const glyph = registered.get(name);
    if (glyph === undefined) continue;
    registered.delete(name);
    if (glyph !== markup) taken(name);
  }
}

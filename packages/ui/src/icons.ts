/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

// The icon names and an app's named glyphs (styles §4.1), headless: no DOM, no markup of the set, so a headless host
// (a plugin whose commands carry icon names) registers its glyphs without loading a view; `Icon`
// (`components/icon/icon.ts`) reads them when it draws.

import type { LucideIcons } from './components/icon/_generated/lucide.js';

/**
 * The names an app registers (`registerIcons`), as keys of this interface the app augments, so a registered name
 * type-checks and a misspelt one does not: `declare module '@molstar/ui/icons' { interface AppIconNames { 'my-glyph':
 * true } }`.
 */
export interface AppIconNames {}

/**
 * A name `Icon` draws: Lucide's, the library's mark (`molstar`: Mol*'s brand, the rail's default), or one an app
 * registered.
 */
export type IconName = keyof typeof LucideIcons | 'molstar' | keyof AppIconNames;

/**
 * A glyph an icon set does not have: the inner markup of an SVG on the 24x24 grid (strokes only, drawn to the rule for
 * an app's glyphs, styles §4.1), which starts with `<`. An extension carries its own for what it shows on the toolbar.
 * Parsed as SVG and cut to an allowlist of shapes and attributes when drawn: code the app ships, still never trusted
 * markup.
 */
export type IconGlyph = `<${string}`;

/** The glyphs apps registered, by name. */
const registered = new Map<string, IconGlyph>();
/** The names `Icon`'s own set draws (Lucide's, the mark), once its module has loaded. */
const reserved = new Set<string>();

const taken = (name: string) => console.warn(`registerIcons: the icon "${name}" is taken; the first kept`);

/**
 * An app's named glyphs, once at its composition: `Icon` draws them by name. A name the set or another registration
 * already has is warned and the first kept; the same glyph under the same name again is a no-op (an app composed twice
 * on a page). Returns what removes the names this call added (a test that registers its own restores: files share
 * their worker's registry).
 */
export function registerIcons(glyphs: Readonly<Record<string, IconGlyph>>): () => void {
  const added: string[] = [];
  for (const [name, glyph] of Object.entries(glyphs)) {
    if (registered.get(name) === glyph) continue;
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
 * The names of `Icon`'s own set (its module calls this when it loads): a registration of one of them is warned and
 * dropped, the set's kept (the set came first), also one made before the set loaded.
 */
export function reserveIconNames(names: Iterable<string>): void {
  for (const name of names) {
    reserved.add(name);
    if (registered.delete(name)) taken(name);
  }
}

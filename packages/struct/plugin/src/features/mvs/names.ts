/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

// The names a MolViewSpec document uses that the runtime leaves to the app (plugin › Loading › MolViewSpec): the color
// themes its representations name by `molstar_color_theme_name`, registered through the look before the load
// (plugin › Themes › On demand).

/** Every `molstar_color_theme_name` a document holds: its snapshots' trees and their animations, at any depth. */
export function colorThemeNamesOf(data: unknown): string[] {
  const out = new Set<string>();
  const visit = (v: unknown) => {
    if (!v || typeof v !== 'object') return;
    if (Array.isArray(v)) {
      for (const x of v) visit(x);
      return;
    }
    for (const [k, x] of Object.entries(v)) {
      if (k === 'molstar_color_theme_name' && typeof x === 'string') out.add(x);
      else visit(x);
    }
  };
  visit(data);
  return [...out];
}

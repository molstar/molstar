/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

// The names a MolViewSpec document uses that the runtime leaves to the app (plugin › Loading › MolViewSpec): the color
// themes its color nodes name by `molstar_color_theme_name`, a structure's or, under a `volume_representation`, a
// volume's; registered through the look before the load (plugin › Themes › On demand).

import type { LookNames } from '../look/lazy.js';

/** Every `ref` a document holds, at any depth: its nodes' own, and those its values name. */
export function refsOf(data: unknown): Set<string> {
  const refs = new Set<string>();
  const visit = (v: unknown) => {
    if (!v || typeof v !== 'object') return;
    if (Array.isArray(v)) return v.forEach(visit);
    for (const [k, x] of Object.entries(v)) {
      if (k === 'ref' && typeof x === 'string') refs.add(x);
      else visit(x);
    }
  };
  visit(data);
  return refs;
}

/** Every `molstar_color_theme_name` a document holds, by scope: its snapshots' trees and animations, at any depth. */
export function themeNamesOf(data: unknown): LookNames {
  const structure = new Set<string>();
  const volume = new Set<string>();
  const visit = (v: unknown, inVolume: boolean) => {
    if (!v || typeof v !== 'object') return;
    if (Array.isArray(v)) {
      for (const x of v) visit(x, inVolume);
      return;
    }
    const here = inVolume || (v as { kind?: unknown }).kind === 'volume_representation';
    for (const [k, x] of Object.entries(v)) {
      if (k === 'molstar_color_theme_name' && typeof x === 'string') (here ? volume : structure).add(x);
      else visit(x, here);
    }
  };
  visit(data, false);
  return { colorThemes: [...structure], volumeColorThemes: [...volume] };
}

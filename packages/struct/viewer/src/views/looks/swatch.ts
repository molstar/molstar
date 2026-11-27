/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

// A color theme's swatch (viewer › Looks › Swatches): what it applies on a structure. Its legend (`ThemeInfo.legend`,
// the source the legends read, plugin › Themes › Legends) says what it is: a table's categories are painted as bands of
// the colors it gives what is drawn (Element symbol: the present elements' colors, the carbons' as its params give
// them; Chain ID: the chains'), most drawn first; a gradient's ramp as a gradient; a theme with no legend from its
// strip. Why the colors given over the table's: a theme's params (carbon by chain, a palette) color what its table does
// not list. A theme that needs data to color (EC-312: never fetched for a swatch) paints its table. The Color by tiles
// and the inspector's swatches paint with it.

import type { Ref, StructPlugin } from '@molstar/struct-plugin';

/** At most this many colors paint a swatch: a strip of 512 samples or a long table reads the same. */
export const SwatchStops = 16;

export const hex = (c: number) => `#${c.toString(16).padStart(6, '0')}`;

/** A sample of `colors`, in order, at most `SwatchStops`. */
export function sampledStops(colors: readonly number[]): string[] {
  if (colors.length <= SwatchStops) return colors.map(hex);
  const out: string[] = [];
  for (let i = 0; i < SwatchStops; i++)
    out.push(hex(colors[Math.floor((i * (colors.length - 1)) / (SwatchStops - 1))]));
  return out;
}

export interface ThemeSwatch {
  readonly colors: readonly string[];
  /** A table's categories side by side (ui's `SwatchOption.bands`), not a scale. */
  readonly bands: boolean;
  /** `placeholder`: nothing to paint without data it would fetch (EC-312). */
  readonly state: 'ready' | 'placeholder';
  readonly needs?: string;
}

/** The distinct colors of a sample, the most frequent first, at most `SwatchStops`. */
export function distinctStops(colors: readonly number[]): string[] {
  const counts = new Map<number, number>();
  for (const c of colors) counts.set(c, (counts.get(c) ?? 0) + 1);
  return [...counts]
    .sort((a, b) => b[1] - a[1])
    .slice(0, SwatchStops)
    .map(([c]) => hex(c));
}

/**
 * `theme` as it applies on `structure` (with `params`, else as color-by applies it), over what `drawn` draws (a
 * representation's nodes; none: the structure).
 */
export async function themeSwatch(
  plugin: Pick<StructPlugin, 'models'>,
  structure: Ref,
  theme: string,
  options: { readonly params?: object; readonly drawn?: readonly Ref[] } = {},
): Promise<ThemeSwatch> {
  const themes = plugin.models.themes;
  const p = await themes.preview(structure, {
    kind: 'color',
    name: theme,
    ...(options.params ? { params: options.params } : {}),
  });
  // a lazy theme is loaded by the preview: its legend after
  const info = themes.catalog.value.find((i) => i.name === theme);
  const target = { structures: [structure], ...(options.drawn ? { drawn: options.drawn } : {}) };
  const legend = info?.legend(target, options.params);
  if (p.state === 'ready') {
    if (legend?.kind === 'categorical') {
      const colors = distinctStops(p.colors);
      return { colors, bands: colors.length > 1, state: 'ready' };
    }
    if (legend?.kind === 'gradient' && legend.items.length > 1)
      return { colors: legend.items.slice(0, SwatchStops).map((i) => hex(i.color)), bands: false, state: 'ready' };
    return { colors: sampledStops(p.colors), bands: false, state: 'ready' };
  }
  // nothing drawn to sample without its data: the table, as the legend reads it
  if (legend?.items.length) {
    const colors = legend.items.slice(0, SwatchStops).map((i) => hex(i.color));
    return { colors, bands: legend.kind === 'categorical' && colors.length > 1, state: 'ready' };
  }
  return { colors: [], bands: false, state: 'placeholder', ...(p.needs ? { needs: p.needs } : {}) };
}

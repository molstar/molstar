/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

// A color theme's swatch (viewer › Looks › Swatches): what it applies to what is drawn, from the source the legends read
// (`ThemeInfo.legend`, plugin › Themes › Legends: the theme as color-by applies it, its table cut to what is drawn). A
// table's entries are bands (Element symbol: the drawn elements', a single Zn too; Chain ID: the drawn chains'), a
// gradient's ramp a gradient; element symbol's carbon band is its carbon theme's own swatch (carbon by chain: the drawn
// chains'), as the theme colors carbons by it. Only a theme with no legend is painted from its strip (`themes.preview`, a
// strided sample: a rare element can be missed). Legends are cached by the plugin, the structure's and the drawn nodes'
// versions, the theme, its params and the palette. The Color by tiles and the inspector's swatches paint with it.

import { hashMurmur32o } from '@molstar/core/data/util/hash-functions';
import { ParamDefinition as PD } from '@molstar/core/util/param-definition';
import type { Ref, StructPlugin } from '@molstar/struct-plugin';
import type { Legend } from '@molstar/struct-plugin/features/look/themes';
import { hexOf as hex } from '../volume/volume-words.js';

export { hex };

/** At most this many colors paint a swatch: a strip of 512 samples or a long table reads the same. */
export const SwatchStops = 16;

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
  /** `placeholder`: nothing to paint (no legend, and a strip that needs data it would fetch: EC-312). */
  readonly state: 'ready' | 'placeholder';
  readonly needs?: string;
}

type Plugin = Pick<StructPlugin, 'models'>;
interface SwatchOptions {
  readonly params?: object;
  readonly drawn?: readonly Ref[];
}

/** Legends kept per plugin, least recent dropped past `LegendCacheSize`. */
const Legends = new WeakMap<object, Map<string, Legend | undefined>>();
const LegendCacheSize = 256;

/** The palette in effect (the look's), when composed: a legend without params depends on it. */
function paletteOf(plugin: Plugin): unknown {
  return (plugin.models as { looks?: { palette: { value: unknown } } }).looks?.palette.value;
}

/** `theme`'s legend over what `drawn` draws, cached by the data's versions, the theme, its params and the palette. */
export function cachedLegend(
  plugin: Plugin,
  structure: Ref,
  theme: string,
  options: SwatchOptions = {},
): Legend | undefined {
  const { scene, themes } = plugin.models;
  const info = themes.catalog.value.find((i) => i.name === theme);
  if (!info) return undefined;
  const versions = [structure, ...(options.drawn ?? [])].map((r) => `${r}@${scene.get(r)?.version}`).join(',');
  const key = `${versions}|${theme}|${hashMurmur32o(options.params ?? {})}|${JSON.stringify(paletteOf(plugin) ?? '')}|${themes.catalog.value.length}|${scene.roots.value.length}`;
  let cache = Legends.get(plugin);
  if (!cache) Legends.set(plugin, (cache = new Map()));
  if (cache.has(key)) {
    const hit = cache.get(key);
    cache.delete(key);
    cache.set(key, hit);
    return hit;
  }
  const legend = info.legend(
    { structures: [structure], ...(options.drawn ? { drawn: options.drawn } : {}) },
    options.params,
  );
  cache.set(key, legend);
  while (cache.size > LegendCacheSize) cache.delete(cache.keys().next().value!);
  return legend;
}

/** Element symbol's carbon theme and its params (the theme's default where `params` names none). */
function carbonOf(plugin: Plugin, structure: Ref, params: object | undefined) {
  const info = plugin.models.themes.catalog.value.find((i) => i.name === 'element-symbol');
  const defaults = info
    ? (PD.getDefaultValues(info.params({ structures: [structure] })) as Record<string, unknown>)
    : {};
  const carbon = ((params as Record<string, unknown> | undefined)?.carbonColor ?? defaults.carbonColor) as
    | { name: string; params?: object }
    | undefined;
  return carbon && carbon.name !== 'element-symbol' ? carbon : undefined;
}

/**
 * `theme` as it applies on `structure` (with `params`, else as color-by applies it), over what `drawn` draws (a
 * representation's nodes; none: the structure).
 */
export async function themeSwatch(
  plugin: Plugin,
  structure: Ref,
  theme: string,
  options: SwatchOptions = {},
): Promise<ThemeSwatch> {
  const themes = plugin.models.themes;
  // a lazy theme loaded first: its legend after
  await themes.ensure(theme);
  const legend = cachedLegend(plugin, structure, theme, options);
  if (legend?.items.length) {
    let colors = legend.items.map((i) => hex(i.color));
    const carbon = theme === 'element-symbol' ? carbonOf(plugin, structure, options.params) : undefined;
    const at = carbon ? legend.items.findIndex((i) => i.label.toUpperCase() === 'C') : -1;
    if (carbon && at >= 0) {
      // carbons are colored by the carbon theme: its own swatch in the carbon's band
      const own = await themeSwatch(plugin, structure, carbon.name, {
        ...(carbon.params ? { params: carbon.params } : {}),
        ...(options.drawn ? { drawn: options.drawn } : {}),
      });
      if (own.colors.length) colors = [...colors.slice(0, at), ...own.colors, ...colors.slice(at + 1)];
    }
    colors = colors.slice(0, SwatchStops);
    return {
      colors,
      bands: legend.kind === 'categorical' && colors.length > 1,
      state: 'ready',
    };
  }
  const p = await themes.preview(structure, {
    kind: 'color',
    name: theme,
    ...(options.params ? { params: options.params } : {}),
  });
  return p.state === 'ready'
    ? { colors: sampledStops(p.colors), bands: false, state: 'ready' }
    : { colors: [], bands: false, state: 'placeholder', ...(p.needs ? { needs: p.needs } : {}) };
}

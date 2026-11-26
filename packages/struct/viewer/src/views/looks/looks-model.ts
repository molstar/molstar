/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

// The looks' models, with no DOM (viewer › Looks): the theme picker's tiles (every theme of the engine, v5's list, by
// category, "Applies to some" last, each painted from the colors it gives this structure, `themes.preview`, filling in
// as they come), the palettes painted from their colors, and a legend as `@molstar/ui`'s `Legend` draws it.

import { type ReadonlyState, State } from '@molstar/core/reactive';
import type { LegendItem, LegendRamp } from '@molstar/ui/components/legend/legend';
import type { StructPlugin } from '@molstar/struct-plugin';
import type { Legend, ThemeApplies } from '@molstar/struct-plugin/features/look/themes';
import type { PaletteValue } from '@molstar/struct-plugin/models/look-config';
import { paletteColors } from '@molstar/struct-plugin/features/look/themes';

export const hex = (c: number) => `#${c.toString(16).padStart(6, '0')}`;

/** At most this many colors paint a tile (a gradient across it): a strip of 512 samples reads the same. */
const TileStops = 16;

/** A sample of `colors`, in order, at most `TileStops`. */
export function tileColors(colors: readonly number[]): string[] {
  if (colors.length <= TileStops) return colors.map(hex);
  const out: string[] = [];
  for (let i = 0; i < TileStops; i++) out.push(hex(colors[Math.floor((i * (colors.length - 1)) / (TileStops - 1))]));
  return out;
}

/** A theme's tile: painted from its preview, a quiet placeholder until then (or for a theme that needs data). */
export interface ThemeTile {
  readonly name: string;
  readonly label: string;
  readonly category: string;
  readonly applies: ThemeApplies;
  readonly colors: readonly string[];
  readonly state: 'pending' | 'ready' | 'placeholder';
  /** What it needs before it can paint (a custom property): EC-312. */
  readonly needs?: string;
}

export interface ThemeTileGroup {
  readonly title: string;
  readonly tiles: readonly ThemeTile[];
}

const Placeholder = ['#c9cdd3'];

/**
 * The theme picker (viewer › Looks): every color theme, grouped by category; one that applies to some structures
 * under "Applies to some (n)", last; tiles painted on the first structure, one preview at a time, in order.
 */
export class ThemeTilesModel {
  readonly #groups = new State<readonly ThemeTileGroup[]>([]);
  readonly groups: ReadonlyState<readonly ThemeTileGroup[]> = this.#groups.asReadonly;
  readonly #painted = new Map<string, { colors: readonly string[]; state: ThemeTile['state']; needs?: string }>();
  #disposed = false;
  #painting: Promise<void> | undefined;
  readonly #sub: { unsubscribe(): void };

  constructor(
    private readonly plugin: Pick<StructPlugin, 'models' | 'commands'>,
    /** The structure the tiles are painted on: the first current one by default. */
    readonly structure: string | undefined = plugin.models.scene.current.value[0],
  ) {
    this.#sub = plugin.models.themes.catalog.subscribe(() => this.#make());
    this.#make();
  }

  /** Every theme of the engine listed (`look.load-themes`, v5's list), then the tiles painted. */
  async loadAll(): Promise<void> {
    if (this.plugin.commands.get('look.load-themes'))
      await (this.plugin.commands as unknown as { run(id: string): Promise<unknown> }).run('look.load-themes');
    await this.paint();
  }

  /** The tiles painted in order, one preview at a time; again only for those not painted yet. */
  paint(): Promise<void> {
    if (!this.#painting)
      this.#painting = this.#paintAll().finally(() => {
        this.#painting = undefined;
      });
    return this.#painting;
  }

  async #paintAll() {
    const s = this.structure;
    if (s === undefined) return;
    for (const g of this.#groups.value) {
      for (const t of g.tiles) {
        if (this.#disposed) return;
        if (this.#painted.has(t.name)) continue;
        try {
          const p = await this.plugin.models.themes.preview(s, { kind: 'color', name: t.name });
          this.#painted.set(t.name, {
            colors: p.state === 'ready' ? tileColors(p.colors) : Placeholder,
            state: p.state,
            ...(p.needs ? { needs: p.needs } : {}),
          });
        } catch {
          this.#painted.set(t.name, { colors: Placeholder, state: 'placeholder' });
        }
        this.#make();
      }
    }
  }

  #make() {
    const structures = this.structure === undefined ? [] : [this.structure];
    const choices = this.plugin.models.themes.choices({ structures });
    const groups = new Map<string, ThemeTile[]>();
    const some: ThemeTile[] = [];
    for (const c of choices) {
      const painted = this.#painted.get(c.name);
      const tile: ThemeTile = {
        ...c,
        colors: painted?.colors ?? Placeholder,
        state: painted?.state ?? 'pending',
        ...(painted?.needs ? { needs: painted.needs } : {}),
      };
      if (c.applies !== 'all') some.push(tile);
      else {
        const list = groups.get(c.category) ?? [];
        list.push(tile);
        groups.set(c.category, list);
      }
    }
    const out = [...groups].map(([title, tiles]) => ({ title: title || 'Themes', tiles }));
    if (some.length) out.push({ title: `Applies to some (${some.length})`, tiles: some });
    this.#groups.set(out);
  }

  /** The legend of a theme on the structure, with its params, as the legend draws it. */
  legend(name: string, params?: object): { items: LegendItem[]; ramps: LegendRamp[] } | undefined {
    const info = this.plugin.models.themes.catalog.value.find((t) => t.name === name);
    const structures = this.structure === undefined ? [] : [this.structure];
    const legend = info && structures.length ? info.legend({ structures }, params) : undefined;
    return legend && legendView(legend);
  }

  dispose() {
    this.#disposed = true;
    this.#sub.unsubscribe();
  }
}

/** The plugin's legend as `@molstar/ui`'s: a table's items, a gradient's ramp. */
export function legendView(legend: Legend, maxItems = 12): { items: LegendItem[]; ramps: LegendRamp[] } {
  if (legend.kind === 'gradient') {
    const n = legend.items.length;
    return {
      items: [],
      ramps: [
        {
          stops: legend.items.map((it, i) => ({ t: n > 1 ? i / (n - 1) : 0, color: hex(it.color) })),
          lo: legend.items[0]?.label ?? '',
          hi: legend.items[n - 1]?.label ?? '',
        },
      ],
    };
  }
  const items: LegendItem[] = legend.items.slice(0, maxItems).map((it) => ({ label: it.label, color: hex(it.color) }));
  const more = legend.items.length - items.length;
  if (more > 0) items.push({ label: `… ${more} more`, color: null });
  return { items, ramps: [] };
}

/** The palettes the scene can draw from (plugin › Themes › Palette), painted from their colors. */
export const Palettes: readonly { readonly id: 'default' | 'standard' | 'colorblind'; readonly label: string }[] = [
  { id: 'default', label: 'Default' },
  { id: 'standard', label: 'Standard' },
  { id: 'colorblind', label: 'Colorblind safe' },
];

/** A palette's colors as a tile paints them: `standard` is each theme's own, painted as the chain theme's (the same list). */
export function paletteTile(palette: PaletteValue): string[] {
  const colors = paletteColors(palette === 'standard' ? 'default' : palette) ?? [];
  return colors.slice(0, TileStops).map((c) => hex(c));
}

/** A custom palette typed as text: colors by `#rrggbb`, `rgb()` or a CSS name, separated by commas or spaces. */
export function readPalette(text: string): string[] {
  return text
    .split(/[,\s]+(?![^(]*\))/)
    .map((t) => t.trim())
    .filter((t) => t.length > 0);
}

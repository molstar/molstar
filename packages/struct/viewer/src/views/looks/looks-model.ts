/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

// The looks' models, with no DOM (viewer › Looks): the theme picker's tiles (every theme of the engine, v5's list, by
// category, "Applies to some" last, element symbol with its carbon colors as tiles of their own, each painted with what
// it applies on this structure, `themeSwatch`, filling in as they come), the palettes painted from their colors, and a
// legend as `@molstar/ui`'s `Legend` draws it.

import { type ReadonlyState, State } from '@molstar/core/reactive';
import { ParamDefinition as PD } from '@molstar/core/util/param-definition';
import { ElementSymbolColorThemeParams } from '@molstar/graphics/theme/color/element-symbol';
import type { LegendItem, LegendRamp } from '@molstar/ui/components/legend/legend';
import type { StructPlugin } from '@molstar/struct-plugin';
import type { Legend, ThemeApplies } from '@molstar/struct-plugin/features/look/themes';
import type { PaletteValue } from '@molstar/struct-plugin/models/look-config';
import { paletteColors } from '@molstar/struct-plugin/features/look/themes';

import { hex, SwatchStops as TileStops, themeSwatch } from './swatch.js';

export { hex };

/** A theme's tile: painted from its preview, a quiet placeholder until then (or for a theme that needs data). */
export interface ThemeTile {
  /** The tile's own key: the theme's name, or the theme's and a variant's (`element-symbol/entity-id`). */
  readonly name: string;
  /** The theme it colors by. */
  readonly theme: string;
  /** Its params, for a variant (element symbol's carbon colors); none: the theme's defaults. */
  readonly params?: object;
  readonly label: string;
  readonly category: string;
  readonly applies: ThemeApplies;
  readonly colors: readonly string[];
  /** Its colors are a table's categories: bands, not a gradient (ui's `SwatchOption.bands`). */
  readonly bands?: boolean;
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
 * Element symbol's carbon colors as tiles of their own (v5's `carbonColor`): the theme's default (by chain) is its
 * tile; by entity, uniform and by element beside it. Why tiles: what a person picks element symbol for is this choice.
 */
const CarbonVariants: readonly (readonly [carbon: string, label: string])[] = [
  ['entity-id', 'carbon by entity'],
  ['uniform', 'carbon uniform'],
  ['element-symbol', 'carbon by element'],
];

/** Element symbol's params with carbon colored by `carbon` (that case's defaults). */
export function carbonParams(carbon: string): object {
  const map = ElementSymbolColorThemeParams.carbonColor.map(carbon);
  return { carbonColor: { name: carbon, params: PD.getDefaultValues((map as PD.Group<PD.Params>).params) } };
}

/** The tiles of a theme: itself, and element symbol's carbon variants after it. */
function variantsOf(name: string, label: string): readonly { name: string; label: string; params?: object }[] {
  if (name !== 'element-symbol') return [{ name, label }];
  return [
    { name, label: `${label} · carbon by chain` },
    ...CarbonVariants.map(([carbon, l]) => ({
      name: `${name}/${carbon}`,
      label: `${label} · ${l}`,
      params: carbonParams(carbon),
    })),
  ];
}

/** The tile's key for a theme and its params (the picked one's): a variant's when its carbon is one. */
export function tileKey(theme: string | undefined, params: unknown): string | undefined {
  if (theme !== 'element-symbol') return theme;
  const carbon = (params as { carbonColor?: { name?: string } } | undefined)?.carbonColor?.name;
  return carbon && CarbonVariants.some(([c]) => c === carbon) ? `${theme}/${carbon}` : theme;
}

/**
 * The theme picker (viewer › Looks): every color theme, grouped by category; one that applies to some structures
 * under "Applies to some (n)", last; tiles painted on the first structure, one preview at a time, in order.
 */
export class ThemeTilesModel {
  readonly #groups = new State<readonly ThemeTileGroup[]>([]);
  readonly groups: ReadonlyState<readonly ThemeTileGroup[]> = this.#groups.asReadonly;
  readonly #painted = new Map<
    string,
    { colors: readonly string[]; bands?: boolean; state: ThemeTile['state']; needs?: string }
  >();
  #disposed = false;
  #painting: Promise<void> | undefined;
  /** Bumped when what the tiles paint changed (the palette, the structure): a paint in flight keeps nothing older. */
  #generation = 0;
  #again = false;
  readonly #subs: { unsubscribe(): void }[];

  constructor(
    private readonly plugin: Pick<StructPlugin, 'models' | 'commands'>,
    /** The structure the tiles are painted on: the first current one by default. */
    readonly structure: string | undefined = plugin.models.scene.current.value[0],
  ) {
    // painted again while open when what they paint changes: the palette, the structure (its version)
    const palette = (plugin.models as { looks?: { palette: ReadonlyState<unknown> } }).looks?.palette;
    const node = structure === undefined ? undefined : plugin.models.scene.node(structure);
    let version = node?.value?.version;
    this.#subs = [
      plugin.models.themes.catalog.subscribe(() => this.#make()),
      ...(palette ? [skipFirst(palette, () => this.#invalidate())] : []),
      ...(node
        ? [
            node.subscribe((n) => {
              if (n?.version === version) return;
              version = n?.version;
              this.#invalidate();
            }),
          ]
        : []),
    ];
    this.#make();
  }

  /** What is painted is stale: painted again, in order. */
  #invalidate() {
    if (this.#disposed) return;
    this.#generation++;
    this.#painted.clear();
    this.#make();
    if (this.#painting) this.#again = true;
    else void this.paint();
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
        if (this.#again && !this.#disposed) {
          this.#again = false;
          void this.paint();
        }
      });
    return this.#painting;
  }

  async #paintAll() {
    const s = this.structure;
    if (s === undefined) return;
    const generation = this.#generation;
    for (const g of this.#groups.value) {
      for (const t of g.tiles) {
        if (this.#disposed) return;
        if (this.#painted.has(t.name)) continue;
        try {
          const p = await themeSwatch(this.plugin, s, t.theme, t.params ? { params: t.params } : {});
          if (generation !== this.#generation) return;
          this.#painted.set(t.name, {
            colors: p.state === 'ready' ? p.colors : Placeholder,
            ...(p.bands ? { bands: true } : {}),
            state: p.state,
            ...(p.needs ? { needs: p.needs } : {}),
          });
        } catch {
          if (generation !== this.#generation) return;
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
      for (const v of variantsOf(c.name, c.label)) {
        const painted = this.#painted.get(v.name);
        const tile: ThemeTile = {
          ...c,
          name: v.name,
          theme: c.name,
          label: v.label,
          ...(v.params ? { params: v.params } : {}),
          colors: painted?.colors ?? Placeholder,
          ...(painted?.bands ? { bands: true } : {}),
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
    for (const sub of this.#subs) sub.unsubscribe();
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

/**
 * A palette's colors as a tile paints them: `standard` is each theme's own, painted as the chain theme's (the same
 * list).
 */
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

/** `f` on each change of `s` after its current value. */
function skipFirst<T>(s: ReadonlyState<T>, f: (v: T) => void): { unsubscribe(): void } {
  let first = true;
  return s.subscribe((v) => {
    if (first) first = false;
    else f(v);
  });
}

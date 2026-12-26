/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

// Themes are providers (plugin › Themes): the engine's color theme registry seen through one shape, what applies per
// structure (a choice's own `when`), painted previews computed headless and cached (plugin › Themes › Previews), and the
// scene's data palette categorical themes draw from (plugin › Themes › Palette).

import { hashMurmur32o } from '@molstar/core/data/util/hash-functions';
import { derive, type ReadonlyState, State } from '@molstar/core/reactive';
import type { Color } from '@molstar/core/util/color';
import { getColorListFromName } from '@molstar/core/util/color/lists';
import { nearest } from '@molstar/core/util/nearest';
import { ParamDefinition as PD } from '@molstar/core/util/param-definition';
import type { ColorTheme } from '@molstar/graphics/theme/color';
import { StructureElement } from '@molstar/model/model/structure/structure/element';
import type { Structure } from '@molstar/model/model/structure/structure/structure';
import type { PluginContext } from '@molstar/engine/context';
import type { CheckpointLevel, CheckpointSession } from '../../commands/checkpoint.js';
import type { PaletteValue } from '../../models/look-config.js';
import type { StructPluginConfig } from '../../config.js';
import type { StructSceneModel } from '../../models/scene.js';
import type { Ref } from '../../models/scene-types.js';
import { codedError } from '../../reporting/errors.js';
import type { Target } from '../component/target.js';
import { LazyThemes, type LookRegistry } from './lazy.js';
import { readColor, structuresOf } from './targets.js';

/** What a theme is asked about: the structures a target touches. */
export interface ThemeTarget {
  readonly structures: readonly Ref[];
  readonly target?: Target;
  /**
   * The scene nodes whose data is drawn (representations, components): a legend lists what they draw (plugin › Themes ›
   * Legends); none, what the structures hold.
   */
  readonly drawn?: readonly Ref[];
}

export interface Legend {
  readonly kind: 'categorical' | 'gradient';
  readonly items: readonly { readonly label: string; readonly color: number }[];
}

/** A color theme as the plugin sees it (size themes wait for the engine's size layer). */
export interface ThemeInfo {
  readonly kind: 'color';
  readonly name: string;
  readonly label: string;
  /** The picker's groups: the provider's category. */
  readonly category: string;
  /** Drawn by the one form; provider key `color-theme:<name>`. */
  params(target: ThemeTarget): PD.Params;
  applies(target: ThemeTarget): boolean;
  /** Its legend over what is drawn; without `values`, the theme as color-by applies it (the scene's palette). */
  legend(target: ThemeTarget, values?: object): Legend | undefined;
  /** What the theme colors by, in its own words (v5's theme help: the description over the legend). */
  description(target: ThemeTarget, values?: object): string | undefined;
  /** It attaches custom properties when applied (computed or fetched): no preview fetches them. */
  readonly needs?: readonly string[];
}

/** A painted preview: the colors a theme gives a sample of this structure, in sequence order. */
export interface ThemePreview {
  readonly colors: readonly number[];
  readonly state: 'ready' | 'placeholder';
  readonly needs?: string;
}

/** Every structure the target touches, some (with the count), or none. */
export type ThemeApplies = 'all' | { readonly some: number } | 'none';

type Provider = ColorTheme.Provider<PD.Params>;

/** The colors of a named palette; undefined for `standard` (each theme's own palette, the earlier Mol* one). */
export function paletteColors(palette: PaletteValue): Color[] | undefined {
  if (Array.isArray(palette)) {
    const colors = palette.map(readColor);
    if (colors.some((c) => c === undefined))
      throw codedError('struct.theme.bad-palette', 'A palette color is not a color');
    return colors as Color[];
  }
  switch (palette) {
    case 'standard':
      return undefined;
    case 'colorblind':
      return getColorListFromName('okabe-ito').list.map((c) => (Array.isArray(c) ? c[0] : c));
    case 'default':
      return getColorListFromName('many-distinct').list.map((c) => (Array.isArray(c) ? c[0] : c));
    default:
      throw codedError('struct.theme.bad-palette', `No palette '${String(palette)}'`);
  }
}

/** A categorical theme: its params have the engine's `palette` choice (a list or generated colors). */
export function isCategorical(params: PD.Params): boolean {
  const p = params.palette as PD.Any | undefined;
  return p?.type === 'mapped' && !!(p as PD.Mapped<PD.NamedParams>).select.options.some(([n]) => n === 'colors');
}

/** `params` of a categorical theme drawing from `palette`; `standard` the theme's own default. */
export function withPalette(definition: PD.Params, params: Record<string, unknown>, palette: PaletteValue) {
  if (!isCategorical(definition)) return params;
  const colors = paletteColors(palette);
  const value = colors
    ? { name: 'colors', params: { list: { kind: 'set', colors } } }
    : PD.getDefaultValues({ palette: definition.palette }).palette;
  return { ...params, palette: value };
}

/**
 * How a legend reads what is drawn and in which words (plugin › Themes › Legends): the look menu's (`drawn.ts`), given
 * the theme's legend, its props and params, and the drawn data; none, the theme's table as it is.
 */
export type LegendCut = (
  name: string,
  legend: Legend,
  props: Record<string, unknown>,
  params: PD.Params,
  drawn: () => readonly Structure[],
) => Legend;

/** The params of a theme that has not loaded. */
const Unloaded = () => ({});

/** The engine's legend as the plugin's. */
function legendOf(theme: ColorTheme<PD.Params>): Legend | undefined {
  const l = theme.legend;
  if (!l) return undefined;
  if (l.kind === 'table-legend') {
    return {
      kind: 'categorical',
      items: l.table.filter(Boolean).map(([label, color]) => ({ label, color })),
    };
  }
  const colors = l.colors.map((c) => (Array.isArray(c) ? c[0] : c));
  return {
    kind: 'gradient',
    items: colors.map((color, i) => ({
      label: i === 0 ? l.minLabel : i === colors.length - 1 ? l.maxLabel : '',
      color,
    })),
  };
}

/** `value` when it is a palette (a name, or a list of colors), else none. */
function validPalette(value: unknown): PaletteValue | undefined {
  if (typeof value !== 'string' && !Array.isArray(value)) return undefined;
  try {
    paletteColors(value as PaletteValue);
    return value as PaletteValue;
  } catch {
    return undefined;
  }
}

/**
 * The scene's palette level: committed, restored with the checkpoint, saved with a session (its `palette` node, with
 * the scene); a session without one opens with `legacy` (`config.themes.palette.legacy`, EC-316: its colors as they
 * were made), a cleared one with `initial`.
 */
export class PaletteLevel implements CheckpointLevel {
  readonly id = 'palette';
  readonly #palette: State<PaletteValue>;
  #revision = 0;
  readonly palette: ReadonlyState<PaletteValue>;
  readonly session: CheckpointSession;

  constructor(initial: PaletteValue, legacy: PaletteValue = initial) {
    this.#palette = new State<PaletteValue>(initial);
    this.palette = this.#palette.asReadonly;
    this.session = {
      kind: 'palette',
      item: 'palette',
      param: 'value',
      include: 'scene',
      items: (v) => [{ id: 'scene', value: (v as { palette: PaletteValue }).palette }],
      // a saved value that is no palette (an untrusted file): the legacy one
      value: (items) => ({ palette: items.length ? (validPalette(items[0].value) ?? legacy) : initial }),
      absent: () => ({ palette: legacy }),
    };
  }

  set(palette: PaletteValue) {
    this.#palette.set(palette);
    this.#revision++;
  }

  revision() {
    return this.#revision;
  }
  checkpoint() {
    return { palette: this.#palette.value };
  }
  restore(saved: unknown) {
    const p = (saved as { palette: PaletteValue }).palette;
    if (JSON.stringify(p) === JSON.stringify(this.#palette.value)) return;
    this.#palette.set(p);
    this.#revision++;
  }
}

/** `plugin.models.themes`: the composed color themes, what applies where, painted previews. */
export class StructThemesModel {
  readonly #catalog: State<readonly ThemeInfo[]>;
  readonly catalog: ReadonlyState<readonly ThemeInfo[]>;
  readonly #cache = new Map<string, ThemePreview>();
  #cut: LegendCut | undefined;
  /** Previews computed (a cached one counts none): what a test reads. */
  computed = 0;

  constructor(
    private readonly engine: PluginContext,
    private readonly scene: StructSceneModel,
    private readonly config: StructPluginConfig,
    private readonly palette: ReadonlyState<PaletteValue>,
    private readonly lazy: LookRegistry,
    /** Yields to the host between slices of a preview (`config.themes.preview.budgetMs`); a macrotask by default. */
    private readonly yieldNow: () => Promise<void> = () => new Promise((r) => setTimeout(r, 0)),
  ) {
    this.#catalog = new State<readonly ThemeInfo[]>(this.list());
    this.catalog = this.#catalog.asReadonly;
  }

  get registry() {
    return this.engine.representation.structure.themes.colorThemeRegistry;
  }

  /** The provider of `name`, or none (the registry's empty one is not a theme; a lazy one is none until loaded). */
  provider(name: string): Provider | undefined {
    return this.registry.has(name) ? (this.registry.get(name) as Provider) : undefined;
  }

  /** The provider of `name`, loaded and registered first where it is not: a lazy theme's, any of the engine's own. */
  async ensure(name: string): Promise<Provider | undefined> {
    if (!this.registry.has(name)) await this.lazy.names({ colorThemes: [name] });
    // (a representation brings its own theme with it: registered, and not in the catalog yet)
    if (this.registry.has(name) && !this.#catalog.value.some((t) => t.name === name && t.params !== Unloaded))
      this.refresh();
    return this.provider(name);
  }

  /**
   * @internal The legends' cut to what is drawn (plugin › Themes › Legends), the look menu's: installed at its init, so
   * the minimal spec carries none.
   */
  setLegendCut(cut: LegendCut | undefined) {
    this.#cut = cut;
  }

  /** The catalog read again from the engine's registry (themes registered on demand, `look.load-themes`). */
  refresh() {
    this.#catalog.set(this.list());
  }

  private list(): ThemeInfo[] {
    const registered = this.registry.list.map(({ name, provider }) => this.info(name, provider as Provider));
    const stubs = [...Object.entries(LazyThemes), ...this.lazy.extensionThemes.map((t) => [t.name, t] as const)]
      .filter(([name]) => !this.registry.has(name))
      .map(([name, t]) => this.stub(name, t.label, t.category));
    return [...registered, ...stubs];
  }

  /** A lazy theme before it loads: listed by name, label and category; its params, legend and `applies` after. */
  private stub(name: string, label: string, category: string): ThemeInfo {
    return {
      kind: 'color',
      name,
      label,
      category,
      params: Unloaded,
      applies: () => true,
      legend: () => undefined,
      description: () => undefined,
    };
  }

  private info(name: string, provider: Provider): ThemeInfo {
    const data = (t: ThemeTarget) => ({ structure: this.scene.structureData(this.structuresOf(t)[0]) });
    return {
      kind: 'color',
      name,
      label: provider.label,
      category: provider.category,
      params: (t) => provider.getParams(data(t)),
      applies: (t) => this.appliesNow(this.structuresOf(t), name) === 'all',
      // over what is drawn (plugin › Themes › Legends): the one source of a legend's entries
      legend: (t, values) => {
        const d = data(t);
        if (!d.structure) return undefined;
        // no values: the theme as color-by applies it, with the scene's palette (a swatch paints what it applies)
        const props = values ?? withPalette(provider.getParams(d), {}, this.palette.value);
        const theme = this.registry.create(name, d, props) as ColorTheme<PD.Params>;
        const legend = legendOf(theme);
        const cut = this.#cut;
        if (!legend || !cut) return legend;
        return cut(name, legend, theme.props as Record<string, unknown>, provider.getParams(d), () =>
          this.drawnData(t),
        );
      },
      description: (t, values) => {
        const d = data(t);
        if (!d.structure) return undefined;
        return (this.registry.create(name, d, values ?? {}) as ColorTheme<PD.Params>).description || undefined;
      },
      ...(provider.ensureCustomProperties ? { needs: [provider.label] } : {}),
    };
  }

  /** The data a theme target draws: its drawn nodes' (a representation's source, a component's), else its structures'. */
  private drawnData(t: ThemeTarget): Structure[] {
    const out: Structure[] = [];
    const cells = this.engine.state.data.cells;
    if (t.drawn) {
      for (const ref of t.drawn) {
        const d = cells.get(ref)?.obj?.data as { units?: unknown; sourceData?: { units?: unknown } } | undefined;
        const s = d?.units ? d : d?.sourceData?.units ? d.sourceData : undefined;
        if (s) out.push(s as Structure);
      }
      // a node not built yet (no data): what its structures hold, never an empty legend
      if (out.length) return out;
    }
    for (const ref of this.structuresOf(t)) {
      const s = this.scene.structureData(ref);
      if (s) out.push(s);
    }
    return out;
  }

  /** The structures a theme target touches: its target's when it names one, else its list. */
  private structuresOf(t: ThemeTarget): readonly Ref[] {
    return t.target ? structuresOf(this.scene, t.target) : t.structures;
  }

  /**
   * Whether `name` applies to each structure: all, some (counted), none (EC-310). A lazy theme not loaded yet answers
   * `all` (its `isApplicable` is unknown until then; a run loads it and asks again); a lazy extension's, its stub's
   * `applies` (plugin › Themes › Catalog), so the pickers offer it before the extension loads.
   */
  appliesNow(structures: readonly Ref[], name: string): ThemeApplies {
    const provider = this.provider(name);
    // a lazy extension's theme before it loads: its stub's cheap `applies` (none: everywhere), as the catalog reads it
    const stub = provider ? undefined : this.lazy.extensionThemes.find((t) => t.name === name);
    if (!provider && !stub) return LazyThemes[name] ? 'all' : 'none';
    let n = 0;
    for (const s of structures) {
      const structure = this.scene.structureData(s);
      if (!structure) continue;
      if (provider ? provider.isApplicable({ structure }) : (stub!.applies?.(structure) ?? true)) n++;
    }
    return n === 0 ? 'none' : n === structures.length ? 'all' : { some: n };
  }

  /** `appliesNow`, following the scene's structures. */
  applies(target: ThemeTarget, name: string): ReadonlyState<ThemeApplies> {
    return derive(this.scene.roots, () => this.appliesNow(this.structuresOf(target), name));
  }

  /**
   * The theme choices a form offers for a target (a choice's own `when`): those that apply to every structure the
   * target touches, then those that apply to some (marked, unless `config.themes.someApplicable` hides them); none that
   * apply nowhere.
   */
  choices(target: ThemeTarget): readonly { name: string; label: string; category: string; applies: ThemeApplies }[] {
    const structures = this.structuresOf(target);
    const out = [];
    for (const t of this.catalog.value) {
      const applies = this.appliesNow(structures, t.name);
      if (applies === 'none') continue;
      if (applies !== 'all' && this.config.themes.someApplicable === 'hidden') continue;
      out.push({ name: t.name, label: t.label, category: t.category, applies });
    }
    return [...out.filter((c) => c.applies === 'all'), ...out.filter((c) => c.applies !== 'all')];
  }

  /** What a name that is no color theme's is told: the nearest, else all there are. */
  async unknown(name: string): Promise<Error> {
    const { EngineColorThemeNames } = await import('./choices.js');
    const names = [...new Set([...this.catalog.value.map((t) => t.name), ...Object.keys(EngineColorThemeNames)])];
    const near = nearest(name, names);
    const { missingTheme } = await import('../../reporting/brought-by.js');
    const there = missingTheme(name) ?? (near ? `Did you mean '${near}'?` : `There is ${names.join(', ')}`);
    return codedError('struct.theme.unknown', `No color theme '${name}'. ${there}`, undefined, undefined, {
      field: 'theme',
      allowed: names,
    });
  }

  /**
   * The colors `theme` gives a sample of `structure` (at most `config.themes.preview.maxElements` elements by stride, in
   * order), computed headless off the frame (yielding past `config.themes.preview.budgetMs`), cached by the structure's
   * version, the theme, its params and the palette. A theme that needs data, or a structure past
   * `config.preview.maxAtoms`, shows a placeholder, never fetching for a preview (EC-312).
   */
  async preview(structure: Ref, theme: { kind: 'color'; name: string; params?: object }): Promise<ThemePreview> {
    const node = this.scene.get(structure);
    const data = this.scene.structureData(structure);
    if (!node || !data) throw codedError('struct.scene.not-found', `No structure '${structure}'`);
    const provider = await this.ensure(theme.name);
    if (!provider) throw await this.unknown(theme.name);
    if (provider.ensureCustomProperties) return { colors: [], state: 'placeholder', needs: provider.label };
    if (data.elementCount > this.config.preview.maxAtoms) return { colors: [], state: 'placeholder' };
    const palette = this.palette.value;
    const key = `${structure}:${node.version}:${theme.name}:${hashMurmur32o(theme.params ?? {})}:${JSON.stringify(palette)}`;
    const hit = this.#cache.get(key);
    if (hit) {
      // least recently used last
      this.#cache.delete(key);
      this.#cache.set(key, hit);
      return hit;
    }
    const ctx = { structure: data };
    const props = withPalette(provider.getParams(ctx), { ...(theme.params ?? {}) }, palette);
    const t = this.registry.create(theme.name, ctx, props) as ColorTheme<PD.Params>;
    const { maxElements, budgetMs } = this.config.themes.preview;
    const colors = await sampleColors(data, t, maxElements, budgetMs, this.yieldNow);
    const preview: ThemePreview = { colors, state: 'ready' };
    this.computed++;
    this.#cache.set(key, preview);
    while (this.#cache.size > this.config.themes.preview.cacheSize) {
      this.#cache.delete(this.#cache.keys().next().value!);
    }
    return preview;
  }
}

/**
 * A theme's colors over at most `max` elements of a structure, one every `elementCount / max` in unit order (no index of
 * the elements is built); past `budgetMs` it yields before going on.
 */
async function sampleColors(
  structure: Structure,
  theme: ColorTheme<PD.Params>,
  max: number,
  budgetMs: number,
  yieldNow: () => Promise<void>,
): Promise<number[]> {
  const step = Math.max(1, Math.ceil(structure.elementCount / max));
  const location = StructureElement.Location.create(structure);
  const out: number[] = [];
  let t0 = performance.now();
  // the next sample's offset within the current unit, carried across units
  let next = 0;
  for (const unit of structure.units) {
    const elements = unit.elements;
    location.unit = unit;
    for (; next < elements.length && out.length < max; next += step) {
      location.element = elements[next] as StructureElement.Location['element'];
      out.push(theme.color(location, false));
      if (performance.now() - t0 > budgetMs) {
        await yieldNow();
        t0 = performance.now();
      }
    }
    if (out.length >= max) break;
    next -= elements.length;
  }
  return out;
}

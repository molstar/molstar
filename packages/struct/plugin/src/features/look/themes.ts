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
import { ParamDefinition as PD } from '@molstar/core/util/param-definition';
import type { ColorTheme } from '@molstar/graphics/theme/color';
import { StructureElement } from '@molstar/model/model/structure/structure/element';
import type { Structure } from '@molstar/model/model/structure/structure/structure';
import { Unit } from '@molstar/model/model/structure/structure/unit';
import type { PluginContext } from '@molstar/plugin/context';
import type { CheckpointLevel } from '../../commands/checkpoint.js';
import type { LookConfig, PaletteValue } from '../../models/look-config.js';
import type { StructSceneModel } from '../../models/scene.js';
import type { Ref } from '../../models/scene-types.js';
import { codedError } from '../../reporting/errors.js';
import type { Target } from '../component/target.js';
import { readColor } from './targets.js';

/** What a theme is asked about: the structures a target touches. */
export interface ThemeTarget {
  readonly structures: readonly Ref[];
  readonly target?: Target;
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
  legend(target: ThemeTarget, values?: object): Legend | undefined;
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

function legendOf(theme: ColorTheme<PD.Params>): Legend | undefined {
  const l = theme.legend;
  if (!l) return undefined;
  if (l.kind === 'table-legend') {
    return { kind: 'categorical', items: l.table.map(([label, color]) => ({ label, color })) };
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

/** The scene's palette level: committed, restored with the checkpoint, saved with the session's scene. */
export class PaletteLevel implements CheckpointLevel {
  readonly id = 'looks';
  readonly #palette: State<PaletteValue>;
  #revision = 0;
  readonly palette: ReadonlyState<PaletteValue>;

  constructor(initial: PaletteValue) {
    this.#palette = new State<PaletteValue>(initial);
    this.palette = this.#palette.asReadonly;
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
  readonly catalog: ReadonlyState<readonly ThemeInfo[]>;
  readonly #cache = new Map<string, ThemePreview>();
  /** Previews computed (a cached one counts none): what a test reads. */
  computed = 0;

  constructor(
    private readonly engine: PluginContext,
    private readonly scene: StructSceneModel,
    private readonly config: LookConfig,
    private readonly palette: ReadonlyState<PaletteValue>,
  ) {
    this.catalog = new State<readonly ThemeInfo[]>(this.list()).asReadonly;
  }

  get registry() {
    return this.engine.representation.structure.themes.colorThemeRegistry;
  }

  /** The provider of `name`, or none (the registry's empty one is not a theme). */
  provider(name: string): Provider | undefined {
    return this.registry.has(name) ? (this.registry.get(name) as Provider) : undefined;
  }

  private list(): ThemeInfo[] {
    return this.registry.list.map(({ name, provider }) => this.info(name, provider as Provider));
  }

  private info(name: string, provider: Provider): ThemeInfo {
    const data = (t: ThemeTarget) => ({ structure: this.scene.structureData(t.structures[0]) });
    return {
      kind: 'color',
      name,
      label: provider.label,
      category: provider.category,
      params: (t) => provider.getParams(data(t)),
      applies: (t) => this.appliesNow(t.structures, name) === 'all',
      legend: (t, values) => {
        const d = data(t);
        if (!d.structure) return undefined;
        return legendOf(this.registry.create(name, d, values ?? {}) as ColorTheme<PD.Params>);
      },
      ...(provider.ensureCustomProperties ? { needs: [provider.label] } : {}),
    };
  }

  /** Whether `name` applies to each structure: all, some (counted), none (EC-310). */
  appliesNow(structures: readonly Ref[], name: string): ThemeApplies {
    const provider = this.provider(name);
    if (!provider) return 'none';
    let n = 0;
    for (const s of structures) {
      const structure = this.scene.structureData(s);
      if (structure && provider.isApplicable({ structure })) n++;
    }
    return n === 0 ? 'none' : n === structures.length ? 'all' : { some: n };
  }

  /** `appliesNow`, following the scene's structures. */
  applies(target: ThemeTarget, name: string): ReadonlyState<ThemeApplies> {
    return derive(this.scene.roots, () => this.appliesNow(target.structures, name));
  }

  /**
   * The theme choices a form offers for a target (a choice's own `when`): those that apply to every structure, then
   * those that apply to some (marked, unless `config.themes.someApplicable` hides them); none that apply nowhere.
   */
  choices(target: ThemeTarget): readonly { name: string; label: string; category: string; applies: ThemeApplies }[] {
    const out = [];
    for (const t of this.catalog.value) {
      const applies = this.appliesNow(target.structures, t.name);
      if (applies === 'none') continue;
      if (applies !== 'all' && this.config.themes.someApplicable === 'hidden') continue;
      out.push({ name: t.name, label: t.label, category: t.category, applies });
    }
    return [...out.filter((c) => c.applies === 'all'), ...out.filter((c) => c.applies !== 'all')];
  }

  /**
   * The colors `theme` gives a sample of `structure` (at most `config.themes.preview.maxElements` residues, in sequence
   * order), computed headless, cached by the structure's version, the theme, its params and the palette. A theme that
   * needs data shows a placeholder, never fetching for a preview (EC-312).
   */
  async preview(structure: Ref, theme: { kind: 'color'; name: string; params?: object }): Promise<ThemePreview> {
    const node = this.scene.get(structure);
    const data = this.scene.structureData(structure);
    const provider = this.provider(theme.name);
    if (!node || !data) throw codedError('struct.scene.not-found', `No structure '${structure}'`);
    if (!provider) throw codedError('struct.theme.unknown', `No color theme '${theme.name}'`);
    if (provider.ensureCustomProperties) return { colors: [], state: 'placeholder', needs: provider.label };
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
    const colors = sampleColors(data, t, this.config.themes.preview.maxElements);
    const preview: ThemePreview = { colors, state: 'ready' };
    this.computed++;
    this.#cache.set(key, preview);
    while (this.#cache.size > this.config.themes.preview.cacheSize) {
      this.#cache.delete(this.#cache.keys().next().value!);
    }
    return preview;
  }
}

/** A theme's colors over at most `max` residues of a structure's units (a residue's first element), evenly sampled. */
function sampleColors(structure: Structure, theme: ColorTheme<PD.Params>, max: number): number[] {
  const firsts: { unit: Unit; element: number }[] = [];
  for (const unit of structure.units) {
    if (Unit.isAtomic(unit)) {
      const { index } = unit.model.atomicHierarchy.residueAtomSegments;
      const elements = unit.elements;
      let last = -1;
      for (let i = 0; i < elements.length; i++) {
        const r = index[elements[i]];
        if (r === last) continue;
        last = r;
        firsts.push({ unit, element: elements[i] });
      }
    } else {
      for (let i = 0; i < unit.elements.length; i++) firsts.push({ unit, element: unit.elements[i] });
    }
  }
  const step = Math.max(1, Math.ceil(firsts.length / max));
  const location = StructureElement.Location.create(structure);
  const out: number[] = [];
  for (let i = 0; i < firsts.length && out.length < max; i += step) {
    location.unit = firsts[i].unit;
    location.element = firsts[i].element as StructureElement.Location['element'];
    out.push(theme.color(location, false));
  }
  return out;
}

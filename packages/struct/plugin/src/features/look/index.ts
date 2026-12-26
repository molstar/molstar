/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

// The `look` feature (plugin › Presets, plugin › Themes): the presets registry with the engine's presets wrapped, the
// themes as providers and the scene's palette, style layers compiled into the engine, the look's defaults.

import { derive, type ReadonlyState } from '@molstar/core/reactive';
import { ParamDefinition as PD } from '@molstar/core/util/param-definition';
import { ChainIdColorThemeProvider } from '@molstar/graphics/theme/color/chain-id';
import { ElementSymbolColorThemeProvider } from '@molstar/graphics/theme/color/element-symbol';
import { EntityIdColorThemeProvider } from '@molstar/graphics/theme/color/entity-id';
import { UniformColorThemeProvider } from '@molstar/graphics/theme/color/uniform';
import type { PluginRegistryEntry } from '@molstar/engine/spec';
import { optional } from '../../models/scene-edit.js';
import type { Ref } from '../../models/scene-types.js';
import { type BuiltInFeature, featureWithOptions, type StructFeature, type StructFeatureContext } from '../../spec.js';
import type { TargetInput } from '../component/target.js';
import { storesOf } from '../settings/index.js';
import { type ApplyDeps, loadSaved, presetCommands } from './apply.js';
import { colorsOver } from './colors-over.js';
import { layerCommands, layerReresolution, type SelectionParts, StructLayersModel } from './layers.js';
import { LookLevel, lookCommands, lookOverrides } from './look-defaults.js';
import { autoPreset, PurePresets, type StructPreset } from './presets.js';
import { StructPresetsModel } from './presets-model.js';
import { themeCommands } from './theme-commands.js';
import { PaletteLevel, StructThemesModel } from './themes.js';
import { EngineWrappedPresets, type WrappedPreset } from './wrapped.js';
import { type LookNames, LookRegistry } from './lazy.js';
import type { CatalogDefinition, catalogDefinition } from './choices.js';

export {
  CommonPresetParams,
  component,
  repr,
  type StructPreset,
  type StructureFacts,
  type PresetResult,
  type PresetRun,
} from './presets.js';
export type { PresetInfo } from './presets-model.js';
export type { ThemeInfo, ThemePreview, ThemeTarget } from './themes.js';
export type { StyleLayer, StyleLayerKind } from '../../models/looks.js';

/** `plugin.models.looks`: the scene's palette, style layers per structure, a representation's overrides of the look. */
export interface StructLooksModel {
  readonly palette: PaletteLevel['palette'];
  /** A structure's style layers, committed ⊕ pending (plugin › Models › Overlay). */
  layers: StructLayersModel['layers'];
  /** The layers as the engine has them. */
  committedLayers: StructLayersModel['committed'];
  /** A layer value's edit (`layer:<ref>`, `representation.update-layer`, one step). */
  editLayer: StructLayersModel['edit'];
  /**
   * How many parts' colors show over what a target's representations draw, now: a coloring changes nothing under them
   * (`representation.clear-layers { target, kind: 'color' }` takes them off).
   */
  colorsOver(target: TargetInput): number;
  /** The look's values a representation has its own value of (F-LOOK-2). */
  overrides(representation: Ref): readonly string[];
  /** Whether anything wiggles: by the look, or by a layer (plugin › Presets › Styles, Wiggle). */
  readonly wiggles: ReadonlyState<boolean>;
}

declare module '../../commands/types.js' {
  interface StructModels {
    /** The presets registry (plugin › Presets). */
    readonly presets: StructPresetsModel;
    /** The composed color themes and their previews (plugin › Themes). */
    readonly themes: StructThemesModel;
    /** The palette, style layers, overrides (plugin › Themes › Layers). */
    readonly looks: StructLooksModel;
  }
}

/** The color themes the look registers beside those the representations bring; the rest load on first use (`lazy.ts`). */
export const LookThemes: PluginRegistryEntry = {
  structure: {
    themes: {
      color: [
        ChainIdColorThemeProvider,
        EntityIdColorThemeProvider,
        ElementSymbolColorThemeProvider,
        UniformColorThemeProvider,
      ],
    },
  },
};

export interface LookOptions {
  /** The engine's presets wrapped (default on); off: the ported, pure catalog only. */
  readonly wrapped?: boolean;
  /** Presets beside the catalog's. */
  readonly presets?: readonly StructPreset[];
}

/** Each plugin's parts, by its composed config (one per plugin). */
interface LookParts {
  readonly deps: ApplyDeps;
  readonly palette: PaletteLevel;
  readonly look: LookLevel;
  readonly themes: StructThemesModel;
  readonly registry: LookRegistry;
  readonly layers: StructLayersModel;
}
const Parts = new WeakMap<object, LookParts>();

export function lookFeature(options: LookOptions = {}): StructFeature {
  const wrapped: WrappedPreset[] = options.wrapped === false ? [] : EngineWrappedPresets();
  const byId = new Map<string, WrappedPreset>(wrapped.map((w) => [w.preset.id, w]));
  return {
    id: 'look',
    title: 'Looks',
    depends: ['scene', 'component', 'representation'],
    engine: { registry: [LookThemes] },
    models(ctx: StructFeatureContext) {
      const scene = ctx.models.scene;
      // the parts' presets, then the lazy extensions' (their stubs': pure choices, plugin › Extensions › Lazy)
      const fromFeatures = [
        ...ctx.parts.flatMap((f) => f.presets ?? []),
        ...ctx.lazy.flatMap((e) => e.stub.presets ?? []),
      ];
      const auto = autoPreset(() => ({
        gapRatio: ctx.config.presets.auto.gapRatio,
        qualityTheme: ctx.config.presets.auto.qualityTheme ? ctx.config.presets.auto.qualityThemeName : undefined,
      }));
      const presets = new StructPresetsModel(
        [auto, ...PurePresets, ...wrapped.map((w) => w.preset), ...(options.presets ?? []), ...fromFeatures],
        scene,
        ctx.config,
        (ref) => ctx.engine.state.data.cells.get(ref)?.transform.tags,
      );
      const palette = new PaletteLevel(ctx.config.themes.palette.default, ctx.config.themes.palette.legacy);
      const look = new LookLevel(ctx.engine);
      // a lazy extension's themes: listed by its stub, its load registers them (plugin › Themes › On demand)
      const registry = new LookRegistry(
        ctx.engine,
        ctx.lazy.flatMap((e) => (e.stub.themes ?? []).map((t) => ({ ...t, owner: e.id }))),
        async (owner) => {
          const r = await ctx.extensions.load(owner);
          if (!r.ok) throw new Error(r.message);
        },
      );
      const themes = new StructThemesModel(ctx.engine, scene, ctx.config, palette.palette, registry);
      const layers = new StructLayersModel(
        ctx.engine,
        scene,
        () => (ctx.models as { selection?: SelectionParts }).selection,
      );
      // a layer's open edit is every reader's at once (plugin › Models › Overlay)
      layers.transactions = ctx.commands.transactions;
      layers.commands = () => ctx.commands as never;
      const deps: ApplyDeps = {
        presets,
        wrapped: byId,
        registry,
        palette: () => palette.palette.value,
        stores: () => storesOf(ctx.config),
      };
      Parts.set(ctx.config, { deps, palette, look, themes, registry, layers });
      const looks: StructLooksModel = {
        palette: palette.palette,
        layers: (s) => layers.layers(s),
        committedLayers: (s) => layers.committed(s),
        editLayer: (ref) => layers.edit(ref),
        colorsOver: (target) => colorsOver(ctx, target, (s) => layers.committed(s).value),
        overrides: (r) => lookOverrides(ctx.engine, r),
        wiggles: derive(
          [look.options, scene.roots],
          ({ animation: a }, roots) =>
            a.wiggleAmplitude > 0 ||
            a.tumbleAmplitude > 0 ||
            roots.some((n) =>
              layers.stored(n.id).some((l) => l.kind === 'wiggle' && l.value !== 'clear' && l.value !== 0),
            ),
        ),
      };
      return { presets, themes, looks };
    },
    commands(ctx: StructFeatureContext) {
      const parts = Parts.get(ctx.config)!;
      return [
        ...presetCommands(ctx, parts.deps),
        ...themeCommands(ctx, parts.themes, parts.palette),
        ...layerCommands(ctx),
        ...lookCommands(ctx.engine, ctx.engine.managers.structure.component.state.options),
      ];
    },
    async init(ctx: StructFeatureContext) {
      const parts = Parts.get(ctx.config)!;
      const offPalette = ctx.checkpoint.add(parts.palette);
      const offLook = ctx.checkpoint.add(parts.look);
      // a reaction, a behavior once the plugin has them: layers follow what their structure shows, in the run that
      // moved it
      const offReresolution = ctx.runs.finish(layerReresolution(ctx));
      // a removed structure's layer states go with it
      const offRemoved = ctx.engineData.listen((change) => parts.layers.forget(change.removed));
      await loadSaved(parts.deps);
      return () => {
        offRemoved();
        offReresolution();
        offLook();
        offPalette();
        parts.look.dispose();
        parts.registry.dispose();
        Parts.delete(ctx.config);
      };
    },
  };
}

/**
 * Registers the names a document uses on demand (plugin › Themes › On demand), through the look's registry of the plugin
 * with this composed config: what a loader calls before it builds what names them (a MolViewSpec's themes), so each is
 * registered once and taken out at disposal. Returns the names still missing (all of them without the look).
 */
export async function ensureLookNames(config: object, names: LookNames): Promise<string[]> {
  const registry = Parts.get(config)?.registry;
  if (registry) return registry.names(names);
  return Object.values(names).flat() as string[];
}

/**
 * A structure representation's definition with every choice of the look's catalog listed (plugin › Themes › Catalog):
 * the unloaded types and themes by name, label and category, the current one always; the definition as it is without
 * the look.
 */
export async function lookCatalogDefinition(
  config: object,
  engine: Parameters<typeof catalogDefinition>[0],
  definition: Parameters<typeof catalogDefinition>[2],
  params: Parameters<typeof catalogDefinition>[3],
  /** The data the representation draws: an unloaded choice is listed only where it applies. */
  structure?: Parameters<typeof catalogDefinition>[4],
): Promise<CatalogDefinition> {
  const registry = Parts.get(config)?.registry;
  if (!registry) return { definition, pending: {} };
  // a chunk of its own, loaded at the first form's read: the start bundle carries none of the catalog's names
  return (await import('./choices.js')).catalogDefinition(engine, registry, definition, params, structure);
}

export const Look: BuiltInFeature<LookOptions> = featureWithOptions<LookOptions>(
  lookFeature(),
  { wrapped: optional(PD.Boolean(true)), presets: optional(PD.Value<readonly StructPreset[]>([])) },
  (_, o) => lookFeature(o),
);

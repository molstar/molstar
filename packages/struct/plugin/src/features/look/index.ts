/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

// The `look` feature (plugin › Presets, plugin › Themes): the presets registry with the engine's presets wrapped, the
// themes as providers and the scene's palette, style layers compiled into the engine, the look's defaults.

import { ParamDefinition as PD } from '@molstar/core/util/param-definition';
import { ChainIdColorThemeProvider } from '@molstar/graphics/theme/color/chain-id';
import { ElementSymbolColorThemeProvider } from '@molstar/graphics/theme/color/element-symbol';
import { EntityIdColorThemeProvider } from '@molstar/graphics/theme/color/entity-id';
import { ResidueNameColorThemeProvider } from '@molstar/graphics/theme/color/residue-name';
import { SecondaryStructureColorThemeProvider } from '@molstar/graphics/theme/color/secondary-structure';
import { SequenceIdColorThemeProvider } from '@molstar/graphics/theme/color/sequence-id';
import { UncertaintyColorThemeProvider } from '@molstar/graphics/theme/color/uncertainty';
import { UniformColorThemeProvider } from '@molstar/graphics/theme/color/uniform';
import { mergeRegistryEntries } from '@molstar/plugin/registry/merge';
import { Carbohydrate } from '@molstar/plugin/registry/structure/carbohydrate';
import { Line } from '@molstar/plugin/registry/structure/line';
import type { PluginRegistryEntry } from '@molstar/plugin/spec';
import type { StructureRepresentationPresetProvider } from '@molstar/plugin/state/builder/structure/representation-presets/types';
import { optional } from '../../models/scene-edit.js';
import type { Ref } from '../../models/scene-types.js';
import { type BuiltInFeature, featureWithOptions, type StructFeature, type StructFeatureContext } from '../../spec.js';
import { storesOf } from '../settings/index.js';
import { type ApplyDeps, loadSaved, presetCommands } from './apply.js';
import { layerCommands, layerReresolution, StructLayersModel } from './layers.js';
import { LookLevel, lookCommands, lookOverrides } from './look-defaults.js';
import { autoPreset, PurePresets, type StructPreset } from './presets.js';
import { StructPresetsModel } from './presets-model.js';
import { themeCommands } from './theme-commands.js';
import { PaletteLevel, StructThemesModel } from './themes.js';
import { EngineWrappedPresets, type WrappedPreset } from './wrapped.js';

export {
  CommonPresetParams,
  component,
  repr,
  type StructPreset,
  type StructureFacts,
  type PresetResult,
} from './presets.js';
export type { PresetInfo } from './presets-model.js';
export type { ThemeInfo, ThemePreview, ThemeTarget } from './themes.js';
export type { StyleLayer, StyleLayerKind } from '../../models/looks.js';

/** `plugin.models.looks`: the scene's palette, style layers per structure, a representation's overrides of the look. */
export interface StructLooksModel {
  readonly palette: PaletteLevel['palette'];
  layers: StructLayersModel['layers'];
  /** The look's values a representation has its own value of (F-LOOK-2). */
  overrides(representation: Ref): readonly string[];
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

/** The color themes the look offers beside those the representations bring. */
export const LookThemes: PluginRegistryEntry = {
  structure: {
    themes: {
      color: [
        ChainIdColorThemeProvider,
        EntityIdColorThemeProvider,
        ElementSymbolColorThemeProvider,
        ResidueNameColorThemeProvider,
        SequenceIdColorThemeProvider,
        SecondaryStructureColorThemeProvider,
        UncertaintyColorThemeProvider,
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
}
const Parts = new WeakMap<object, LookParts>();

export function lookFeature(options: LookOptions = {}): StructFeature {
  const wrapped: WrappedPreset[] = options.wrapped === false ? [] : EngineWrappedPresets();
  const providers = new Map<string, StructureRepresentationPresetProvider>(
    wrapped.map((w) => [w.preset.id, w.provider]),
  );
  return {
    id: 'look',
    title: 'Looks',
    depends: ['scene', 'component', 'representation'],
    engine: { registry: [mergeRegistryEntries(LookThemes, Carbohydrate, Line, ...wrapped.map((w) => w.entry))] },
    models(ctx: StructFeatureContext) {
      const scene = ctx.models.scene;
      const fromFeatures = ctx.composed.flatMap((f) => f.presets ?? []);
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
      const palette = new PaletteLevel(ctx.config.themes.palette.default);
      const look = new LookLevel(ctx.engine);
      const themes = new StructThemesModel(ctx.engine, scene, ctx.config, palette.palette);
      const layers = new StructLayersModel(ctx.engine, scene);
      const deps: ApplyDeps = {
        presets,
        wrapped: providers,
        palette: () => palette.palette.value,
        stores: () => storesOf(ctx.config),
      };
      Parts.set(ctx.config, { deps, palette, look, themes });
      const looks: StructLooksModel = {
        palette: palette.palette,
        layers: (s) => layers.layers(s),
        overrides: (r) => lookOverrides(ctx.engine, r),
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
      // a reaction, a behavior once the plugin has them: layers follow what their structure shows
      const reresolution = layerReresolution(ctx);
      const offSettle = ctx.settle.add(reresolution.settle);
      await loadSaved(parts.deps);
      return () => {
        offSettle();
        reresolution.dispose();
        offLook();
        offPalette();
        parts.look.dispose();
        Parts.delete(ctx.config);
      };
    },
  };
}

export const Look: BuiltInFeature<LookOptions> = featureWithOptions<LookOptions>(
  lookFeature(),
  { wrapped: optional(PD.Boolean(true)), presets: optional(PD.Value<readonly StructPreset[]>([])) },
  (_, o) => lookFeature(o),
);

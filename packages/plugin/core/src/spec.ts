/**
 * Copyright (c) 2018-2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 * @author Alexander Rose <alexander.rose@weirdbyte.de>
 */

import type { PartialCanvas3DProps } from '@molstar/graphics/canvas3d/canvas3d';
import type { PluginStateAnimation } from '@molstar/plugin/state/animation/model';
import type { DataFormatProvider } from '@molstar/plugin/state/formats/provider';
import type { StateAction, StateTransformer } from '@molstar/core/state';
import type { PluginConfigItem } from '@molstar/plugin/config';
import type { PluginLayoutStateProps } from '@molstar/plugin/layout';
import type { ParticleRepresentationProvider } from '@molstar/graphics/repr/particles/representation';
import type { StructureRepresentationProvider } from '@molstar/graphics/repr/structure/representation';
import type { VolumeRepresentationProvider } from '@molstar/graphics/repr/volume/representation';
import type { ColorTheme } from '@molstar/graphics/theme/color';
import type { SizeTheme } from '@molstar/graphics/theme/size';
import type { StructureSelectionQuery } from '@molstar/plugin/state/queries/structure/query';
import type { TrajectoryHierarchyPresetProvider } from '@molstar/plugin/state/builder/structure/hierarchy-presets/types';
import type { StructureRepresentationPresetProvider } from '@molstar/plugin/state/builder/structure/representation-presets/types';
import type { LociLabelProvider } from '@molstar/plugin/state/manager/loci-label';
import type { MarkdownExtension } from '@molstar/plugin/state/manager/markdown-extensions';
import type { PluginDragAndDropEntry } from '@molstar/plugin/state/manager/drag-and-drop';
import type { BondProvider } from '@molstar/model/model/structure/structure/unit/bonds/provider';
import type { AssetManager } from '@molstar/core/util/assets';
import type { CanvasEffect } from '@molstar/graphics/canvas3d/effects/effect-list';
import type { PassSet } from '@molstar/graphics/canvas3d/passes/pass-set';
import type { PluginExtensionProvider } from '@molstar/plugin/extension-kinds';

export { PluginSpec };

interface PluginSpec {
  /** Providers registered by `PluginContext.init()`, in order, before behaviors are initialized. */
  registry?: readonly PluginRegistryEntry[];
  behaviors: PluginSpec.Behavior[];
  canvas3d?: PartialCanvas3DProps;
  layout?: {
    initial?: Partial<PluginLayoutStateProps>;
  };
  config?: [PluginConfigItem, unknown][];
  /** Called once per `PluginContext`; `undefined` uses a new `DefaultAssetManager` that the plugin disposes. */
  assetManager?: PluginSpec.AssetManagerFactory;
}

/**
 * A plain record of providers grouped by registry. Entries are pure data: providers only, with no behaviors, config,
 * or functions run at registration. See `PluginContext.register`.
 */
export interface PluginRegistryEntry {
  readonly structure?: {
    readonly themes?: PluginRegistryEntry.Themes;
    readonly representations?: readonly StructureRepresentationProvider<any>[];
    readonly presets?: {
      readonly hierarchy?: readonly TrajectoryHierarchyPresetProvider<any, any>[];
      readonly representation?: readonly StructureRepresentationPresetProvider<any, any>[];
    };
    readonly selectionQueries?: readonly StructureSelectionQuery[];
    /** Where bonds can come from besides the built-in computation (`PluginContext.bondProviders`). */
    readonly bondProviders?: readonly BondProvider<any>[];
  };
  readonly volume?: {
    readonly themes?: PluginRegistryEntry.Themes;
    readonly representations?: readonly VolumeRepresentationProvider<any>[];
  };
  readonly particles?: {
    readonly themes?: PluginRegistryEntry.Themes;
    readonly representations?: readonly ParticleRepresentationProvider<any>[];
  };
  readonly formats?: readonly DataFormatProvider[];
  readonly lociLabels?: readonly LociLabelProvider[];
  readonly markdownExtensions?: readonly MarkdownExtension[];
  readonly dragAndDrop?: readonly PluginDragAndDropEntry[];
  readonly actions?: readonly (StateAction | StateTransformer | PluginSpec.Action)[];
  readonly animations?: readonly PluginStateAnimation[];
  readonly canvas3d?: {
    /**
     * Post-processing effects the plugin's canvas draws (`PluginContext.canvas3dEffects`): the output chain's and the
     * compose program's, each by its id (its key in the canvas's `postprocessing` props)
     */
    readonly effects?: readonly CanvasEffect[];
    /**
     * Optional passes of the canvas's context (`PluginContext.canvas3dPasses`): WBOIT, DPOIT, the volume pass, the clip
     * ghost, illumination, multi-sampling; each absent one falls back as an unsupported one does
     */
    readonly passes?: PassSet;
  };
  /**
   * Providers of the kinds extensions define (`definePluginExtensionKind`, e.g. the shader backgrounds' presets), by
   * the kind's id: counted per plugin (`PluginContext.extensionProviders`), their conflicts found with the rest of the
   * registration, what a kind derives of them (an entry) registered in place of what it derived before
   */
  readonly kinds?: { readonly [kind: string]: readonly PluginExtensionProvider[] };
}

export namespace PluginRegistryEntry {
  export interface Themes {
    readonly color?: readonly ColorTheme.Provider<any, any>[];
    readonly size?: readonly SizeTheme.Provider<any, any>[];
  }
}

namespace PluginSpec {
  /**
   * Provides a plugin's `managers.asset`. Return a new manager per call, or one shared by several plugins with
   * `disposeWithPlugin: false`.
   */
  export type AssetManagerFactory = () => {
    manager: AssetManager;
    /** Whether `PluginContext.dispose()` disposes the manager; `true` when omitted. */
    disposeWithPlugin?: boolean;
  };

  export interface Action {
    action: StateAction | StateTransformer;
    /* constructible react component with <action.customControl /> */
    customControl?: any;
    autoUpdate?: boolean;
  }

  export function Action(
    action: StateAction | StateTransformer,
    params?: {
      customControl?: any /* constructible react component with <action.customControl /> */;
      autoUpdate?: boolean;
    },
  ): Action {
    return { action, customControl: params && params.customControl, autoUpdate: params && params.autoUpdate };
  }

  export interface Behavior {
    transformer: StateTransformer;
    defaultParams?: any;
  }

  export function Behavior<T extends StateTransformer>(
    transformer: T,
    defaultParams: Partial<StateTransformer.Params<T>> = {},
  ): Behavior {
    return { transformer, defaultParams };
  }
}

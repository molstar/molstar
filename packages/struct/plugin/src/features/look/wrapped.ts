/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

// The engine's presets, wrapped (plugin › Presets › Wrapped): until each is ported, an engine preset is a `StructPreset`
// with `wrapped: true` and no `build`. It applies for real inside the command's run (the run's checkpoint is its undo):
// the cells it made under the structure are tagged as the preset's afterwards. No preview, no dry run.

import { ParamDefinition as PD } from '@molstar/core/util/param-definition';
import type { PluginRegistryEntry } from '@molstar/plugin/spec';
import {
  AutoLodPreset,
  AutoLodPresetEntry,
} from '@molstar/plugin/state/builder/structure/representation-presets/auto-lod';
import {
  CoarseSurfacePreset,
  CoarseSurfacePresetEntry,
} from '@molstar/plugin/state/builder/structure/representation-presets/coarse-surface';
import {
  IllustrativePreset,
  IllustrativePresetEntry,
} from '@molstar/plugin/state/builder/structure/representation-presets/illustrative';
import {
  MesoscalePreset,
  MesoscalePresetEntry,
} from '@molstar/plugin/state/builder/structure/representation-presets/mesoscale';
import {
  MolecularSurfacePreset,
  MolecularSurfacePresetEntry,
} from '@molstar/plugin/state/builder/structure/representation-presets/molecular-surface';
import {
  ProteinAndNucleicPreset,
  ProteinAndNucleicPresetEntry,
} from '@molstar/plugin/state/builder/structure/representation-presets/protein-and-nucleic';
import type { StructureRepresentationPresetProvider } from '@molstar/plugin/state/builder/structure/representation-presets/types';
import type { StructPreset } from './presets.js';

/** An engine preset as the plugin wraps it: the preset, the engine's provider and the entry that registers it. */
export interface WrappedPreset {
  readonly preset: StructPreset;
  readonly provider: StructureRepresentationPresetProvider;
  readonly entry: PluginRegistryEntry;
}

/**
 * A wrapped preset over an engine provider: its id the provider's alias, its params the provider's (read without a
 * structure: the common ones), `applies` the provider's `isApplicable` on the structure where it has one.
 */
export function wrapEnginePreset(
  provider: StructureRepresentationPresetProvider,
  entry: PluginRegistryEntry,
  info: { id?: string; group?: string } = {},
): WrappedPreset {
  return {
    provider,
    entry,
    preset: {
      id: info.id ?? provider.alias ?? provider.id,
      kind: 'representation',
      title: provider.display.name,
      ...(provider.display.description ? { description: provider.display.description } : {}),
      group: info.group ?? provider.display.group ?? 'Miscellaneous',
      // the engine's params need the structure and the engine: a wrapped preset's form is its common params
      params: () => ({}) as PD.Params,
      wrapped: true,
    },
  };
}

/** The catalog's presets not ported yet, in the catalog's order. */
export function EngineWrappedPresets(): WrappedPreset[] {
  return [
    wrapEnginePreset(ProteinAndNucleicPreset, ProteinAndNucleicPresetEntry, { group: 'Basic' }),
    wrapEnginePreset(CoarseSurfacePreset, CoarseSurfacePresetEntry, { group: 'Surfaces' }),
    wrapEnginePreset(MolecularSurfacePreset, MolecularSurfacePresetEntry, { group: 'Surfaces' }),
    wrapEnginePreset(IllustrativePreset, IllustrativePresetEntry, { group: 'Illustrative' }),
    wrapEnginePreset(AutoLodPreset, AutoLodPresetEntry, { group: 'Large systems' }),
    wrapEnginePreset(MesoscalePreset, MesoscalePresetEntry, { group: 'Large systems' }),
  ];
}

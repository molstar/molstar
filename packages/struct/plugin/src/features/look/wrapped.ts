/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

// The engine's presets, wrapped (plugin › Presets › Wrapped): until each is ported, an engine preset is a `StructPreset`
// with `wrapped: true` and no `build`. It is a static stub (id, title, group, description): the engine's provider and
// its registry entry load on first apply (`import()`), registered then. It applies for real inside the command's run
// (the run's checkpoint is its undo); the cells it made under the structure are tagged as the preset's afterwards. No
// preview, no dry run.

import type { ParamDefinition as PD } from '@molstar/core/util/param-definition';
import type { PluginRegistryEntry } from '@molstar/plugin/spec';
import type { StructureRepresentationPresetProvider } from '@molstar/plugin/state/builder/structure/representation-presets/types';
import type { StructPreset } from './presets.js';

/** What a wrapped preset loads on first apply: the engine's provider and the entry that registers it. */
export interface WrappedLoaded {
  readonly provider: StructureRepresentationPresetProvider;
  readonly entry: PluginRegistryEntry;
}

/** An engine preset as the plugin wraps it: the preset (a stub) and how to load what it applies with. */
export interface WrappedPreset {
  readonly preset: StructPreset;
  load(): Promise<WrappedLoaded>;
}

function wrapped(
  id: string,
  title: string,
  group: string,
  description: string,
  icon: string,
  load: () => Promise<WrappedLoaded>,
): WrappedPreset {
  return {
    // the engine's params need the structure and the engine: a wrapped preset's form is its common params
    preset: {
      id,
      kind: 'representation',
      title,
      group,
      description,
      icon,
      params: () => ({}) as PD.Params,
      wrapped: true,
    },
    load,
  };
}

/** The catalog's presets not ported yet, in the catalog's order (titles and descriptions as the engine's). */
export function EngineWrappedPresets(): WrappedPreset[] {
  return [
    wrapped(
      'protein-and-nucleic',
      'Protein & Nucleic',
      'Basic',
      'Shows proteins as Cartoon and RNA/DNA as Gaussian Surface.',
      'worm',
      async () => {
        const m = await import('@molstar/plugin/state/builder/structure/representation-presets/protein-and-nucleic');
        return { provider: m.ProteinAndNucleicPreset, entry: m.ProteinAndNucleicPresetEntry };
      },
    ),
    wrapped(
      'coarse-surface',
      'Coarse Surface',
      'Surfaces',
      'Shows polymers and lipids as coarse Gaussian Surface.',
      'cloud',
      async () => {
        const m = await import('@molstar/plugin/state/builder/structure/representation-presets/coarse-surface');
        return { provider: m.CoarseSurfacePreset, entry: m.CoarseSurfacePresetEntry };
      },
    ),
    wrapped(
      'molecular-surface',
      'Molecular Surface',
      'Surfaces',
      'Show everything in molecular surface representation with illustrative colors.',
      'surface',
      async () => {
        const m = await import('@molstar/plugin/state/builder/structure/representation-presets/molecular-surface');
        return { provider: m.MolecularSurfacePreset, entry: m.MolecularSurfacePresetEntry };
      },
    ),
    wrapped(
      'illustrative',
      'Illustrative',
      'Illustrative',
      'Show everything in spacefill representation with illustrative colors and ignore light.',
      'spacefill',
      async () => {
        const m = await import('@molstar/plugin/state/builder/structure/representation-presets/illustrative');
        return { provider: m.IllustrativePreset, entry: m.IllustrativePresetEntry };
      },
    ),
    wrapped(
      'auto-lod',
      'Automatic Detail',
      'Large systems',
      'Shows more (or less) detailed representations automatically based on camera distance.',
      'gauge',
      async () => {
        const m = await import('@molstar/plugin/state/builder/structure/representation-presets/auto-lod');
        return { provider: m.AutoLodPreset, entry: m.AutoLodPresetEntry };
      },
    ),
    wrapped(
      'mesoscale',
      'Mesoscale',
      'Large systems',
      'Show everything in spacefill representation with instance-granularity and level-of-detail tuned for large particle scenes.',
      'hexagon',
      async () => {
        const m = await import('@molstar/plugin/state/builder/structure/representation-presets/mesoscale');
        return { provider: m.MesoscalePreset, entry: m.MesoscalePresetEntry };
      },
    ),
  ];
}

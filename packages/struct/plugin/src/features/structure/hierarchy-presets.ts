/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

// The engine's hierarchy presets, 5.x's in its order (plugin › Scene › Switches): what `structure.apply-hierarchy`
// applies to a loaded structure (v5's Source panel's Preset). A chunk of its own, registered by the feature's `init`.

import { AllModelsHierarchyPresetEntry } from '@molstar/plugin/state/builder/structure/hierarchy-presets/all-models';
import { CrystalContactsHierarchyPresetEntry } from '@molstar/plugin/state/builder/structure/hierarchy-presets/crystal-contacts';
import { DefaultHierarchyPresetEntry } from '@molstar/plugin/state/builder/structure/hierarchy-presets/default';
import { SupercellHierarchyPresetEntry } from '@molstar/plugin/state/builder/structure/hierarchy-presets/supercell';
import { UnitcellHierarchyPresetEntry } from '@molstar/plugin/state/builder/structure/hierarchy-presets/unitcell';
import { EmptyPresetEntry } from '@molstar/plugin/state/builder/structure/representation-presets/empty';

/** The presets, and the empty representation preset they apply here: the plugin applies its own after (one step). */
export const HierarchyPresetEntries = [
  EmptyPresetEntry,
  DefaultHierarchyPresetEntry,
  AllModelsHierarchyPresetEntry,
  UnitcellHierarchyPresetEntry,
  SupercellHierarchyPresetEntry,
  CrystalContactsHierarchyPresetEntry,
];

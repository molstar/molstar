/**
 * Copyright (c) 2023-2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author Sebastian Bittrich <sebastian.bittrich@rcsb.org>
 * @author David Sehnal <david.sehnal@gmail.com>
 */

import { PluginBehavior } from '@molstar/engine/behavior/behavior';
import type { PluginRegistryEntry } from '@molstar/engine/spec';
import { ChemicalComponentPreset, ChemicalCompontentTrajectoryHierarchyPreset } from './representation.js';

export const wwPDBChemicalComponentDictionary = PluginBehavior.create<{}>({
  name: 'wwpdb-chemical-component-dictionary',
  category: 'representation',
  display: {
    name: 'wwPDB Chemical Compontent Dictionary',
    description: 'Custom representation for data loaded from the CCD.',
  },
  ctor: class extends PluginBehavior.Handler<{}> {
    private unregisterEntry: (() => void) | undefined;

    register(): void {
      const entry: PluginRegistryEntry = {
        structure: {
          presets: {
            hierarchy: [ChemicalCompontentTrajectoryHierarchyPreset],
            representation: [ChemicalComponentPreset],
          },
        },
      };
      this.unregisterEntry = this.ctx.register(entry);
    }

    update() {
      return false;
    }

    unregister() {
      this.unregisterEntry?.();
      this.unregisterEntry = undefined;
    }
  },
  params: () => ({}),
});

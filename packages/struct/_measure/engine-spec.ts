/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

// The bare engine specs `sizes.mjs` measures. The minimal one is what a minimal composition needs (mmCIF and BinaryCIF, the
// cartoon and ball-and-stick representations with their default themes, the default hierarchy preset and two
// representation presets) and no dynamic behaviors: the engine's static built-ins are made by `init()` in any case.

import type { PluginSpec } from '@molstar/engine/spec';
import { Mmcif } from '@molstar/engine/state/formats/trajectory/mmcif';
import { Cartoon } from '@molstar/engine/registry/structure/cartoon';
import { BallAndStick } from '@molstar/engine/registry/structure/ball-and-stick';
import { DefaultHierarchyPresetEntry } from '@molstar/engine/state/builder/structure/hierarchy-presets/default';
import { PolymerCartoonPresetEntry } from '@molstar/engine/state/builder/structure/representation-presets/polymer-cartoon';
import { AtomicDetailPresetEntry } from '@molstar/engine/state/builder/structure/representation-presets/atomic-detail';

export const MinimalEngineSpec = (): PluginSpec => ({
  registry: [
    Mmcif,
    Cartoon,
    BallAndStick,
    DefaultHierarchyPresetEntry,
    PolymerCartoonPresetEntry,
    AtomicDetailPresetEntry,
  ],
  behaviors: [],
});

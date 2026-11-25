/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

import { isBounded, itWithin } from '@molstar/test-harness/timing';
import { describe, expect } from 'vitest';
import { autoPreset, PurePresets, presetValues, type StructureFacts } from '../presets.js';

// A pure preset's build (plugin › Presets, Performance): the catalog on a structure's facts, 10,000 atoms in the quick
// lane, 1,000,000 within one frame (16 ms) in the heavy lane. A build reads facts only: its cost is the nodes it writes.
function facts(atoms: number): StructureFacts {
  return {
    atoms,
    residues: atoms / 8,
    polymerResidues: atoms / 8,
    polymerGaps: atoms / 4000,
    entityKinds: ['polymer', 'non-polymer', 'branched', 'water'],
    hasCarbohydrates: true,
    hasConfidence: false,
    models: 1,
    mesoscale: false,
    coarse: false,
    size: atoms > 100_000 ? 'gigantic' : 'medium',
  };
}

describe("a pure preset's build", () => {
  itWithin('the catalog builds on the facts of 10,000 atoms (quick) and 1,000,000 within a frame (heavy)', (within) => {
    const f = facts(isBounded(within) ? 1_000_000 : 10_000);
    const auto = autoPreset(() => ({ gapRatio: 3, qualityTheme: undefined }));
    const nodes = within(16, () => {
      let n = 0;
      for (const preset of PurePresets) n += preset.build!(f, presetValues(preset, f) as never).nodes.length;
      n += auto.choose!(f, presetValues(auto, f) as never).id.length > 0 ? 1 : 0;
      return n;
    });
    expect(nodes).toBeGreaterThan(5);
  });
});

/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

import { SymmetryOperator } from '@molstar/core/math/geometry/symmetry-operator';
import { Mat4 } from '@molstar/core/math/linear-algebra';
import { Structure } from '@molstar/model/model/structure/structure/structure';
import type { Unit } from '@molstar/model/model/structure/structure/unit';
import { isBounded, itWithin } from '@molstar/test-harness/timing';
import { afterAll, beforeAll, describe, expect } from 'vitest';
import { load1cbs, type SceneTestPlugin, sceneTestPlugin } from '../../../models/_test/scene-fixture.js';
import { structureFacts } from '../../../models/look-facts.js';
import { autoPreset, PurePresets, presetValues } from '../presets.js';

// A preset's work at scale (plugin › Presets, Performance): the facts, the O(n) part, of a real structure of 1,000,000
// atoms (1CBS's units repeated by translations) off the frame, and the catalog's pure builds on them within one frame;
// the quick lane runs 10,000 atoms, unbounded.

/** One frame (ms): the catalog's builds on a structure's facts. */
const Frame = 16;
/** The facts of 1,000,000 atoms, computed off the frame once per structure version (ms; the scene's facts' bound). */
const FactsMs = 250;

let p: SceneTestPlugin;
let base: Structure;
beforeAll(async () => {
  p = await sceneTestPlugin();
  const one = await load1cbs(p.engine);
  base = p.engine.state.data.cells.get(one.structure)!.obj!.data as Structure;
});
afterAll(() => p.dispose());

/** `base`'s units repeated `copies` times, each copy moved. */
function repeated(copies: number) {
  const units: Unit[] = [];
  let id = 0;
  for (let i = 0; i < copies; i++) {
    const op = SymmetryOperator.create(`c${i}`, Mat4.fromTranslation(Mat4(), [i * 50, 0, 0]));
    for (const u of base.units) units.push(u.applyOperator(id++, op));
  }
  return Structure.create(units);
}

describe("a preset's work at scale", () => {
  itWithin(
    'facts of 1,000,000 atoms off the frame, the catalog built on them within one (10,000 atoms in the quick lane)',
    (within) => {
      const atoms = isBounded(within) ? 1_000_000 : 10_000;
      const large = repeated(Math.ceil(atoms / base.elementCount));
      expect(large.elementCount).toBeGreaterThanOrEqual(atoms);
      let t0 = performance.now();
      const facts = within(FactsMs, () => structureFacts(large, 'engine'));
      const factsMs = performance.now() - t0;
      expect(facts.atoms).toBe(large.elementCount);
      expect(facts.size).toBe(isBounded(within) ? 'huge' : 'medium');
      const auto = autoPreset(() => ({ gapRatio: 3, qualityTheme: undefined }));
      t0 = performance.now();
      const nodes = within(Frame, () => {
        let n = 0;
        for (const preset of PurePresets) n += preset.build!(facts, presetValues(preset, facts) as never).nodes.length;
        return n + (auto.choose!(facts, presetValues(auto, facts) as never).id ? 1 : 0);
      });
      const buildsMs = performance.now() - t0;
      if (isBounded(within))
        process.stdout.write(
          `preset facts of ${large.elementCount} atoms: ${factsMs.toFixed(1)} ms; the catalog's builds ${buildsMs.toFixed(2)} ms\n`,
        );
      expect(nodes).toBeGreaterThan(5);
    },
    120_000,
  );
});

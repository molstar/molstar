/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

// Facts and the Entities group at scale (plugin › Scene, Performance): a structure's facts of 1,000,000 atoms are
// computed off the frame (a read never computes them), and the Entities of 2,000 chains list under a frame once
// computed. The large structures are 1CBS's units repeated by translations; the quick lane runs smaller ones, unbounded.

import { afterAll, beforeAll, describe, expect } from 'vitest';
import { isBounded, itWithin } from '@molstar/test-harness/timing';
import { Mat4 } from '@molstar/core/math/linear-algebra';
import { SymmetryOperator } from '@molstar/core/math/geometry/symmetry-operator';
import { Structure } from '@molstar/model/model/structure/structure/structure';
import type { Unit } from '@molstar/model/model/structure/structure/unit';
import { load1cbs, type SceneTestPlugin, sceneTestPlugin } from '../../../models/_test/scene-fixture.js';
import { entityRows, surveyStructure } from '../../../models/scene-facts.js';

/** One frame (ms). */
const Frame = 16;
/** The facts of 1,000,000 atoms: computed off the frame within this (ms). */
const FactsMs = 250;

let p: SceneTestPlugin;
let one: Awaited<ReturnType<typeof load1cbs>>;
let base: Structure;
beforeAll(async () => {
  p = await sceneTestPlugin();
  one = await load1cbs(p.engine);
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

/** A structure node made for one run, its data swapped for `data` (nothing computed for it yet). */
async function loadedAs(data: Structure, label: string) {
  const loaded = await load1cbs(p.engine, label);
  (p.engine.state.data.cells.get(loaded.structure)!.obj as { data: Structure }).data = data;
  return loaded;
}

describe('facts and Entities at scale', () => {
  itWithin(
    'facts of 1,000,000 atoms (10,000 in the quick lane): the read is pending at once, the pass runs off the frame',
    async (within) => {
      const atoms = isBounded(within) ? 1_000_000 : 10_000;
      const large = repeated(Math.ceil(atoms / base.elementCount));
      expect(large.elementCount).toBeGreaterThanOrEqual(atoms);
      let t0 = performance.now();
      within(FactsMs, () => surveyStructure(large, 'auth'));
      const passMs = performance.now() - t0;
      const loaded = await loadedAs(large, 'facts');
      t0 = performance.now();
      const facts = within(1, () => p.models.scene.facts(loaded.structure));
      const readMs = performance.now() - t0;
      if (isBounded(within))
        process.stdout.write(
          `scene facts of ${large.elementCount} atoms: the pass ${passMs.toFixed(1)} ms, the read ${readMs.toFixed(3)} ms\n`,
        );
      expect(facts.value).toBe('pending');
      await p.settle();
      const f = facts.value;
      if (f === 'pending') throw new Error('still pending');
      expect(f.atoms).toBe(large.elementCount);
      await p.run('structure.remove', { structure: loaded.structure });
    },
    120_000,
  );

  itWithin(
    'Entities of 2,000 chains (200 in the quick lane) list under a frame once computed',
    async (within) => {
      const chains = isBounded(within) ? 2000 : 200;
      const large = repeated(Math.ceil(chains / base.units.length));
      const survey = surveyStructure(large, 'auth');
      expect(survey.chains.length).toBeGreaterThanOrEqual(chains);
      let t0 = performance.now();
      within(Frame, () => entityRows(p.models.scene.get(one.structure)!, survey));
      const rowsMs = performance.now() - t0;

      const loaded = await loadedAs(large, 'chains');
      p.models.scene.children(loaded.structure, 'entities');
      await p.settle();
      t0 = performance.now();
      within(Frame, () => {
        for (const e of p.models.scene.children(loaded.structure, 'entities').value)
          p.models.scene.children(e.id).value;
      });
      if (isBounded(within))
        process.stdout.write(
          `Entities of ${survey.chains.length} chains: rows ${rowsMs.toFixed(2)} ms, listed ${(performance.now() - t0).toFixed(2)} ms\n`,
        );
      const polymer = p.models.scene
        .children(loaded.structure, 'entities')
        .value.find((e) => e.label.includes('RETINOIC'))!;
      expect(p.models.scene.children(polymer.id).value.length).toBeGreaterThanOrEqual(Math.floor(chains / 3));
      await p.run('structure.remove', { structure: loaded.structure });
    },
    120_000,
  );
});

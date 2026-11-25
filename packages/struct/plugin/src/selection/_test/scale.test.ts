/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

// The selection at scale (plugin › Performance): a keyword resolved on 1,000,000 atoms under a frame once compiled; a
// toggle costs the residue, not the selection's size. The large structures are 1CBS's units repeated by
// translations; the quick lane runs smaller ones, unbounded.

import { afterAll, beforeAll, describe, expect } from 'vitest';
import { isBounded, itWithin, ratioWithin } from '@molstar/test-harness/timing';
import { OrderedSet } from '@molstar/core/data/int/ordered-set';
import { Mat4 } from '@molstar/core/math/linear-algebra';
import { SymmetryOperator } from '@molstar/core/math/geometry/symmetry-operator';
import { StructureElement } from '@molstar/model/model/structure/structure/element';
import { Structure } from '@molstar/model/model/structure/structure/structure';
import type { Unit } from '@molstar/model/model/structure/structure/unit';
import { load1cbs, type SceneTestPlugin, sceneFeatures, sceneTestPlugin } from '../../models/_test/scene-fixture.js';
import { Selection } from '../../features/selection/index.js';
import { StructSelectionModel } from '../model.js';
import type { StructTargetReader } from '../reader.js';

/** One frame (ms). */
const Frame = 16;
/**
 * A toggle on the whole structure selected: at most this many times one on a selection of one atom per unit (as many
 * units, a thousandth of the atoms): the cost is the residue's units and a native copy of the unit map, never the atoms.
 */
const ToggleRatio = 3;
/** Two toggles on 1,000,000 atoms selected (ms): a small part of a frame. */
const ToggleMs = 1;

let p: SceneTestPlugin;
let base: Structure;
let targets: StructTargetReader;
beforeAll(async () => {
  p = await sceneTestPlugin({ features: [...sceneFeatures(), Selection] });
  const one = await load1cbs(p.engine);
  base = p.engine.state.data.cells.get(one.structure)!.obj!.data as Structure;
  targets = (p.plugin as unknown as { targets: StructTargetReader }).targets;
});
afterAll(() => p.dispose());

function repeated(copies: number) {
  const units: Unit[] = [];
  let id = 0;
  for (let i = 0; i < copies; i++) {
    const op = SymmetryOperator.create(`c${i}`, Mat4.fromTranslation(Mat4(), [i * 50, 0, 0]));
    for (const u of base.units) units.push(u.applyOperator(id++, op));
  }
  return Structure.create(units);
}

async function loadedAs(data: Structure, label: string) {
  const loaded = await load1cbs(p.engine, label);
  (p.engine.state.data.cells.get(loaded.structure)!.obj as { data: Structure }).data = data;
  return loaded;
}

describe('the selection at scale', () => {
  itWithin(
    'a keyword on 1,000,000 atoms (10,000 in the quick lane) resolves under a frame; again, a lookup',
    async (within) => {
      const atoms = isBounded(within) ? 1_000_000 : 10_000;
      const large = repeated(Math.ceil(atoms / base.elementCount));
      const loaded = await loadedAs(large, 'keyword');
      const t = { structures: [loaded.structure], select: { keyword: 'protein' } };
      targets.resolveLoci({ structures: [loaded.structure], select: { keyword: 'water' } }); // compiled, warm
      const t0 = performance.now();
      const r = within(Frame, () => targets.resolveLoci(t));
      console.info(`keyword on ${large.elementCount} atoms: ${(performance.now() - t0).toFixed(1)} ms`);
      expect(r.loci.get(loaded.structure)!.elements.length).toBe(large.units.length / base.units.length);
      within(0.5, () => targets.resolveLoci(t));
      await p.run('structure.remove', { structure: loaded.structure });
    },
    120_000,
  );

  itWithin(
    "a toggle costs the residue, not the selection's size (1,000,000 atoms selected; 10,000 in the quick lane)",
    async (within) => {
      const atoms = isBounded(within) ? 1_000_000 : 10_000;
      const large = repeated(Math.ceil(atoms / base.elementCount));
      const loaded = await loadedAs(large, 'toggle');
      // two models, one holding a residue, one the whole structure: a toggle twice leaves each as it was
      const model = () =>
        new StructSelectionModel({
          config: p.plugin.config,
          targets,
          structure: (ref) => p.models.scene.structureData(ref),
          maxRanges: () => 1000,
        });
      const one = model();
      const all = model();
      // a click's residue: one residue of one unit (the address names it in every copy)
      const copies = targets.resolveLoci({ structures: [loaded.structure], select: { address: 'A:50' } });
      const l = copies.loci.get(loaded.structure)!;
      const residue = {
        ...copies,
        loci: new Map([[loaded.structure, StructureElement.Loci(l.structure, [l.elements[0]])]]),
      };
      const everything = targets.resolveLoci({ structures: [loaded.structure], select: { all: true } });
      const whole = everything.loci.get(loaded.structure)!;
      const firstAtoms = StructureElement.Loci(
        whole.structure,
        whole.elements.map((e) => ({ unit: e.unit, indices: OrderedSet.ofSingleton(OrderedSet.getAt(e.indices, 0)) })),
      );
      one.apply('set', { ...everything, loci: new Map([[loaded.structure, firstAtoms]]) }, 'element');
      all.apply('set', everything, 'element');
      const toggles = (m: StructSelectionModel) => () => {
        m.apply('toggle', residue, 'element');
        m.apply('toggle', residue, 'element');
      };
      ratioWithin(within, ToggleRatio, toggles(one), toggles(all));
      const t1 = performance.now();
      within(ToggleMs, toggles(all));
      console.info(`two toggles on ${large.elementCount} atoms selected: ${(performance.now() - t1).toFixed(3)} ms`);
      expect(all.atoms).toBe(large.elementCount);
      await p.run('structure.remove', { structure: loaded.structure });
    },
    120_000,
  );
});

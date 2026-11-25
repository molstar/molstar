/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

// The selection at scale (plugin › Performance): a keyword resolved on 1,000,000 atoms under a frame once compiled; a
// toggle costs the residue, not the selection's size. The large structures are 1CBS's units repeated by
// translations; the quick lane runs smaller ones, unbounded.

import { afterAll, beforeAll, describe, expect } from 'vitest';
import { isBounded, itWithin } from '@molstar/test-harness/timing';
import { OrderedSet } from '@molstar/core/data/int/ordered-set';
import { Mat4 } from '@molstar/core/math/linear-algebra';
import { SymmetryOperator } from '@molstar/core/math/geometry/symmetry-operator';
import { StructureElement } from '@molstar/model/model/structure/structure/element';
import { Structure } from '@molstar/model/model/structure/structure/structure';
import type { Unit } from '@molstar/model/model/structure/structure/unit';
import { load1cbs, type SceneTestPlugin, sceneFeatures, sceneTestPlugin } from '../../models/_test/scene-fixture.js';
import { Selection } from '../../features/selection/index.js';
import type { StructTargetReader } from '../reader.js';

/** One frame (ms). */
const Frame = 16;
/**
 * A toggle on the whole structure selected: at most this many times one on a selection of one atom per unit (as many
 * units, a thousandth of the atoms): the cost is the residue's units and a native copy of the unit map, never the atoms.
 */
const ToggleRatio = 3;
/** Two toggles through the command with 1,000,000 atoms selected (ms): a small part of a frame. */
const ToggleMs = 2;
/**
 * Keywords slower than a frame on 1,000,000 atoms (ms), about 2.5x their time on an M4: those whose engine query tests
 * atom by atom (hydrogens, non-standard residues) or by atom names per residue (the backbone, the side chains), and
 * ligands (a polymer-connected test per residue). The others resolve under a frame.
 */
const KeywordMs: Readonly<Record<string, number>> = {
  hydrogens: 50,
  'non-standard': 50,
  ligand: 160,
  backbone: 250,
  sidechain: 300,
};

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
    'every built-in keyword on 1,000,000 atoms (10,000 in the quick lane) resolves within its bound; again, a lookup',
    async (within) => {
      const atoms = isBounded(within) ? 1_000_000 : 10_000;
      const large = repeated(Math.ceil(atoms / base.elementCount));
      const loaded = await loadedAs(large, 'keyword');
      targets.resolveLoci({ structures: [loaded.structure], select: { keyword: 'water' } }); // compiled, warm
      const times: string[] = [];
      const slow: string[] = [];
      for (const k of targets.keywords) {
        const t = { structures: [loaded.structure], select: { keyword: k.name } };
        const t0 = performance.now();
        targets.resolveLoci(t);
        const ms = performance.now() - t0;
        times.push(`${k.name} ${ms.toFixed(1)}`);
        if (isBounded(within))
          slow.push(...(ms < (KeywordMs[k.name] ?? Frame) ? [] : [`${k.name} ${ms.toFixed(1)} ms`]));
        within(0.5, () => targets.resolveLoci(t));
      }
      console.info(`keywords on ${large.elementCount} atoms (ms): ${times.join(', ')}`);
      expect(slow).toEqual([]);
      const protein = targets.resolveLoci({ structures: [loaded.structure], select: { keyword: 'protein' } });
      expect(protein.loci.get(loaded.structure)!.elements.length).toBe(large.units.length / base.units.length);
      await p.run('structure.remove', { structure: loaded.structure });
    },
    120_000,
  );

  itWithin(
    "a toggle through its command costs the residue, not the selection's size (1,000,000 atoms; 10,000 quick)",
    async (within) => {
      const atoms = isBounded(within) ? 1_000_000 : 10_000;
      const large = repeated(Math.ceil(atoms / base.elementCount));
      const loaded = await loadedAs(large, 'toggle');
      const model = p.models.selection;
      // a click's residue: one residue of one unit (the address names it in every copy), as exact atoms
      const copies = targets.resolveLoci({ structures: [loaded.structure], select: { address: 'A:50' } });
      const l = copies.loci.get(loaded.structure)!;
      const residue = StructureElement.Loci(l.structure, [l.elements[0]]);
      const target = { structures: [loaded.structure], select: { bundle: StructureElement.Bundle.fromLoci(residue) } };
      const everything = targets.resolveLoci({ structures: [loaded.structure], select: { all: true } });
      const whole = everything.loci.get(loaded.structure)!;
      // as many units, a thousandth of the atoms: what differs is the atoms only
      const firstAtoms = StructureElement.Loci(
        whole.structure,
        whole.elements.map((e) => ({ unit: e.unit, indices: OrderedSet.ofSingleton(OrderedSet.getAt(e.indices, 0)) })),
      );
      /** The best of `rounds` pairs of toggles through the command, from `selected`. */
      const best = async (selected: StructureElement.Loci, rounds = 7) => {
        model.apply('set', { ...everything, loci: new Map([[loaded.structure, selected]]) }, 'element');
        await p.settle();
        let ms = Number.POSITIVE_INFINITY;
        for (let i = 0; i < rounds; i++) {
          const t0 = performance.now();
          await p.plugin.commands.run('selection.toggle', { target, granularity: 'element' });
          await p.plugin.commands.run('selection.toggle', { target, granularity: 'element' });
          ms = Math.min(ms, performance.now() - t0);
        }
        return ms;
      };
      const small = await best(firstAtoms);
      const big = await best(whole);
      console.info(
        `two toggles through the command, ${large.elementCount} atoms selected: ${big.toFixed(3)} ms (${small.toFixed(3)} ms with one atom per unit)`,
      );
      expect(model.atoms).toBe(large.elementCount);
      if (isBounded(within)) {
        expect(big).toBeLessThan(ToggleRatio * small);
        expect(big).toBeLessThan(ToggleMs);
      }
      model.clear();
      await p.run('structure.remove', { structure: loaded.structure });
    },
    120_000,
  );
});

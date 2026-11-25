/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

// @module-tag heavy

// Facts and the Entities group at scale (plugin › Scene, Performance): a structure's facts of 1,000,000 atoms are
// computed off the frame (a read never computes them), and the Entities of 2,000 chains list under a frame once
// computed. The large structures are 1CBS's units repeated by translations.

import { afterAll, beforeAll, describe, expect, it } from 'vitest';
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

/** The structure node's data swapped for `data` (its version kept: nothing computed for it yet). */
function swapIn(data: Structure) {
  const cell = p.engine.state.data.cells.get(one.structure)!;
  (cell.obj as { data: Structure }).data = data;
}

function best(n: number, f: () => void) {
  let t = Number.POSITIVE_INFINITY;
  for (let i = 0; i < n; i++) {
    const t0 = performance.now();
    f();
    t = Math.min(t, performance.now() - t0);
  }
  return t;
}

describe('facts and Entities at scale', () => {
  it('facts of 1,000,000 atoms: the read is pending at once, the pass runs off the frame', async () => {
    const large = repeated(Math.ceil(1_000_000 / base.elementCount));
    expect(large.elementCount).toBeGreaterThanOrEqual(1_000_000);
    const survey = best(3, () => surveyStructure(large));
    swapIn(large);
    let read = 0;
    const t0 = performance.now();
    const facts = p.models.scene.facts(one.structure);
    read = performance.now() - t0;
    expect(facts.value).toBe('pending');
    await p.settle();
    const f = facts.value;
    if (f === 'pending') throw new Error('still pending');
    expect(f.atoms).toBe(large.elementCount);
    expect(read).toBeLessThan(1);
    expect(survey).toBeLessThan(FactsMs);
    console.info(`facts of ${large.elementCount} atoms: read ${read.toFixed(3)} ms, pass ${survey.toFixed(1)} ms`);
  });

  it('Entities of 2,000 chains list under a frame once computed', async () => {
    const large = repeated(Math.ceil(2000 / base.units.length));
    const survey = surveyStructure(large);
    expect(survey.chains.length).toBeGreaterThanOrEqual(2000);
    const node = p.models.scene.get(one.structure)!;
    const build = best(5, () => entityRows(node, survey));
    expect(build).toBeLessThan(Frame);

    const two = await load1cbs(p.engine, 'chains');
    (p.engine.state.data.cells.get(two.structure)!.obj as { data: Structure }).data = large;
    p.models.scene.children(two.structure, 'entities');
    await p.settle();
    const list = best(5, () => {
      const entities = p.models.scene.children(two.structure, 'entities').value;
      for (const e of entities) p.models.scene.children(e.id).value;
    });
    const polymer = p.models.scene.children(two.structure, 'entities').value.find((e) => e.label.includes('RETINOIC'))!;
    expect(p.models.scene.children(polymer.id).value.length).toBeGreaterThanOrEqual(Math.floor(2000 / 3));
    expect(list).toBeLessThan(Frame);
    console.info(
      `Entities of ${survey.chains.length} chains: rows ${build.toFixed(2)} ms, listed ${list.toFixed(2)} ms`,
    );
  });
});

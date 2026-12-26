/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

// `representation.hide` and `representation.show` (plugin › Scene › Commands, Hide and show): a transparency layer over
// the target, one step each; show takes the hides back, a wider one from the target alone.

import { StructureElement } from '@molstar/model/model/structure/structure/element';
import { StructureProperties } from '@molstar/model/model/structure/structure/properties';
import { afterAll, afterEach, beforeAll, beforeEach, describe, expect, it } from 'vitest';
import {
  clearScene,
  load1cbs,
  type SceneTestPlugin,
  sceneFeatures,
  sceneTestPlugin,
} from '../../../models/_test/scene-fixture.js';
import { QueryLanguages } from '../../../selection/languages.js';
import { Selection } from '../../selection/index.js';

let p: SceneTestPlugin;
let one: Awaited<ReturnType<typeof load1cbs>>;
beforeAll(async () => {
  p = await sceneTestPlugin({ features: [...sceneFeatures(), QueryLanguages, Selection] });
});
afterAll(() => p.dispose());
beforeEach(async () => {
  one = await load1cbs(p.engine);
  await p.settle();
});
afterEach(async () => {
  await p.run('selection.clear').catch(() => undefined);
  await clearScene(p.engine);
  await p.settle();
});

const layers = (s = one.structure) =>
  p.models.looks.layers(s).value.map(({ kind, value, target }) => ({ kind, value, target }));
const tree = () => JSON.stringify(p.engine.state.data.tree.toJSON?.() ?? [...p.engine.state.data.cells.keys()]);
/** The transparency drawn at last on a residue of the cartoon; undefined: none said. */
const seen = (residue: number) => {
  const structure = p.models.scene.structureData(one.structure)!;
  let value: number | undefined;
  for (const c of p.engine.state.data.tree.children.get(one.cartoon)?.values() ?? []) {
    const { params, transformer } = p.engine.state.data.cells.get(c)!.transform;
    if (!transformer.definition.name.startsWith('transparency')) continue;
    for (const l of (params as { layers: { value: number; bundle: StructureElement.Bundle }[] }).layers) {
      const loc = StructureElement.Location.create(structure);
      let is = false;
      StructureElement.Loci.forEachLocation(
        StructureElement.Bundle.toLoci(l.bundle, structure),
        (x) => {
          is ||= StructureProperties.residue.auth_seq_id(x) === residue;
        },
        loc,
      );
      if (is) value = l.value;
    }
  }
  return value;
};
const steps = () => p.models.history.steps.value.length;

describe('representation.hide and representation.show', () => {
  it('hides the selection as a transparency layer, one step; undo shows it again', async () => {
    await p.run('selection.set', { target: 'A:10-20' });
    const before = steps();
    expect((await p.run('representation.hide', { target: 'selection' })).changed).toBe(true);
    expect(steps()).toBe(before + 1);
    // the selection is held as a compiled query, never the live selection
    expect(layers()).toEqual([
      {
        kind: 'transparency',
        value: 1,
        target: { select: { expression: expect.anything() } },
      },
    ]);
    expect((await p.run('representation.hide', { target: 'selection' })).changed).toBe(false);
    await p.run('history.undo');
    expect(layers()).toEqual([]);
  });

  it('hide then show restores the same look: the layers and the engine tree as before', async () => {
    const look = layers();
    const cells = tree();
    await p.run('representation.hide', { target: 'ligand' });
    expect(tree()).not.toBe(cells);
    const before = steps();
    expect((await p.run('representation.show', { target: 'ligand' })).changed).toBe(true);
    expect(steps()).toBe(before + 1);
    expect(layers()).toEqual(look);
    expect(tree()).toBe(cells);
    expect((await p.run('representation.show', { target: 'ligand' })).changed).toBe(false);
  });

  it('show inside a wider hide takes that part out of the hide', async () => {
    await p.run('representation.hide', { target: 'A:1-50' });
    await p.run('representation.show', { target: 'A:10-20' });
    expect(layers().map((l) => l.value)).toEqual([1]);
    expect(seen(12)).toBeUndefined();
    expect(seen(9)).toBe(1);
  });

  it("showing gives back what was there before the hide: a person's transparency, part by part", async () => {
    const add = (target: string, value: number) =>
      p.run('representation.add-layer', { target, kind: 'transparency', value });
    await add('A:45-60', 0.5);
    await p.run('representation.hide', { target: 'polymer' });
    expect([seen(50), seen(20)]).toEqual([1, 1]);
    await p.run('representation.show', { target: 'A:45-60' });
    expect([seen(50), seen(20)]).toEqual([0.5, 1]);
    // of a second part, and one that reaches out of what was shown already
    await p.run('representation.show', { target: 'A:18-22' });
    await p.run('representation.show', { target: 'A:40-46' });
    expect([seen(50), seen(45), seen(42), seen(20), seen(30)]).toEqual([0.5, 0.5, undefined, undefined, 1]);
    // hidden again as a whole, then a part, then the rest: as it was
    await p.run('representation.hide', { target: 'polymer' });
    expect([seen(50), seen(20), seen(30)]).toEqual([1, 1, 1]);
    await p.run('representation.hide', { target: 'A:50' });
    await p.run('representation.show', { target: 'polymer' });
    expect(layers().map((l) => l.value)).toEqual([0.5]);
    expect((await p.run('representation.show', { target: 'polymer' })).changed).toBe(false);
  });

  it('an empty target is refused and changes nothing', async () => {
    const before = steps();
    await expect(p.run('representation.hide', { target: 'selection' })).rejects.toMatchObject({
      code: expect.stringMatching(/^struct\.(selection\.empty|target\.not-found)$/),
    });
    await expect(p.run('representation.hide', { target: 'resn HOHX' })).rejects.toMatchObject({
      code: 'struct.target.not-found',
    });
    expect(steps()).toBe(before);
    expect(layers()).toEqual([]);
  });

  it('a target over several structures hides in each, one step', async () => {
    const two = await load1cbs(p.engine, '1cbs-b');
    await p.settle();
    const before = steps();
    await p.run('representation.hide', {
      target: { structures: [one.structure, two.structure], select: { keyword: 'ligand' } },
    });
    expect(steps()).toBe(before + 1);
    expect(layers(one.structure)).toHaveLength(1);
    expect(layers(two.structure)).toHaveLength(1);
    await p.run('representation.show', {
      target: { structures: [one.structure, two.structure], select: { keyword: 'ligand' } },
    });
    expect(layers(one.structure)).toEqual([]);
    expect(layers(two.structure)).toEqual([]);
  });
  it("a person's transparency layer is no hide: it survives hide then show, at the target's place or elsewhere", async () => {
    await p.run('representation.add-layer', { target: 'ligand', kind: 'transparency', value: 0.5 });
    await p.run('representation.add-layer', { target: 'polymer', kind: 'transparency', value: 0.5 });
    const mine = layers();
    expect((await p.run('representation.hide', { target: 'ligand' })).changed).toBe(true);
    expect(layers().map((l) => l.value)).toEqual([0.5, 0.5, 1]);
    await p.run('representation.show', { target: 'ligand' });
    expect(layers()).toEqual(mine);
  });

  // the atom menu's target: `scene.pick`'s exact atoms (a bundle); a layer writes them as each structure's query
  const picked = (address: string, s = one.structure) => ({
    structures: [s],
    select: { bundle: p.plugin.targets.resolve({ structures: [s], select: { address } }).byStructure.get(s)!.bundle },
  });

  it("a pick's atoms (a bundle: the atom menu's) hide as a query, one step; show takes the hide back", async () => {
    const before = steps();
    expect((await p.run('representation.hide', { target: picked('A:12') })).changed).toBe(true);
    expect(steps()).toBe(before + 1);
    expect(layers()).toEqual([
      { kind: 'transparency', value: 1, target: { select: { expression: expect.anything() } } },
    ]);
    expect((await p.run('representation.hide', { target: picked('A:12') })).changed).toBe(false);
    expect((await p.run('representation.show', { target: picked('A:12') })).changed).toBe(true);
    expect(layers()).toEqual([]);
  });

  it("a pick's atoms color as a query (`representation.color`), one step; its query selects those atoms only", async () => {
    const before = steps();
    expect((await p.run('representation.color', { target: picked('A:12'), color: 0xf28e2b })).changed).toBe(true);
    expect(steps()).toBe(before + 1);
    const [layer] = p.models.looks.layers(one.structure).value;
    expect(layer).toMatchObject({
      kind: 'color',
      value: 0xf28e2b,
      target: { select: { expression: expect.anything() } },
    });
    const atoms = (t: unknown) => p.plugin.targets.resolve(t as never).count.atoms;
    expect(atoms({ structures: [one.structure], select: layer.target.select })).toBe(atoms('A:12'));
  });

  it('show where no hide covers the target: nothing hides it, no step', async () => {
    await p.run('representation.hide', { target: 'A:1-10' });
    const before = steps();
    const r = await p.run('representation.show', { target: 'ligand' });
    expect(r).toMatchObject({ changed: false, message: 'Nothing hides it' });
    expect(steps()).toBe(before);
    expect(layers().map((l) => l.value)).toEqual([1]);
  });
});

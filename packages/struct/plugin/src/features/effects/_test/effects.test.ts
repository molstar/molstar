/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

import { StateTree } from '@molstar/core/state';
import { afterAll, afterEach, beforeAll, beforeEach, describe, expect, it } from 'vitest';
import {
  clearScene,
  load1cbs,
  type SceneTestPlugin,
  sceneTestPlugin,
  sceneFeatures,
} from '../../../models/_test/scene-fixture.js';
import { Effects } from '../index.js';

// v5's effects as commands (plugin › Effects): each one step, one cell per representation, undone exactly.
let p: SceneTestPlugin;
let one: Awaited<ReturnType<typeof load1cbs>>;
beforeAll(async () => {
  p = await sceneTestPlugin({ features: [...sceneFeatures(), Effects] });
});
afterAll(() => p.dispose());
beforeEach(async () => {
  one = await load1cbs(p.engine);
});
afterEach(() => clearScene(p.engine));

const tree = () => JSON.stringify(StateTree.toJSON(p.engine.state.data.tree));
const under = (ref: string, name: string) =>
  [...(p.engine.state.data.tree.children.get(ref)?.values() ?? [])]
    .map((c) => p.engine.state.data.cells.get(c)!)
    .filter((c) => c.transform.transformer.definition.name === name);
const steps = () => p.models.history.steps.value.length;

describe('structure effects (F-QA-FIDELITY)', () => {
  it('explode and unwind write one cell under the representation, update it, and 0 takes it away: each one step', async () => {
    const start = tree();
    const before = steps();
    await p.run('structure.explode', { t: 0.5 });
    expect(steps()).toBe(before + 1);
    expect(under(one.cartoon, 'explode-structure-representation-3d').map((c) => c.transform.params)).toEqual([
      { t: 0.5 },
    ]);
    await p.run('structure.explode', { t: 1 });
    expect(under(one.cartoon, 'explode-structure-representation-3d')).toHaveLength(1);
    expect(under(one.cartoon, 'explode-structure-representation-3d')[0].transform.params).toEqual({ t: 1 });
    expect((await p.run('structure.explode', { t: 1 })).changed).toBe(false);

    await p.run('structure.unwind', {});
    expect(under(one.cartoon, 'unwind-structure-assembly-representation-3d')[0].transform.params).toEqual({ t: 1 });
    await p.run('structure.explode', { t: 0 });
    await p.run('structure.unwind', { t: 0 });
    expect(tree()).toBe(start);
    expect((await p.run('structure.explode', { t: 0 })).changed).toBe(false);
  });

  it('a step undoes to the exact tree', async () => {
    const start = tree();
    await p.run('structure.explode', { t: 0.3 });
    expect(tree()).not.toBe(start);
    await p.plugin.commands.run('history.undo', {});
    await p.settle();
    expect(tree()).toBe(start);
  });

  it('theme strength keeps the kinds not given and takes the effect away when all are 1', async () => {
    await p.run('structure.theme-strength', { overpaint: 0.5 });
    const cell = () => under(one.cartoon, 'theme-strength-representation-3d')[0];
    expect(cell().transform.params).toMatchObject({ overpaintStrength: 0.5, wiggleStrength: 1 });
    await p.run('structure.theme-strength', { wiggle: 0.2 });
    expect(cell().transform.params).toMatchObject({ overpaintStrength: 0.5, wiggleStrength: 0.2 });
    await p.run('structure.theme-strength', { overpaint: 1, wiggle: 1 });
    expect(under(one.cartoon, 'theme-strength-representation-3d')).toHaveLength(0);
  });

  it('the bounding box is a shape under the structure: v5 defaults, then its params, then off', async () => {
    await p.run('structure.bounding-box', {});
    const box = () => under(one.structure, 'structure-bounding-box-3d');
    expect(box()).toHaveLength(1);
    expect(box()[0].transform.params).toMatchObject({ radius: 0.05, color: 0xff0000 });
    await p.run('structure.bounding-box', { radius: 0.2, color: '#00ff00' });
    expect(box()[0].transform.params).toMatchObject({ radius: 0.2, color: 0x00ff00 });
    await expect(p.run('structure.bounding-box', { color: 'nonsense' })).rejects.toMatchObject({
      code: 'struct.effects.bad-color',
    });
    await p.run('structure.bounding-box', { on: false });
    expect(box()).toHaveLength(0);
  });

  it('taking an effect off what shows nothing is unchanged, not refused; one set is not carried to a representation added later', async () => {
    await p.run('structure.explode', { t: 0.5 });
    await p.run('representation.remove', { ref: one.cartoon });
    expect((await p.run('structure.explode', { t: 0 })).changed).toBe(false);
    expect((await p.run('structure.theme-strength', { overpaint: 1 })).changed).toBe(false);
    await expect(p.run('structure.explode', { t: 0.5 })).rejects.toMatchObject({
      code: 'struct.effects.no-representation',
    });
    // a representation made after it: no cell of the effect under it (v5's behaviour)
    await p.run('structure.explode', { t: 0 }).catch(() => undefined);
    const added = await p.engine.builders.structure.representation.addRepresentation(one.polymer, { type: 'cartoon' });
    expect(under(added.ref, 'explode-structure-representation-3d')).toHaveLength(0);
  });

  it('with no representation it is refused with its code', async () => {
    await clearScene(p.engine);
    await expect(p.run('structure.explode', {})).rejects.toBeTruthy();
    one = await load1cbs(p.engine);
    await p.run('representation.remove', { ref: one.cartoon });
    await expect(p.run('structure.unwind', {})).rejects.toMatchObject({ code: 'struct.effects.no-representation' });
  });
});

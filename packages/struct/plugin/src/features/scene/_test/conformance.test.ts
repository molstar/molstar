/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

import { Mat4 } from '@molstar/core/math/linear-algebra';
import { afterAll, beforeAll, describe, expect, it } from 'vitest';
import { checkConformance } from '../../../commands/conformance.js';
import { countingProperty } from '../../../models/_test/property-fixture.js';
import { exampleCif, load1cbs, type SceneTestPlugin, sceneTestPlugin } from '../../../models/_test/scene-fixture.js';

// The scene's commands through the conformance suite (plugin › Commands › Conformance) on a loaded 1CBS: each with
// args that change something, so its effect, its step and its undo are checked (the core's run has no structure).
let p: SceneTestPlugin;
let one: Awaited<ReturnType<typeof load1cbs>>;
let nmr: Awaited<ReturnType<typeof load1cbs>>;
const property = countingProperty('conformance-property');
beforeAll(async () => {
  p = await sceneTestPlugin();
  p.engine.customStructureProperties.register(property.provider, false);
  one = await load1cbs(p.engine);
  nmr = await load1cbs(p.engine, '1grm', exampleCif('1grm_updated.cif'));
});
afterAll(() => p.dispose());

describe('the scene conformance', () => {
  it('every scene command conforms on a loaded structure: params, when, results, effect, undo', async () => {
    const cases: Record<string, object> = {
      'scene.set-visibility': { node: one.cartoon, visible: false },
      'scene.describe': { hidden: true },
      // a read; with no view attached it is blocked (the pick itself: `pick.test.ts`)
      'scene.pick': { point: [0, 0] },
      // a read: a node's params for a view's form
      'scene.read-node': { node: one.cartoon },
      'structure.set-assembly': { structure: one.structure, assembly: 'model' },
      'structure.set-model': { structure: nmr.structure, model: 1 },
      'structure.set-symmetry': { structure: one.structure, symmetry: 'symmetry-mates', params: { radius: 2 } },
      'structure.set-bonds': { structure: one.structure, provider: 'per-unit' },
      'structure.show-unit-cell': { structure: one.structure, visible: true },
      'structure.transform': { structure: one.structure, matrix: Mat4.fromTranslation(Mat4(), [1, 0, 0]) },
      'structure.reset-transform': { structure: one.structure },
      'structure.remove': { structure: one.structure },
      'structure.compute-properties': { structure: one.structure, properties: ['conformance-property'] },
      // a read: the custom properties that apply (v5's Source panel's)
      'structure.list-properties': { structure: one.structure },
      // v5's Source panel's hierarchy preset: the trajectory made again
      'structure.apply-hierarchy': { structure: one.structure, preset: 'preset-trajectory-default' },
      'component.add': { target: 'water', label: 'Water' },
      'component.modify': { ref: one.polymer, by: 'union', target: 'ligand' },
      'component.rename': { ref: one.polymer, label: 'Protein' },
      'component.set-visibility': { ref: one.polymer, visible: false },
      'component.remove': { ref: one.polymer },
      'component.list': {},
      'contents.get': { structure: one.structure },
      'contents.set-visibility': { structure: one.structure, target: 'water', visible: false },
      'representation.set': { target: 'ligand', type: 'ball-and-stick' },
      'representation.update': { ref: one.cartoon, path: 'type.params.alpha', value: 0.5 },
      'representation.remove': { ref: one.cartoon },
      'representation.set-visibility': { ref: one.cartoon, visible: false },
      'representation.hide': { target: 'ligand' },
      'representation.show': { target: 'ligand' },
      // the camera's named views (headless: the pending camera)
      'camera.save-view': { name: 'Front' },
    };
    const skip = Object.fromEntries(
      p.plugin.commands.commands.value.filter((c) => c.id.startsWith('history.')).map((c) => [c.id, "the core's"]),
    );
    const findings = await checkConformance(p.plugin, { cases, skip });
    expect(findings).toEqual([]);
    // each of these changed something, so its undo was checked
    expect(property.computed()).toBeGreaterThan(0);
    // every case named a registered command
    const ids = new Set(p.plugin.commands.commands.value.map((c) => c.id));
    expect(Object.keys(cases).filter((id) => !ids.has(id))).toEqual([]);
  });
});

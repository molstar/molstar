/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

import { afterAll, beforeAll, describe, expect, it } from 'vitest';
import { clearFontAtlasCache, setCanvasModule } from '@molstar/graphics/geo/geometry/text/font-atlas';
import { checkConformance } from '../../commands/conformance.js';
import { load1cbs, type SceneTestPlugin, sceneFeatures, sceneTestPlugin } from '../../models/_test/scene-fixture.js';
import { Focus } from '../../features/focus/index.js';
import { Measurement } from '../../features/measurement/index.js';
import { Selection } from '../../features/selection/index.js';
import { QueryLanguages } from '../languages.js';
import { fakeFont } from './font.js';

// The selection's, the focus's and the measurements' commands through the conformance suite (plugin › Commands ›
// Conformance) on a loaded 1CBS: the live selection's and the focus's runs change no document, named selections and
// measurements are steps that undo.
let p: SceneTestPlugin;
beforeAll(async () => {
  // a font that draws nothing: measurement labels in Node
  fakeFont();
  p = await sceneTestPlugin({ features: [...sceneFeatures(), QueryLanguages, Selection, Focus, Measurement] });
  await load1cbs(p.engine);
});
afterAll(async () => {
  await p.dispose();
  setCanvasModule(undefined);
  clearFontAtlasCache();
});

describe('the selection conformance', () => {
  it('every selection, focus and measurement command conforms: params, when, results, effect, undo', async () => {
    const own = (id: string) =>
      /^(selection|focus|measurement)\.|^representation\.(hide|show)$|^camera\.save-view$/.test(id);
    const cases: Record<string, object> = {
      'selection.set': { target: 'ligand' },
      'selection.add': { target: 'A:1.CA', granularity: 'element' },
      'selection.remove': { target: 'ligand' },
      'selection.toggle': { target: 'A:2.CA', granularity: 'element' },
      'selection.extend': { target: 'A:3.CA', granularity: 'element' },
      'selection.all': {},
      'selection.clear': {},
      'selection.previous': {},
      'selection.restore': { index: 0 },
      'selection.invert': {},
      'selection.around': { radius: 3 },
      'selection.expand': { by: 'chain' },
      'selection.set-mode': { mode: 'select' },
      'selection.set-granularity': { level: 'element' },
      'selection.save-named': { name: 'Ligand', target: 'ligand' },
      'selection.apply-named': { name: 'Ligand' },
      'selection.remove-named': { name: 'Ligand' },
      // generated (plugin › Commands › Generated): 1CBS's chain and entities
      'selection.set.chain.A': {},
      'selection.set.entity.1': {},
      'selection.set.entity.2': {},
      'selection.set.entity.3': {},
      'focus.set': { target: 'ligand' },
      'focus.clear': {},
      'focus.again': {},
      'focus.history': {},
      'focus.keep': {},
      'measurement.add-distance': { a: 'A:1.CA', b: 'A:2.CA' },
      'measurement.add-angle': { a: 'A:1.CA', b: 'A:2.CA', c: 'A:3.CA' },
      'measurement.add-dihedral': { a: 'A:1.CA', b: 'A:2.CA', c: 'A:3.CA', d: 'A:4.CA' },
      'measurement.add-label': { target: 'ligand' },
      'measurement.add-orientation': { target: 'ligand' },
      'measurement.add-plane': { target: 'ligand' },
      'measurement.set-visibility': { ref: 'none', visible: false },
      'measurement.remove': { ref: 'none' },
      'measurement.list': {},
      'measurement.set-options': { values: { distanceUnitLabel: 'nm' } },
      'measurement.add': { kind: 'distance', targets: ['A:5.CA', 'A:6.CA'] },
      // a pick short of complete: the last one runs `measurement.add` (its own commit run and step, tested apart)
      'measurement.start': { kind: 'angle', from: 'A:7.CA' },
      'measurement.pick': { target: 'A:8.CA' },
      'measurement.cancel': {},
      // the selection bar's Hide and Show (composed with the selection)
      'representation.hide': { target: 'ligand' },
      'representation.show': { target: 'ligand' },
      // the named views (composed with the focus; headless: the pending camera)
      'camera.save-view': { name: 'Front' },
    };
    const skip = Object.fromEntries(
      p.plugin.commands.commands.value.filter((c) => !own(c.id)).map((c) => [c.id, "the scene's"]),
    );
    const findings = await checkConformance(p.plugin, { cases, skip });
    expect(findings).toEqual([]);
    const ids = p.plugin.commands.commands.value.map((c) => c.id).filter(own);
    expect(ids.filter((id) => !(id in cases))).toEqual([]);
  });
});

/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

import { StructureElement } from '@molstar/model/model/structure/structure/element';
import { StateTree } from '@molstar/core/state';
import { afterAll, afterEach, beforeAll, beforeEach, describe, expect, it, vi } from 'vitest';
import { checkConformance } from '../../../commands/conformance.js';
import {
  clearScene,
  load1cbs,
  type SceneTestPlugin,
  sceneFeatures,
  sceneTestPlugin,
} from '../../../models/_test/scene-fixture.js';
import { component, Look, repr, type StructPreset } from '../index.js';

// The looks' edges on 1CBS: a host's presets that refuse, fail or name a type not composed; layers' refusals; every
// look command through the conformance suite.
const Refusing: StructPreset = {
  id: 'ext:membrane',
  kind: 'representation',
  title: 'Membrane',
  params: () => ({}),
  applies: () => 'Needs a membrane orientation',
  build: () => ({ nodes: [] }),
};
const Failing: StructPreset = {
  id: 'ext:failing',
  kind: 'representation',
  title: 'Failing',
  params: () => ({}),
  build: () => {
    throw new Error('the preset broke');
  },
};
/** Fails after its components are written: its second component's query is not one. */
const FailingLate: StructPreset = {
  id: 'ext:failing-late',
  kind: 'representation',
  title: 'Failing late',
  params: () => ({}),
  build: () => ({
    nodes: [component('polymer', 'Polymer', [repr('cartoon')]), component('not a query', 'Broken', [])],
  }),
};
const Unknown: StructPreset = {
  id: 'ext:unknown-type',
  kind: 'representation',
  title: 'Unknown type',
  params: () => ({}),
  build: () => ({
    nodes: [component('polymer', 'Polymer', [repr('no-such-type'), repr('cartoon', { color: 'no-such-theme' })])],
  }),
};

let p: SceneTestPlugin;
let one: Awaited<ReturnType<typeof load1cbs>>;
beforeAll(async () => {
  const look = Look.with({ wrapped: false, presets: [Refusing, Failing, FailingLate, Unknown] });
  p = await sceneTestPlugin({ features: [...sceneFeatures().filter((f) => f.id !== 'look'), look] });
});
afterAll(() => p.dispose());
beforeEach(async () => {
  one = await load1cbs(p.engine);
});
afterEach(() => clearScene(p.engine));

describe("a host's presets", () => {
  it('one that does not apply is refused with its reason; the registry says the same', async () => {
    expect(p.models.presets.applies(one.structure, 'ext:membrane').value).toBe('Needs a membrane orientation');
    await expect(p.run('structure.apply-preset', { preset: 'ext:membrane' })).rejects.toMatchObject({
      code: 'struct.preset.not-applicable',
    });
  });

  it('one that fails changes nothing (all or nothing)', async () => {
    const before = p.models.scene.children(one.structure, 'components').value.map((c) => c.id);
    await expect(p.run('structure.apply-preset', { preset: 'ext:failing', mode: 'replace' })).rejects.toMatchObject({
      code: 'struct.preset.failed',
    });
    expect(p.models.scene.children(one.structure, 'components').value.map((c) => c.id)).toEqual(before);
  });

  it('a failure after the removal, or partway through the write, rolls the whole preset back', async () => {
    const tree = () => JSON.stringify(StateTree.toJSON(p.engine.state.data.tree));
    const before = tree();
    const steps = p.models.history.steps.value.length;
    // after `component.remove` ran: the second component's query does not read
    await expect(
      p.run('structure.apply-preset', { preset: 'ext:failing-late', mode: 'replace' }),
    ).rejects.toMatchObject({
      code: 'struct.target.no-language',
    });
    expect(tree()).toBe(before);
    expect(p.models.history.steps.value.length).toBe(steps);
    // after the components were committed: the representations' themes throw
    const themes = p.engine.representation.structure.themes.colorThemeRegistry;
    const spy = vi.spyOn(themes, 'get').mockImplementation(() => {
      throw new Error('a theme broke');
    });
    try {
      await expect(
        p.run('structure.apply-preset', { preset: 'polymer-cartoon', mode: 'replace' }),
      ).rejects.toMatchObject({
        code: 'struct.preset.failed',
      });
    } finally {
      spy.mockRestore();
    }
    expect(tree()).toBe(before);
    expect(p.models.history.steps.value.length).toBe(steps);
  });

  it('a representation type or a theme not composed is skipped and said', async () => {
    await p.run('structure.apply-preset', { preset: 'ext:unknown-type', mode: 'replace' });
    expect(p.plugin.issues.value.map((i) => i.code)).toContain('struct.preset.missing-type');
    expect(p.plugin.issues.value.map((i) => i.code)).toContain('struct.preset.missing-theme');
    const polymer = p.models.scene.children(one.structure, 'components').value[0];
    expect(p.models.scene.children(polymer.id).value.length).toBe(1);
  });

  it('a saved look keeps what generalizes and says what it did not keep', async () => {
    await p.run('component.add', { target: 'ligand', label: 'Ligand' });
    await p.run('component.modify', {
      ref: p.models.scene.children(one.structure, 'components').value.find((c) => c.label === 'Ligand')!.id,
      by: 'union',
      target: 'water',
    });
    const r = await p.run<{ id: string }>('preset.save-current', { target: `@${one.structure}`, title: 'Partial' });
    expect(p.plugin.issues.value.map((i) => i.code)).toContain('struct.preset.not-kept');
    await p.run('preset.remove-saved', { id: r.data!.id });
  });
});

describe('style layers refuse', () => {
  it('an unknown kind (no size layers: the engine has none); atoms that are none (a bundle is written as a query)', async () => {
    await expect(
      p.run('representation.add-layer', { target: 'polymer', kind: 'size', value: 1 }),
    ).rejects.toMatchObject({ code: 'invalid', field: 'kind' });
    // a bundle is each structure's element-level query (plugin › Themes › Layers): an empty one selects nothing
    const bundle = StructureElement.Bundle.Empty;
    await expect(
      p.run('representation.add-layer', { target: { select: { bundle } }, kind: 'color', value: 'red' }),
    ).rejects.toMatchObject({ code: 'struct.target.not-found' });
  });
});

describe('the looks conformance', () => {
  it('every look command conforms on a loaded structure: params, when, results, effect, undo', async () => {
    const cases: Record<string, object> = {
      'structure.apply-preset': { preset: 'polymer-cartoon', mode: 'replace' },
      'preset.save-current': { target: `@${one.structure}`, title: 'Conformance' },
      'preset.remove-saved': { id: 'saved:none' },
      'representation.color': { target: 'polymer', color: 'orange' },
      'representation.add-layer': { target: 'polymer', kind: 'transparency', value: 0.5 },
      'representation.update-layer': { ref: `${one.structure}/looks/l1`, value: 'red' },
      'representation.move-layer': { ref: `${one.structure}/looks/l1`, to: 0 },
      'representation.remove-layer': { ref: `${one.structure}/looks/l1` },
      'representation.clear-layers': {},
      'representation.color-by': { target: 'polymer', theme: 'sequence-id' },
      'representation.set-palette': { palette: 'colorblind' },
      'annotation.list': { structure: one.structure },
      'annotation.apply': { structure: one.structure, id: 'sequence-id' },
      'look.set': { values: { quality: 'high' } },
      'look.reset': {},
      'representation.follow-look': { ref: one.cartoon },
      'look.get': {},
    };
    // a layer to update, move and remove: the conformance runs them on what is there
    await p.run('representation.color', { target: 'ligand', color: 'blue' });
    const ids = new Set(Object.keys(cases));
    const skip = Object.fromEntries(
      p.plugin.commands.commands.value.filter((c) => !ids.has(c.id)).map((c) => [c.id, 'not a look command']),
    );
    const findings = await checkConformance(p.plugin, { cases, skip });
    expect(findings).toEqual([]);
    const registered = new Set(p.plugin.commands.commands.value.map((c) => c.id));
    expect([...ids].filter((id) => !registered.has(id))).toEqual([]);
  });
});

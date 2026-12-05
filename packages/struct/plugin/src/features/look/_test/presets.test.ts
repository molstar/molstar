/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

import { Mat4, Vec3 } from '@molstar/core/math/linear-algebra';
import { StateTree } from '@molstar/core/state';
import { afterAll, afterEach, beforeAll, beforeEach, describe, expect, it } from 'vitest';
import {
  clearScene,
  exampleCif,
  load1cbs,
  type SceneTestPlugin,
  sceneFeatures,
  sceneTestPlugin,
} from '../../../models/_test/scene-fixture.js';
import { appliedFromTags } from '../../../models/looks.js';
import { Look } from '../index.js';
import { autoPreset, presetValues, type StructPreset } from '../presets.js';

// Presets on 1CBS (plugin › Presets): the full look (the engine's presets wrapped) beside the minimal spec's scene.
let p: SceneTestPlugin;
let one: Awaited<ReturnType<typeof load1cbs>>;
beforeAll(async () => {
  p = await sceneTestPlugin({ features: [...sceneFeatures().filter((f) => f.id !== 'look'), Look] });
});
afterAll(() => p.dispose());
beforeEach(async () => {
  one = await load1cbs(p.engine);
});
afterEach(() => clearScene(p.engine));

const components = () => p.models.scene.children(one.structure, 'components').value;
const labels = () => components().map((c) => c.label);
const tree = () => JSON.stringify(StateTree.toJSON(p.engine.state.data.tree));

describe('structure.apply-preset (F-STRUCT-5)', () => {
  it('a preset is one undo step: its components and representations, tagged, undone at once', async () => {
    const before = tree();
    const steps = p.models.history.steps.value.length;
    const r = await p.run<{ nodes: string[] }>('structure.apply-preset', {
      preset: 'polymer-and-ligand',
      mode: 'replace',
    });
    expect(r.changed).toBe(true);
    expect(p.models.history.steps.value.length).toBe(steps + 1);
    expect(p.models.history.steps.value[0].label).toBe('Preset: Polymer and ligand');
    // 1CBS has a polymer, a ligand (REA) and water; the empty components were dropped
    expect(labels()).toEqual(['Polymer', 'Ligand', 'Water']);
    for (const c of components()) expect(c.tags).toContain('preset:polymer-and-ligand');
    expect(r.data!.nodes.length).toBe(6);
    const applied = appliedFromTags(p.engine.state.data.cells.get(one.structure)!.transform.tags);
    expect(applied?.id).toBe('polymer-and-ligand');
    expect(p.models.presets.applied(one.structure).value?.id).toBe('polymer-and-ligand');
    await p.run('history.undo');
    expect(tree()).toBe(before);
  });

  it("keep-mine (the default) keeps the person's components and replaces the preset's, the load's look too", async () => {
    await p.run('component.add', { target: 'water', label: 'Mine' });
    await p.run('structure.apply-preset', { preset: 'polymer-cartoon' });
    // the load's polymer was its representation preset's (the engine's mark): replaced, not drawn twice
    expect(labels()).toEqual(['Mine', 'Polymer']);
    await p.run('structure.apply-preset', { preset: 'polymer-and-ligand' });
    expect(labels().filter((l) => l === 'Mine')).toEqual(['Mine']);
    expect(components().filter((c) => c.tags.includes('preset:polymer-cartoon'))).toEqual([]);
    expect(components().filter((c) => c.tags.includes('preset:polymer-and-ligand')).length).toBe(3);
  });

  it("keep-mine keeps the person's representations under a preset's component (EC-252)", async () => {
    await p.run('structure.apply-preset', { preset: 'polymer-cartoon', mode: 'replace' });
    const polymer = components()[0];
    await p.run('representation.set', { target: `@${polymer.id}`, type: 'spacefill' });
    await p.run('structure.apply-preset', { preset: 'polymer-and-ligand' });
    // the component stays with the person's spacefill; the preset's cartoon is the new preset's
    expect(labels().filter((l) => l === 'Polymer')).toEqual(['Polymer']);
    const reprs = p.models.scene.children(polymer.id).value;
    expect(reprs.length).toBe(2);
    expect(reprs.filter((r) => r.tags.includes('preset:polymer-and-ligand')).length).toBe(1);
    expect(reprs.filter((r) => !r.tags.some((t) => t.startsWith('preset:'))).length).toBe(1);
  });

  it('keep-mine on a moved component: the preset’s representations go under its transform (they move with it)', async () => {
    await p.run('structure.apply-preset', { preset: 'polymer-cartoon', mode: 'replace' });
    const polymer = components()[0];
    await p.run('representation.set', { target: `@${polymer.id}`, type: 'spacefill' });
    await p.run('component.transform', {
      ref: polymer.id,
      matrix: Mat4.fromTranslation(Mat4(), Vec3.create(10, 0, 0)),
    });
    await p.run('structure.apply-preset', { preset: 'polymer-and-ligand' });
    const state = p.engine.state.data;
    const parentOf = (ref: string) => state.cells.get(state.cells.get(ref)!.transform.parent)!;
    const reprs = p.models.scene.children(polymer.id).value;
    expect(reprs.length).toBe(2);
    // every representation of the component, the preset's too, under its conformation transform: the engine's builder
    // applies under a node's last decorator (`getApplyRoot`), so no adder has to
    for (const r of reprs) expect(parentOf(r.id).transform.transformer.definition.isDecorator).toBe(true);
  });

  it('a model with a confidence score is said to have one: local metric values, an AlphaFold entry', async () => {
    expect(p.models.presets.facts(one.structure).hasConfidence).toBe(false);
    const crn = exampleCif('1crn.cif');
    const local = await load1cbs(
      p.engine,
      'local',
      `${crn}loop_\n_ma_qa_metric_local.ordinal_id\n_ma_qa_metric_local.metric_value\n1 90.5\n#\n`,
    );
    expect(p.models.presets.facts(local.structure).hasConfidence).toBe(true);
    const af = await load1cbs(p.engine, 'af', crn.replace('_entry.id   1CRN', '_entry.id   AF-P01542-F1'));
    expect(p.models.presets.facts(af.structure).hasConfidence).toBe(true);
  });

  it('add mode adds beside, a same-named component gets "(2)"', async () => {
    await p.run('structure.apply-preset', { preset: 'polymer-cartoon', mode: 'add' });
    expect(labels()).toEqual(['Polymer', 'Polymer (2)']);
  });

  it("auto chooses by the facts: 1CBS is medium with no gap, polymer and ligand (the engine's choice)", async () => {
    const facts = p.models.presets.facts(one.structure);
    expect(facts.size).toBe('medium');
    expect(facts.atoms).toBeGreaterThan(1000);
    expect(facts.polymerGaps).toBe(0);
    await p.run('structure.apply-preset', { preset: 'auto', mode: 'replace' });
    const chosen = labels();
    expect(chosen).not.toEqual(['All']);
    await p.run('structure.apply-preset', { preset: 'polymer-and-ligand', mode: 'replace' });
    expect(chosen).toEqual(labels());
  });

  it("the auto rule's ratio: residues per gap above it pick polymer and ligand, at or below it atomic detail", () => {
    const base = p.models.presets.facts(one.structure);
    const pick = (gapRatio: number, polymerResidues: number, polymerGaps: number) => {
      const auto = autoPreset(() => ({ gapRatio, qualityTheme: undefined }));
      const facts = { ...base, size: 'medium' as const, polymerResidues, polymerGaps };
      return auto.choose!(facts, presetValues(auto, facts) as never).id;
    };
    // the engine: residues / gaps > 3 (core's presets/auto.ts)
    expect(pick(3, 100, 0)).toBe('polymer-and-ligand'); // infinite
    expect(pick(3, 100, 33)).toBe('polymer-and-ligand'); // 3.03
    expect(pick(3, 99, 33)).toBe('atomic-detail'); // exactly 3
    expect(pick(3, 100, 34)).toBe('atomic-detail'); // 2.94
    expect(pick(1e9, 100, 1)).toBe('atomic-detail');
    // the fallback is the engine's small branch: carbohydrate symbols on
    const auto = autoPreset(() => ({ gapRatio: 3, qualityTheme: undefined }));
    const facts = { ...base, size: 'medium' as const, polymerResidues: 99, polymerGaps: 33 };
    const small = { ...base, size: 'small' as const };
    const fallback = auto.choose!(facts, presetValues(auto, facts) as never);
    expect(fallback).toEqual(auto.choose!(small, presetValues(auto, small) as never));
    expect((fallback.params as { showCarbohydrateSymbol: boolean }).showCarbohydrateSymbol).toBe(true);
  });

  it("the auto rule's gap ratio is configured: no gap is above any ratio", async () => {
    const q = await sceneTestPlugin({ config: { presets: { auto: { gapRatio: 1e9 } } } });
    try {
      const two = await load1cbs(q.engine);
      // 1CBS has no gap: residues per gap is infinite, above any ratio
      expect(q.models.presets.facts(two.structure).polymerGaps).toBe(0);
      await q.run('structure.apply-preset', { preset: 'auto', mode: 'replace' });
      const chosen = q.models.scene.children(two.structure, 'components').value.map((c) => c.label);
      expect(chosen).not.toEqual(['All']);
      await q.run('structure.apply-preset', { preset: 'polymer-and-ligand', mode: 'replace' });
      expect(q.models.scene.children(two.structure, 'components').value.map((c) => c.label)).toEqual(chosen);
    } finally {
      await q.dispose();
    }
  });

  it('a pure preset builds without the engine; its dry run changes nothing', async () => {
    const result = p.models.presets.build(one.structure, 'polymer-cartoon', { quality: 'high' });
    expect(result.nodes).toEqual([
      {
        kind: 'component',
        params: { query: 'polymer', label: 'Polymer' },
        children: [{ kind: 'representation', params: { type: 'cartoon', typeParams: { quality: 'high' } } }],
      },
    ]);
    const before = tree();
    const dry = await p.plugin.commands.run(
      'structure.apply-preset',
      { preset: 'polymer-and-ligand', mode: 'replace' },
      { dryRun: true },
    );
    expect(dry.ok).toBe(true);
    if (dry.ok) expect(dry.value).toMatchObject({ removed: [`${one.structure}/Polymer`], changed: [one.structure] });
    expect(tree()).toBe(before);
  });

  it('a wrapped engine preset applies for real, tagged, and undoes; it has no build', async () => {
    expect(p.models.presets.catalog.value.find((x) => x.id === 'illustrative')?.wrapped).toBe(true);
    expect(() => p.models.presets.build(one.structure, 'illustrative')).toThrow(
      expect.objectContaining({ code: 'struct.preset.wrapped' }),
    );
    const before = tree();
    await p.run('structure.apply-preset', { preset: 'illustrative', mode: 'replace' });
    const made = components().filter((c) => c.tags.includes('preset:illustrative'));
    expect(made.length).toBe(1);
    const reprs = p.models.scene.children(made[0].id).value;
    expect(reprs.map((r) => r.tags.includes('preset:illustrative'))).toEqual([true]);
    await p.run('history.undo');
    expect(tree()).toBe(before);
  });

  it('an unknown preset is refused, and so is a hierarchy preset on a loaded structure', async () => {
    await expect(p.run('structure.apply-preset', { preset: 'nope' })).rejects.toMatchObject({
      code: 'struct.preset.unknown',
    });
    expect(p.models.presets.applies(one.structure, 'polymer-cartoon').value).toBe(true);
  });

  it('the catalog lists the presets in their groups; the minimal spec has the pure ones only', async () => {
    const ids = p.models.presets.catalog.value.map((x) => x.id);
    expect(ids).toEqual([
      'auto',
      'empty',
      'atomic-detail',
      'polymer-cartoon',
      'polymer-and-ligand',
      'protein-and-nucleic',
      'coarse-surface',
      'molecular-surface',
      'illustrative',
      'auto-lod',
      'mesoscale',
    ]);
    const q = await sceneTestPlugin();
    try {
      expect(q.models.presets.catalog.value.filter((x) => x.wrapped)).toEqual([]);
    } finally {
      await q.dispose();
    }
  });
});

describe('saved presets (plugin › Presets › Saved)', () => {
  it('saves the look as a data preset, applies it to the next structure, removes it', async () => {
    await p.run('structure.apply-preset', { preset: 'polymer-and-ligand', mode: 'replace' });
    const saved = await p.run<{ id: string }>('preset.save-current', { target: `@${one.structure}`, title: 'My look' });
    const id = saved.data!.id;
    expect(id).toBe('saved:my-look');
    const info = p.models.presets.saved.value.find((x) => x.id === id)!;
    expect(info.saved).toBe('person');
    await p.run('structure.apply-preset', { preset: 'empty', mode: 'replace' });
    expect(labels()).toEqual([]);
    await p.run('structure.apply-preset', { preset: id, mode: 'replace' });
    expect(labels()).toEqual(['Polymer', 'Ligand', 'Water']);
    await p.run('preset.remove-saved', { id });
    expect(p.models.presets.saved.value.find((x) => x.id === id)).toBeUndefined();
    await expect(p.run('preset.remove-saved', { id })).rejects.toMatchObject({ code: 'struct.preset.not-saved' });
    await expect(p.run('preset.save-current', { target: `@${one.structure}`, title: ' ' })).rejects.toMatchObject({
      code: 'struct.preset.no-title',
    });
  });
});

// plugin › Presets › Apply: what a preset does after its nodes (`after`), in the apply's one step.
describe("a preset's after", () => {
  const then = (fail: boolean): StructPreset => ({
    id: fail ? 'then-fails' : 'then-adds',
    kind: 'representation',
    title: fail ? 'Then fails' : 'Then adds',
    params: () => ({}),
    choose: () => ({ id: 'polymer-cartoon' }),
    async after(structure, _values, run) {
      const r = await run('scene.set-visibility', { node: structure, visible: false });
      expect(r.ok).toBe(true);
      if (fail) await run('scene.set-visibility', { node: 'no-such-node', visible: false });
    },
  });
  let q: SceneTestPlugin;
  beforeAll(async () => {
    q = await sceneTestPlugin({
      features: [...sceneFeatures().filter((f) => f.id !== 'look'), Look.with({ presets: [then(false), then(true)] })],
    });
  });
  afterAll(() => q.dispose());
  const names = () => q.models.scene.children(one.structure, 'components').value.map((c) => c.label);
  const shown = () => q.models.scene.get(one.structure)?.visible;

  it('runs after the nodes, in the one step: undone with them', async () => {
    one = await load1cbs(q.engine);
    const before = JSON.stringify(StateTree.toJSON(q.engine.state.data.tree));
    const steps = q.models.history.steps.value.length;
    await q.run('structure.apply-preset', { preset: 'then-adds', mode: 'replace' });
    expect(names()).toEqual(['Polymer']);
    expect(shown()).toBe(false);
    expect(q.models.history.steps.value.length).toBe(steps + 1);
    await q.run('history.undo');
    expect(JSON.stringify(StateTree.toJSON(q.engine.state.data.tree))).toBe(before);
    clearScene(q.engine);
  });

  it('a run that fails fails the apply: nothing changed', async () => {
    one = await load1cbs(q.engine);
    const before = JSON.stringify(StateTree.toJSON(q.engine.state.data.tree));
    await expect(q.run('structure.apply-preset', { preset: 'then-fails', mode: 'replace' })).rejects.toBeTruthy();
    expect(shown()).toBe(true);
    expect(JSON.stringify(StateTree.toJSON(q.engine.state.data.tree))).toBe(before);
    clearScene(q.engine);
  });
});

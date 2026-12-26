/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

import { afterAll, afterEach, beforeAll, beforeEach, describe, expect, it } from 'vitest';
import { State } from '@molstar/core/reactive';
import { CreateGroup } from '@molstar/engine/state/transforms/misc/group';
import { isBounded, itWithin } from '@molstar/test-harness/timing';
import type { EngineDataChange } from '../../engine/bridge.js';
import { StructSceneModel } from '../scene.js';
import { DefaultSceneConfig } from '../scene-config.js';
import { sceneDisplayLabels } from '../scene-labels.js';
import type { SceneKind, SceneNode } from '../scene-types.js';
import { clearScene, load1cbs, type SceneTestPlugin, sceneTestPlugin } from './scene-fixture.js';

let p: SceneTestPlugin;
let one: Awaited<ReturnType<typeof load1cbs>>;
beforeAll(async () => {
  p = await sceneTestPlugin();
});
afterAll(() => p.dispose());
// each test from one fresh load: the tests run shuffled too
beforeEach(async () => {
  one = await load1cbs(p.engine);
});
afterEach(() => clearScene(p.engine));

const scene = () => p.models.scene;

describe('the scene model: derived from the engine tree', () => {
  it('gives one state for what of a node it is asked, while the node is there', async () => {
    const m = scene();
    const asked = () => [
      m.node(one.structure),
      m.children(one.structure),
      m.children(one.structure, 'components'),
      m.group(one.structure, 'components'),
      m.facts(one.structure),
    ];
    const before = asked();
    expect(new Set(before).size).toBe(5);
    asked().forEach((state, i) => expect(state).toBe(before[i]));
    // none is kept for what is no node
    expect(m.children('nowhere')).not.toBe(m.children('nowhere'));
    expect(m.children('nowhere').value).toEqual([]);
    expect((m as unknown as { given: Map<string, unknown> }).given.has('nowhere')).toBe(false);
  });

  it('derives a structure root, its component in Components and the representation under it', () => {
    const roots = scene().roots.value;
    expect(roots.map((n) => [n.kind, n.label, n.id])).toEqual([['structure', '1CBS', one.structure]]);
    const [polymer] = scene().children(one.structure).value;
    expect(polymer).toMatchObject({ id: one.polymer, kind: 'component', group: 'components', parent: one.structure });
    expect(
      scene()
        .children(one.structure, 'components')
        .value.map((n) => n.id),
    ).toEqual([one.polymer]);
    expect(scene().children(one.polymer).value).toMatchObject([
      { id: one.cartoon, kind: 'representation', parent: one.polymer, visible: true, state: 'ok' },
    ]);
  });

  it('hides plumbing: every cell either matches a kind or is the data, the trajectory or the model', () => {
    const plumbing = [...p.engine.state.data.cells.keys()].filter((ref) => !scene().get(ref));
    const names = plumbing.map((ref) => p.engine.state.data.cells.get(ref)!.transform.transformer.id).sort();
    expect(names).toEqual(
      [
        'build-in.root',
        'ms-plugin.model-from-trajectory',
        'ms-plugin.parse-cif',
        'ms-plugin.raw-data',
        'ms-plugin.trajectory-from-mmcif',
      ].sort(),
    );
  });

  it('a one-cell change derives one node and tells only that node and its parent list', () => {
    const before = scene().derivations;
    const told: string[] = [];
    const offs = [
      scene()
        .node(one.cartoon)
        .listen(() => told.push('cartoon')),
      scene()
        .node(one.structure)
        .listen(() => told.push('structure')),
      scene()
        .node(one.polymer)
        .listen(() => told.push('polymer')),
      scene()
        .children(one.polymer)
        .listen(() => told.push('polymer children')),
      scene().roots.listen(() => told.push('roots')),
    ];
    p.engine.state.data.updateCellState(one.cartoon, { isHidden: true });
    expect(scene().derivations - before).toBe(1);
    expect(scene().get(one.cartoon)?.visible).toBe(false);
    expect(told.sort()).toEqual(['cartoon', 'polymer children']);
    p.engine.state.data.updateCellState(one.cartoon, { isHidden: false });
    for (const off of offs) off();
  });

  it('a structure hidden while a component is shown: nothing of it draws, the component’s own eye is unchanged and applies again when the structure shows (EC-267)', async () => {
    const hidden = (ref: string) => !!p.engine.state.data.cells.get(ref)?.state.isHidden;
    await p.run('scene.set-visibility', { node: one.structure, visible: false });
    expect(scene().get(one.structure)?.visible).toBe(false);
    // the component's and its representation's own eyes were not written: they are what they were
    expect(hidden(one.polymer)).toBe(false);
    expect(hidden(one.cartoon)).toBe(false);
    expect(scene().get(one.polymer)?.visible).toBe(true);
    // the person hides the component's representation meanwhile: it stays so when the structure shows
    await p.run('scene.set-visibility', { node: one.cartoon, visible: false });
    expect(hidden(one.cartoon)).toBe(true);
    await p.run('scene.set-visibility', { node: one.structure, visible: true });
    expect(scene().get(one.structure)?.visible).toBe(true);
    expect(hidden(one.cartoon)).toBe(true);
    expect(hidden(one.polymer)).toBe(false);
  });

  it("a node's version moves with its cell; an unchanged write keeps it", () => {
    const v = scene().get(one.cartoon)!.version;
    p.engine.state.data.updateCellState(one.cartoon, { isHidden: false });
    expect(scene().get(one.cartoon)!.version).toBe(v);
    p.engine.state.data.updateCellState(one.cartoon, { isHidden: true });
    p.engine.state.data.updateCellState(one.cartoon, { isHidden: false });
    expect(scene().get(one.cartoon)!.version).toBeGreaterThan(v);
  });

  it('a write it missed is caught by a full derivation (the revision skipped)', () => {
    const data = new State<EngineDataChange>({ revision: 0, changed: [], removed: [] });
    const model = new StructSceneModel({ state: p.engine.state.data, data }, { schedule: (w) => w() });
    expect(model.roots.value.map((n) => n.id)).toEqual([one.structure]);
    const before = model.derivations;
    data.set({ revision: 5, changed: [], removed: [] });
    expect(model.derivations - before).toBe(p.engine.state.data.cells.size);
    model.dispose();
  });
});

describe('the kind registry', () => {
  it("an extension's kind matches its cells, sits under its parent and goes when unregistered", async () => {
    const kind: SceneKind = {
      kind: 'ext:note',
      group: 'other',
      match: (c) => c.transformer === CreateGroup.id && (c.params as { label?: string }).label === 'Note',
      parent: (c) => c.structureRef ?? one.structure,
      label: () => 'A note',
    };
    const off = scene().registerKind(kind);
    expect(scene().kinds.value[0]).toBe(kind);
    const sel = await p.engine.build().toRoot().apply(CreateGroup, { label: 'Note' }).commit();
    expect(scene().get(sel.ref)).toMatchObject({ kind: 'ext:note', label: 'A note', parent: one.structure });
    expect(
      scene()
        .children(one.structure, 'other')
        .value.map((n) => n.id),
    ).toEqual([sel.ref]);
    off();
    expect(scene().get(sel.ref)).toBeUndefined();
    expect(scene().children(one.structure, 'other').value).toEqual([]);
    await p.engine.build().delete(sel.ref).commit();
  });

  it('a cell no kind matches is hidden, never an unknown row', async () => {
    const sel = await p.engine.build().toRoot().apply(CreateGroup, { label: 'plumbing' }).commit();
    expect(scene().get(sel.ref)).toBeUndefined();
    expect(scene().roots.value.map((n) => n.kind)).toEqual(['structure']);
    await p.engine.build().delete(sel.ref).commit();
  });
});

describe('naming and collisions', () => {
  it('two loads of one entry read "1CBS" and "1CBS (2)" in a view; the labels stay plain (EC-32, EC-33)', async () => {
    const two = await load1cbs(p.engine, 'again');
    const roots = scene().roots.value;
    expect(roots.map((n) => n.label)).toEqual(['1CBS', '1CBS']);
    expect([...sceneDisplayLabels(roots).values()]).toEqual(['1CBS', '1CBS (2)']);
    await p.engine.build().delete(two.data).commit();
    expect(scene().roots.value.map((n) => n.id)).toEqual([one.structure]);
  });

  it('a suffix never repeats a label another sibling has', () => {
    const n = (id: string, label: string) => ({ id, label }) as SceneNode;
    const labels = sceneDisplayLabels([n('a', 'A'), n('b', 'A (2)'), n('c', 'A')]);
    expect([...labels.values()]).toEqual(['A', 'A (2)', 'A (3)']);
  });
});

describe('the current structures (F-STRUCT-8)', () => {
  it('are every visible structure, else the focused one, the named ones first', async () => {
    const two = await load1cbs(p.engine, 'again');
    expect(scene().current.value).toEqual([one.structure, two.structure]);
    expect(scene().currentRule.value).toBe('visible');
    p.engine.state.data.updateCellState(two.structure, { isHidden: true });
    expect(scene().current.value).toEqual([one.structure]);

    const focused = new State<string | undefined>(two.structure);
    const off = scene().connectCurrent({ focused });
    expect(scene().current.value).toEqual([two.structure]);
    expect(scene().currentRule.value).toBe('focused');
    expect(scene().resolveStructures([one.structure])).toEqual({ refs: [one.structure], rule: 'named' });
    off();
    expect(scene().current.value).toEqual([one.structure]);
    await p.engine.build().delete(two.data).commit();
  });
});

describe('lazy contents and facts', () => {
  it('with `scene.facts.lazy` off, facts are computed as each structure is made', async () => {
    const config = DefaultSceneConfig();
    const q = await sceneTestPlugin({ config: { ...config, scene: { ...config.scene, facts: { lazy: false } } } });
    try {
      const loaded = await load1cbs(q.engine);
      await q.settle();
      expect(q.models.scene.facts(loaded.structure).value).not.toBe('pending');
    } finally {
      q.dispose();
    }
  });

  it('facts are pending until read, then computed off the frame and cached by version', async () => {
    const facts = scene().facts(one.structure);
    expect(facts.value).toBe('pending');
    await p.settle();
    const f = facts.value;
    if (f === 'pending') throw new Error('still pending');
    expect(f.residues).toBe(238);
    expect(f.atoms).toBe(1213);
    expect(f.models).toBe(1);
    expect(f.chains.map((c) => c.id)).toEqual(['A', 'A', 'A']);
    expect(f.entities.map((e) => e.kind).sort()).toEqual(['non-polymer', 'polymer', 'water']);
    expect(f.ligands).toEqual([{ name: 'REA', label: 'REA', count: 1 }]);
    // the file's mmCIF categories (an extension's section's `when`: a file carrying its annotation)
    expect(f.categories).toEqual(expect.arrayContaining(['atom_site', 'entity', 'struct_conf']));
    expect(scene().facts(one.structure).value).toBe(f);
  });

  it('Entities is a lazy group: idle, pending on first read, then entities with their chains (EC-36)', async () => {
    const two = await load1cbs(p.engine, 'again');
    const group = scene().group(two.structure, 'entities');
    expect(group.value.state).toBe('idle');
    const entities = scene().children(two.structure, 'entities');
    expect(group.value.state).toBe('pending');
    expect(entities.value).toEqual([]);
    await p.settle();
    expect(group.value).toEqual({ state: 'ready', count: 3 });
    const polymer = entities.value.find((e) => e.label.includes('RETINOIC ACID BINDING'))!;
    expect(polymer.kind).toBe('entity');
    expect(
      scene()
        .children(polymer.id)
        .value.map((c) => [c.kind, c.label]),
    ).toEqual([['chain', 'A']]);
    // computed once: read again, it is ready at once
    expect(scene().facts(two.structure).value).not.toBe('pending');
    await p.engine.build().delete(two.data).commit();
    expect(scene().group(two.structure, 'entities').value.state).toBe('idle');
  });
});

/** A generated tree: `groups` group roots of `per` children each, matched by a test kind. */
async function generatedTree(groups: number, per: number) {
  const plugin = await sceneTestPlugin();
  const b = plugin.engine.build();
  for (let g = 0; g < groups; g++) {
    const parent = b.toRoot().apply(CreateGroup, { label: `g${g}` });
    for (let i = 0; i < per; i++) parent.apply(CreateGroup, { label: `c${i}` });
  }
  await b.commit();
  const data = new State<EngineDataChange>({ revision: 0, changed: [], removed: [] });
  const kind: SceneKind = {
    kind: 'ext:generated',
    match: (c) => c.transformer === CreateGroup.id,
    parent: () => 'skip-to-parent',
    label: (c) => (c.params as { label: string }).label,
  };
  const model = new StructSceneModel({ state: plugin.engine.state.data, data }, { kinds: [kind] });
  const leaf = [...plugin.engine.state.data.cells.values()].find(
    (c) => (c.transform.params as { label?: string }).label === `c${per - 1}`,
  )!.transform.ref;
  let revision = 0;
  /** One change of one cell: its eye, written as the bridge writes it. */
  const change = () => {
    plugin.engine.state.data.cells.get(leaf)!.state.isHidden = revision % 2 === 0;
    data.set({ revision: ++revision, changed: [leaf], removed: [] });
  };
  return { plugin, model, leaf, change };
}

describe('performance: scene derivation per change', () => {
  itWithin('one change at 10,000 cells derives one node, under 1 ms', async (within) => {
    const t = await generatedTree(100, 100);
    try {
      expect(t.model.get(t.leaf)?.kind).toBe('ext:generated');
      const before = t.model.derivations;
      const t0 = performance.now();
      within(1, () => t.change());
      if (isBounded(within))
        process.stdout.write(`scene: one change at 10,000 cells ${(performance.now() - t0).toFixed(3)} ms\n`);
      expect(t.model.derivations - before).toBe(1);
      expect(t.model.get(t.leaf)?.visible).toBe(false);
    } finally {
      t.model.dispose();
      t.plugin.dispose();
    }
  });

  itWithin(
    'scales with the change, not the scene: one change at 100,000 cells under 1 ms (1,000 in the quick lane)',
    async (within) => {
      const groups = isBounded(within) ? 1000 : 10;
      const t = await generatedTree(groups, 100);
      try {
        expect(t.model.roots.value.length).toBe(groups);
        const before = t.model.derivations;
        const t0 = performance.now();
        within(1, () => t.change());
        if (isBounded(within))
          process.stdout.write(
            `scene: one change at ${groups * 100} cells ${(performance.now() - t0).toFixed(3)} ms\n`,
          );
        expect(t.model.derivations - before).toBe(1);
      } finally {
        t.model.dispose();
        await t.plugin.dispose();
      }
    },
    120_000,
  );
});

describe('facts stay computed across versions', () => {
  it('facts read, then an in-place switch: after settle they are ready for the new version', async () => {
    const facts = scene().facts(one.structure);
    await p.settle();
    expect(facts.value).not.toBe('pending');
    await p.run('structure.set-assembly', { structure: one.structure, assembly: 'model' });
    await p.settle();
    const after = scene().facts(one.structure).value;
    expect(after).not.toBe('pending');
    expect(after !== 'pending' && after.atoms).toBe(1213);
  });
});

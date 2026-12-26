/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

import { setFlagsFromString } from 'node:v8';
import { runInNewContext } from 'node:vm';
import { afterEach, describe, expect, it, vi } from 'vitest';
import { StateSelection, StateTransform } from '@molstar/core/state';
import { Model, Structure } from '@molstar/model/model/structure';
import { PluginBehaviors } from '@molstar/engine/behavior';
import { PluginContext } from '@molstar/engine/context';
import { DefaultPluginSpec } from '@molstar/engine/default-spec';
import { PluginSpec } from '@molstar/engine/spec';
import { StructureInfo, structureNumbering } from '../structure-info.js';
import { PluginStateObject as SO } from '@molstar/engine/state/objects';
import { RawData } from '@molstar/engine/state/transforms/data/fetch';
import { ModelFromTrajectory, StructureFromModel } from '@molstar/engine/state/transforms/structure/hierarchy';
import { StructureRepresentation3D } from '@molstar/engine/state/transforms/structure/representation';
import { ParseCif } from '../../../../state/formats/cif.js';
import { TrajectoryFromMmCif } from '../../../../state/formats/trajectory/mmcif.js';

const pdb = 'ATOM      1  N   ALA A   1       0.000   0.000   0.000  1.00  0.00           N  ';

async function createPluginWithBehavior() {
  const plugin = new PluginContext({
    registry: DefaultPluginSpec().registry,
    behaviors: [PluginSpec.Behavior(StructureInfo)],
  });
  await plugin.init();
  return plugin;
}

async function loadPdb(plugin: PluginContext, label: string) {
  const data = await plugin.builders.data.rawData({ data: pdb, label });
  const trajectory = await plugin.builders.structure.parseTrajectory(data, 'pdb');
  const model = await plugin.builders.structure.createModel(trajectory);
  const structure = await plugin.builders.structure.createStructure(model);
  return { data, model: model.obj!.data, structure: structure.obj!.data };
}

// the spies are on shared module objects
afterEach(() => vi.restoreAllMocks());

describe('StructureInfo', () => {
  it('indexes models and structures and keeps their max index, lowered when a model goes', async () => {
    const plugin = await createPluginWithBehavior();
    const loaded = [await loadPdb(plugin, 'a'), await loadPdb(plugin, 'b'), await loadPdb(plugin, 'c')];
    expect(loaded.map((l) => Model.Index.get(l.model).value)).toEqual([0, 1, 2]);
    expect(loaded.map((l) => Structure.Index.get(l.structure).value)).toEqual([0, 1, 2]);
    for (const l of loaded) {
      expect(Model.MaxIndex.get(l.model).value).toBe(2);
      expect(Structure.MaxIndex.get(l.structure).value).toBe(2);
    }
    await plugin.build().delete(loaded[2].data).commit();
    for (const l of loaded.slice(0, 2)) {
      expect(Model.MaxIndex.get(l.model).value).toBe(1);
      expect(Structure.MaxIndex.get(l.structure).value).toBe(1);
    }
    // A new model takes the next index after the highest left.
    const d = await loadPdb(plugin, 'd');
    expect(Model.Index.get(d.model).value).toBe(2);
    expect(Model.MaxIndex.get(loaded[0].model).value).toBe(2);
    plugin.dispose();
  });

  it('gives a model and its structure replaced by another frame the max index at once, the structure its index kept', async () => {
    const plugin = await createPluginWithBehavior();
    const twoModels = ['MODEL        1', pdb, 'ENDMDL', 'MODEL        2', pdb, 'ENDMDL'].join('\n');
    const data = await plugin.builders.data.rawData({ data: twoModels, label: 'nmr' });
    const trajectory = await plugin.builders.structure.parseTrajectory(data, 'pdb');
    const modelCell = await plugin.builders.structure.createModel(trajectory);
    const structureCell = await plugin.builders.structure.createStructure(modelCell);
    await loadPdb(plugin, 'b');
    const first = modelCell.obj!.data;
    const firstStructure = structureCell.obj!.data;
    expect(Structure.Index.get(firstStructure).value).toBe(0);
    expect(Model.MaxIndex.get(first).value).toBe(1);
    await plugin
      .build()
      .to(modelCell.ref)
      .update(ModelFromTrajectory, (old: any) => ({ ...old, modelIndex: 1 }))
      .commit();
    const model = plugin.state.data.cells.get(modelCell.ref)!.obj!.data as Model;
    expect(model).not.toBe(first);
    expect(Model.MaxIndex.get(model).value).toBe(1);
    // Its structure, remapped onto the new model in place, keeps its index and has the max too.
    const structure = plugin.state.data.cells.get(structureCell.ref)!.obj!.data as Structure;
    expect(structure).not.toBe(firstStructure);
    expect(Structure.Index.get(structure).value).toBe(0);
    expect(Structure.MaxIndex.get(structure).value).toBe(1);
    plugin.dispose();
  });

  it('gives the max at once to a model recreated by an update after its update failed', async () => {
    const plugin = await createPluginWithBehavior();
    const a = await loadPdb(plugin, 'a');
    const twoModels = ['MODEL        1', pdb, 'ENDMDL', 'MODEL        2', pdb, 'ENDMDL'].join('\n');
    const data = await plugin.builders.data.rawData({ data: twoModels, label: 'b' });
    const trajectory = await plugin.builders.structure.parseTrajectory(data, 'pdb');
    const modelCell = await plugin.builders.structure.createModel(trajectory);
    const structureCell = await plugin.builders.structure.createStructure(modelCell);
    // the update throws once: the model's object goes (the max drops), the next update recreates it
    vi.spyOn(ModelFromTrajectory.definition, 'update').mockImplementationOnce(() => {
      throw new Error('failed');
    });
    const toFrame = (modelIndex: number) =>
      plugin
        .build()
        .to(modelCell.ref)
        .update(ModelFromTrajectory, (old: any) => ({ ...old, modelIndex }))
        .commit();
    await toFrame(1).catch(() => {});
    await toFrame(0);
    const model = plugin.state.data.cells.get(modelCell.ref)!.obj!.data as Model;
    const structure = plugin.state.data.cells.get(structureCell.ref)!.obj!.data as Structure;
    expect(Model.Index.get(model).value).toBe(1);
    expect([a.model, model].map((m) => Model.MaxIndex.get(m).value)).toEqual([1, 1]);
    expect([a.structure, structure].map((s) => Structure.MaxIndex.get(s).value)).toEqual([1, 1]);
    plugin.dispose();
  });

  it('walks the tree for no object created, models and structures included', async () => {
    const plugin = await createPluginWithBehavior();
    await loadPdb(plugin, 'a');
    const select = vi.spyOn(plugin.state.data, 'select');
    await plugin.builders.data.rawData({ data: 'x', label: 'other' });
    // The state's own select of the update, none of the behavior's (it made four before).
    expect(select).toHaveBeenCalledTimes(1);
    // nor a walk for a model or a structure: the behavior keeps its roots (14/F6)
    const roots = vi.spyOn(StateSelection.Generators, 'rootsOfType');
    await loadPdb(plugin, 'b');
    expect(roots).not.toHaveBeenCalled();
    plugin.dispose();
  });
});

/** An mmCIF entry of `chains` chains of two glycines each */
function cif(name: string, chains: number) {
  const rows: string[] = [];
  let id = 1;
  for (let c = 0; c < chains; c++) {
    const asym = String.fromCharCode(65 + c);
    for (let r = 1; r <= 2; r++) {
      for (const [atom, el] of [
        ['N', 'N'],
        ['CA', 'C'],
        ['C', 'C'],
        ['O', 'O'],
      ]) {
        rows.push(`ATOM ${id} ${el} ${atom} . GLY ${asym} 1 ${r} ${id * 1.1} ${c * 5} 0 1 10 ${r} ${asym} 1`);
        id++;
      }
    }
  }
  return `data_${name}
loop_
_atom_site.group_PDB
_atom_site.id
_atom_site.type_symbol
_atom_site.label_atom_id
_atom_site.label_alt_id
_atom_site.label_comp_id
_atom_site.label_asym_id
_atom_site.label_entity_id
_atom_site.label_seq_id
_atom_site.Cartn_x
_atom_site.Cartn_y
_atom_site.Cartn_z
_atom_site.occupancy
_atom_site.B_iso_or_equiv
_atom_site.auth_seq_id
_atom_site.auth_asym_id
_atom_site.pdbx_PDB_model_num
${rows.join('\n')}
#
`;
}

async function createPlugin() {
  const plugin = new PluginContext({
    registry: DefaultPluginSpec().registry,
    behaviors: [PluginSpec.Behavior(PluginBehaviors.CustomProps.StructureInfo)],
  });
  await plugin.init();
  return plugin;
}

async function load(plugin: PluginContext, name: string, chains: number) {
  const data = await plugin.builders.data.rawData({ data: cif(name, chains), label: name });
  const trajectory = await plugin.builders.structure.parseTrajectory(data, 'mmcif');
  const model = await plugin.builders.structure.createModel(trajectory);
  const props = await plugin.builders.structure.insertModelProperties(model);
  const structure = await plugin.builders.structure.createStructure(props);
  return { data, structure };
}

/** The structure info of every model and structure object in the state, in cell order */
function info(plugin: PluginContext) {
  const rows: string[] = [];
  for (const cell of plugin.state.data.cells.values()) {
    const label = cell.obj?.label;
    if (SO.Molecule.Model.is(cell.obj)) {
      const m = cell.obj.data;
      const o = Model.AsymIdOffset.get(m).value;
      rows.push(
        `model ${label}: index=${Model.Index.get(m).value} max=${Model.MaxIndex.get(m).value} asym=${o ? `${o.auth}/${o.label}` : o}`,
      );
    } else if (SO.Molecule.Structure.is(cell.obj)) {
      const s = cell.obj.data;
      rows.push(`structure ${label}: index=${Structure.Index.get(s).value} max=${Structure.MaxIndex.get(s).value}`);
    }
  }
  return rows;
}

describe('structure info behavior', () => {
  it('numbers models and structures and keeps their max index over loads, updates and removals', async () => {
    const plugin = await createPlugin();
    const steps: Record<string, string[]> = {};

    const a = await load(plugin, 'a', 2);
    const b = await load(plugin, 'b', 3);
    const c = await load(plugin, 'c', 1);
    steps.loaded = info(plugin);

    // a representation is created: an object that is not a model or a structure
    await plugin.builders.structure.representation.addRepresentation(a.structure, { type: 'ball-and-stick' });
    steps.representation = info(plugin);

    // the structure is updated (recreated): its index carries over
    await plugin
      .build()
      .to(b.structure)
      .update({ type: { name: 'model', params: {} } })
      .commit();
    steps.updated = info(plugin);

    // the last model goes away; the max index is lowered at once (#2008)
    await plugin.managers.structure.hierarchy.remove([c.data.ref]);
    steps.removed = info(plugin);
    await plugin.builders.structure.representation.addRepresentation(b.structure, { type: 'cartoon' });
    steps.createdAfterRemove = info(plugin);

    await load(plugin, 'd', 2);
    steps.loadedAgain = info(plugin);

    expect(steps).toMatchSnapshot();
    plugin.dispose();
  });

  it('numbers models and structures created in one update as those created one by one', async () => {
    const plugin = await createPlugin();
    await load(plugin, 'a', 1);
    const b = plugin.build();
    for (const [name, chains] of [
      ['b', 2],
      ['c', 3],
    ] as const) {
      b.toRoot()
        .apply(RawData, { data: cif(name, chains), label: name })
        .apply(ParseCif)
        .apply(TrajectoryFromMmCif)
        .apply(ModelFromTrajectory, { modelIndex: 0 })
        .apply(StructureFromModel);
    }
    await b.commit();
    expect(info(plugin)).toMatchSnapshot();
    plugin.dispose();
  });

  it('takes the models and structures loaded before it was registered', async () => {
    const plugin = new PluginContext({ registry: DefaultPluginSpec().registry, behaviors: [] });
    await plugin.init();
    await load(plugin, 'a', 2);
    await load(plugin, 'b', 1);
    await plugin.state.updateBehavior(PluginBehaviors.CustomProps.StructureInfo, () => {});
    await load(plugin, 'c', 3);
    // a component: not a root structure
    const s = plugin.managers.structure.hierarchy.current.structures[0].cell;
    await plugin.builders.structure.tryCreateComponentStatic(s, 'polymer');
    expect(info(plugin)).toMatchSnapshot();
    plugin.dispose();
  });

  it('walks the state for no created object once registered, components and representations included', async () => {
    const plugin = await createPlugin();
    const a = await load(plugin, 'a', 2);
    await load(plugin, 'b', 1);
    const select = vi.spyOn(StateSelection.Generators, 'rootsOfType');
    await plugin.builders.structure.representation.addRepresentation(a.structure, { type: 'ball-and-stick' });
    // a component is a structure too, but not a root one
    const polymer = await plugin.builders.structure.tryCreateComponentStatic(a.structure, 'polymer');
    await plugin.builders.structure.representation.addRepresentation(polymer!, { type: 'cartoon' });
    expect(select).not.toHaveBeenCalled();
    plugin.dispose();
  });

  it('visits the roots for a root model only: a component or a root structure visits none (perf audit 2, 10/P4)', async () => {
    const plugin = await createPlugin();
    const a = await load(plugin, 'a', 2);
    await load(plugin, 'b', 1);
    await load(plugin, 'c', 3);
    const index = vi.spyOn(Model.Index, 'get');
    const modelMax = vi.spyOn(Model.MaxIndex, 'get');
    const structureMax = vi.spyOn(Structure.MaxIndex, 'get');
    const polymer = await plugin.builders.structure.tryCreateComponentStatic(a.structure, 'polymer');
    await plugin.builders.structure.representation.addRepresentation(polymer!, { type: 'cartoon' });
    await plugin.build().delete(polymer!).commit();
    expect([index, modelMax, structureMax].map((s) => s.mock.calls.length)).toEqual([0, 0, 0]);
    // a second root structure of a model: its own max, no other root's
    await plugin.builders.structure.createStructure(a.structure.cell!.transform.parent);
    expect([index, modelMax, structureMax].map((s) => s.mock.calls.length)).toEqual([0, 0, 1]);
    plugin.dispose();
  });

  /** `n` models of one update, each with its structure. */
  async function together(plugin: PluginContext, n: number) {
    const b = plugin.build();
    for (let i = 0; i < n; i++)
      b.toRoot()
        .apply(RawData, { data: cif(`m${i}`, 1), label: `m${i}` })
        .apply(ParseCif)
        .apply(TrajectoryFromMmCif)
        .apply(ModelFromTrajectory, { modelIndex: 0 })
        .apply(StructureFromModel);
    await b.commit();
  }

  it.each([false, true])(
    'visits each root a few times for many of one update, not each for each (early: %s)',
    async (isEarly) => {
      const plugin = await createPlugin();
      structureNumbering(plugin).isEarly = isEarly;
      const spies = [
        vi.spyOn(Model.Index, 'get'),
        vi.spyOn(Model.AsymIdOffset, 'get'),
        vi.spyOn(Model.MaxIndex, 'get'),
        vi.spyOn(Structure.Index, 'get'),
        vi.spyOn(Structure.MaxIndex, 'get'),
      ];
      await together(plugin, 30);
      for (const s of spies) expect(s.mock.calls.length).toBeLessThanOrEqual(30 * 6);
      const models = plugin.state.data.selectQ((q) => q.ofType(SO.Molecule.Model)).map((c) => c.obj!.data);
      expect(models.map((m) => Model.Index.get(m).value)).toEqual(models.map((_, i) => i));
      expect(models.map((m) => Model.AsymIdOffset.get(m).value?.auth)).toEqual(models.map((_, i) => i));
      expect(new Set(models.map((m) => Model.MaxIndex.get(m).value))).toEqual(new Set([29]));
      plugin.dispose();
    },
  );

  it('two that run at once: only the published one is numbered at its end', async () => {
    const plugin = await createPlugin();
    structureNumbering(plugin).isEarly = true;
    const { data } = plugin.state;
    const seen: (number | undefined)[] = [];
    const sub = data.events.cell.stateUpdated.subscribe(({ cell }) => {
      if (cell.status === 'ok' && SO.Molecule.Structure.is(cell.obj))
        seen.push(Structure.Index.get(cell.obj.data).value);
    });
    const one = (name: string) => {
      const b = plugin.build();
      b.toRoot()
        .apply(RawData, { data: cif(name, 1), label: name })
        .apply(ParseCif)
        .apply(TrajectoryFromMmCif)
        .apply(ModelFromTrajectory, { modelIndex: 0 })
        .apply(StructureFromModel);
      return b;
    };
    await Promise.all([
      plugin.runTask(data.updateTree(one('a'), { isPublished: true })),
      plugin.runTask(data.updateTree(one('b'))),
    ]);
    sub.unsubscribe();
    expect(seen).toEqual([undefined, 1]);
    expect(data.updateOptions).toBeUndefined();
    plugin.dispose();
  });

  it.each([false, true])('holds no structure that is gone (early: %s)', async (isEarly) => {
    setFlagsFromString('--expose_gc');
    const gc = runInNewContext('gc') as () => void;
    const plugin = await createPlugin();
    structureNumbering(plugin).isEarly = isEarly;
    const gone: WeakRef<Structure>[] = [];
    const made = async (name: string) => {
      const b = plugin.build();
      const structure = b
        .toRoot()
        .apply(RawData, { data: cif(name, 1), label: name })
        .apply(ParseCif)
        .apply(TrajectoryFromMmCif)
        .apply(ModelFromTrajectory, { modelIndex: 0 })
        .apply(StructureFromModel);
      structure.apply(StructureRepresentation3D);
      await plugin.runTask(plugin.state.data.updateTree(b, { isPublished: true }));
      gone.push(new WeakRef(plugin.state.data.cells.get(structure.ref)!.obj!.data as Structure));
      const root = plugin.build();
      for (const ref of plugin.state.data.tree.children.get(StateTransform.RootRef).toArray()) root.delete(ref);
      await root.commit();
    };
    for (const name of ['a', 'b', 'c', 'd', 'e']) await made(name);
    // In rounds: a collection that ends a marking already under way (a large heap, as in a worker many files share)
    // keeps what was alive when it was marked; the next one takes it.
    for (let i = 0; i < 5; i++) {
      await new Promise((r) => setTimeout(r, 5));
      gc();
    }
    // (the engine's own caches keep the last one)
    expect(gone.filter((g) => g.deref()).length).toBeLessThanOrEqual(1);
    plugin.dispose();
  });
});

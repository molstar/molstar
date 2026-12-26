/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

import { afterAll, afterEach, beforeAll, beforeEach, describe, expect, it, vi } from 'vitest';
import { StructureElement } from '@molstar/model/model/structure/structure/element';
import {
  clearScene,
  load1cbs,
  type SceneTestPlugin,
  sceneFeatures,
  sceneTestPlugin,
} from '../../models/_test/scene-fixture.js';
import { Selection } from '../../features/selection/index.js';
import { QueryLanguages } from '../languages.js';
import type { StructTargetReader } from '../reader.js';

// The live selection (plugin › Selection): view state, one model write per operation, its history and additions.
let p: SceneTestPlugin;
let one: Awaited<ReturnType<typeof load1cbs>>;
beforeAll(async () => {
  p = await sceneTestPlugin({
    features: [...sceneFeatures(), QueryLanguages, Selection],
    config: { selection: { historySize: 3 } },
  });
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

const sel = () => p.models.selection;
const atoms = () => sel().summary.value.count.atoms;
type Picked = { count: number };

describe('operations', () => {
  it('set, add, remove and intersect by target; an empty result is not-found and changes nothing (F-SEL-4)', async () => {
    expect((await p.run<Picked>('selection.set', { target: 'ligand' })).data?.count).toBe(22);
    expect(sel().summary.value).toMatchObject({ label: 'REA 200 A', structures: [one.structure] });
    await p.run('selection.add', { target: 'A:1-2' });
    expect(sel().summary.value.count.residues).toBe(3);
    await p.run('selection.remove', { target: 'ligand' });
    expect(sel().summary.value.count.residues).toBe(2);
    await p.run('selection.set', { target: 'A:1', op: 'intersect' });
    expect(sel().summary.value.count.residues).toBe(1);
    await expect(p.run('selection.set', { target: 'A:9999' })).rejects.toMatchObject({
      code: 'struct.target.not-found',
    });
    expect(sel().summary.value.count.residues).toBe(1);
  });

  it('is view state: never an undo step, never a document change', async () => {
    const steps = p.models.history.steps.value.length;
    await p.run('selection.set', { target: 'water' });
    await p.run('selection.toggle', { target: 'A:5' });
    await p.run('selection.clear');
    expect(p.models.history.steps.value.length).toBe(steps);
    expect(p.plugin.issues.value.filter((i) => i.code === 'struct.command.effect')).toEqual([]);
  });

  it('picks at the granularity: residue by default, element when asked; set-granularity turns Select on (F-SEL-2)', async () => {
    await p.run('selection.set', { target: 'A:5.CA' });
    expect(atoms()).toBeGreaterThan(1);
    await p.run('selection.set', { target: 'A:5.CA', granularity: 'element' });
    expect(atoms()).toBe(1);
    expect((await p.run('selection.set-granularity', { level: 'chain' })).changed).toBe(true);
    expect(sel().mode.value).toBe('select');
    expect(sel().granularity.value).toBe('chain');
    expect((await p.run('selection.set-granularity', { level: 'chain' })).changed).toBe(false);
    await p.run('selection.set', { target: 'A:5.CA' });
    expect(sel().summary.value.count.chains).toBe(1);
    expect(sel().summary.value.count.residues).toBeGreaterThan(100);
    await p.run('selection.set-mode', { mode: 'interact' });
    await p.run('selection.set-granularity', { level: 'residue' });
    await p.run('selection.set-mode', { mode: 'interact' });
    expect((await p.run('selection.set-mode', { mode: 'interact' })).changed).toBe(false);
    // no mode given (its key, S on the canvas): the other one
    for (const mode of ['select', 'interact']) {
      await p.run('selection.set-mode', {});
      expect(p.models.selection.mode.value).toBe(mode);
    }
  });

  it('toggle removes what is all selected and adds what is not (Cmd/Ctrl+click)', async () => {
    await p.run('selection.set', { target: 'A:1-10' });
    await p.run('selection.toggle', { target: 'A:5' });
    expect(sel().summary.value.count.residues).toBe(9);
    await p.run('selection.toggle', { target: 'A:5' });
    expect(sel().summary.value.count.residues).toBe(10);
  });

  it('extend goes from the last pick along the sequence; with no pick it is a plain add (Shift+click)', async () => {
    await p.run('selection.extend', { target: 'A:20' });
    expect(sel().summary.value.count.residues).toBe(1);
    await p.run('selection.clear');
    expect(sel().lastPicked.value).toBeUndefined();
    await p.run('selection.toggle', { target: 'A:10' });
    expect(sel().lastPicked.value).toBeDefined();
    await p.run('selection.extend', { target: 'A:20' });
    expect(sel().summary.value.count.residues).toBe(11);
  });

  it('all, invert, expand, around (F-SEL-5)', async () => {
    const total = (await p.run<Picked>('selection.all')).data!.count;
    await p.run('selection.set', { target: 'ligand' });
    expect((await p.run<Picked>('selection.invert')).data!.count).toBe(total - 22);
    await p.run('selection.set', { target: 'A:5.CA', granularity: 'element' });
    expect((await p.run<Picked>('selection.expand', { by: 'residue' })).data!.count).toBeGreaterThan(1);
    expect((await p.run('selection.expand', { by: 'residue' })).changed).toBe(false);
    await p.run('selection.set', { target: 'ligand' });
    expect((await p.run<Picked>('selection.around', { radius: 4 })).data!.count).toBeGreaterThan(22);
  });

  it('additions keep the order added, bounded; a set starts them again (F-SEL-12)', async () => {
    await p.run('selection.set', { target: 'A:1.CA', granularity: 'element' });
    await p.run('selection.add', { target: 'A:2.CA', granularity: 'element' });
    await p.run('selection.add', { target: 'A:3.CA', granularity: 'element' });
    expect(sel().additions.value).toHaveLength(3);
    expect(sel().additions.value[2].select).toMatchObject({ structureHash: expect.any(String) });
    await p.run('selection.set', { target: 'water' });
    expect(sel().additions.value).toHaveLength(1);
  });

  it('a pick removed by `selection.remove-addition` leaves the picks only: the residue pick and the selection stay', async () => {
    await p.run('selection.set', { target: 'A:7', granularity: 'residue' });
    await p.run('selection.add', { target: 'A:7.CA', granularity: 'element' });
    expect(sel().additions.value).toHaveLength(2);
    const atoms = sel().atoms;
    const residue = sel().additionLoci()[0].loci;
    expect((await p.run('selection.remove-addition', { index: 1 })).changed).toBe(true);
    expect(
      sel()
        .additionLoci()
        .map((x) => x.loci),
    ).toEqual([residue]);
    expect(sel().atoms).toBe(atoms);
    await expect(p.run('selection.remove-addition', { index: 4 })).rejects.toMatchObject({
      code: 'struct.selection.no-addition',
    });
  });

  it('an addition moves in the order (`selection.move-addition`); the selection is unchanged; a place past the end is refused', async () => {
    await p.run('selection.set', { target: 'A:1', granularity: 'residue' });
    await p.run('selection.add', { target: 'A:2', granularity: 'residue' });
    await p.run('selection.add', { target: 'A:3', granularity: 'residue' });
    const atoms = sel().atoms;
    const [a, b, c] = sel()
      .additionLoci()
      .map((x) => x.loci);
    expect((await p.run('selection.move-addition', { index: 2, to: 0 })).changed).toBe(true);
    expect(
      sel()
        .additionLoci()
        .map((x) => x.loci),
    ).toEqual([c, a, b]);
    expect((await p.run('selection.move-addition', { index: 0, to: 0 })).changed).toBe(false);
    expect(sel().atoms).toBe(atoms);
    await expect(p.run('selection.move-addition', { index: 5, to: 0 })).rejects.toMatchObject({
      code: 'struct.selection.no-addition',
    });
    // a place that is not a finite number: refused (NaN already by the params, Infinity by the model)
    await expect(p.run('selection.move-addition', { index: 0, to: Number.NaN })).rejects.toBeDefined();
    await expect(p.run('selection.move-addition', { index: 0, to: Number.POSITIVE_INFINITY })).rejects.toMatchObject({
      code: 'struct.selection.no-addition',
    });
    // a part removed by its own target leaves the order
    await p.run('selection.remove', { target: sel().additions.value[0] });
    expect(sel().additions.value).toHaveLength(2);
  });
});

describe('the history and asTarget', () => {
  it('a replaced or cleared selection is one Previous away, bounded by historySize (F-SEL-17)', async () => {
    await p.run('selection.set', { target: 'ligand' });
    await p.run('selection.set', { target: 'water' });
    expect(sel().previous.value.map((e) => e.label)).toEqual(['REA 200 A']);
    await p.run('selection.clear');
    expect(sel().previous.value).toHaveLength(2);
    await p.run('selection.previous');
    expect(sel().summary.value.count.atoms).toBe(p.plugin.targets.resolve('water').count.atoms);
    // the restored one left the history; the one it replaced took its place
    expect(sel().previous.value.map((e) => e.count.atoms)).toEqual([22]);
    await p.run('selection.restore', { index: 0 });
    expect(atoms()).toBe(22);
    for (const t of ['A:1', 'A:2', 'A:3', 'A:4']) await p.run('selection.set', { target: t });
    expect(sel().previous.value).toHaveLength(3);
    const none = await p.plugin.commands.run('selection.restore', { index: 7 });
    expect(none).toMatchObject({
      ok: false,
      code: 'invalid',
      field: 'index',
      detail: { code: 'struct.selection.no-history' },
    });
  });

  it('asTarget writes an address list in author numbering that reads back to the same atoms', async () => {
    await p.run('selection.set', { target: 'A:3-7, A:9' });
    await p.run('selection.add', { target: 'A:12.CA', granularity: 'element' });
    const t = sel().asTarget();
    expect(t).toEqual({ structures: [one.structure], select: { address: 'A:3-7, A:9, A:12.CA' } });
    expect(p.plugin.targets.resolve(t).count.atoms).toBe(atoms());
  });

  it('EC-274: past the range limit asTarget writes the exact atoms with the structure hash', async () => {
    const small = await sceneTestPlugin({
      features: [...sceneFeatures(), Selection],
      config: { component: { fromSelection: { maxRanges: 2 } } },
    });
    try {
      const loaded = await load1cbs(small.engine);
      await small.run('selection.set', { target: 'A:1, A:3, A:5', granularity: 'element' });
      const t = small.models.selection.asTarget();
      expect(t.select).toMatchObject({ bundle: expect.anything(), structureHash: expect.any(String) });
      expect(t.structures).toEqual([loaded.structure]);
      expect(small.plugin.targets.resolve(t).count.residues).toBe(3);
    } finally {
      await small.dispose();
    }
  });

  it('EC-273: a structure removed leaves the selection, its additions and its history; the rest stays', async () => {
    const two = await load1cbs(p.engine, 'two');
    await p.run('selection.set', { target: 'ligand' });
    expect(sel().summary.value.structures).toEqual([one.structure, two.structure]);
    await p.run('selection.set', { target: 'water' });
    await p.run('structure.remove', { structure: two.structure });
    expect(sel().summary.value.structures).toEqual([one.structure]);
    expect(sel().additions.value.every((t) => t.structures?.[0] === one.structure)).toBe(true);
    expect(sel().previous.value[0].count.atoms).toBe(22);
  });

  it('writes the engine selection once settled, only the structures that changed (marks coalesced)', async () => {
    const manager = p.engine.managers.structure.selection;
    const structure = p.models.scene.structureData(one.structure)!;
    await p.plugin.commands.run('selection.set', { target: 'A:1-3' });
    await p.plugin.commands.run('selection.add', { target: 'ligand' });
    await p.settle();
    expect(StructureElement.Loci.size(manager.getLoci(structure) as StructureElement.Loci)).toBe(atoms());
    await p.run('selection.clear');
    expect(StructureElement.Loci.isEmpty(manager.getLoci(structure) as StructureElement.Loci)).toBe(true);
    // three operations in one frame: one write of the one structure
    const selects = vi.spyOn(p.engine.managers.interactivity.lociSelects, 'selectOnly');
    const targets = p.plugin.targets as StructTargetReader;
    sel().apply('set', targets.resolveLoci('A:1'));
    sel().apply('add', targets.resolveLoci('A:2'));
    sel().apply('toggle', targets.resolveLoci('A:3'));
    await p.settle();
    expect(selects).toHaveBeenCalledTimes(1);
    selects.mockRestore();
  });

  it('a set that selects the same again keeps one history entry; deselected atoms leave the additions', async () => {
    await p.run('selection.set', { target: 'ligand' });
    await p.run('selection.set', { target: 'water' });
    expect((await p.run('selection.set', { target: 'water' })).changed).toBe(false);
    expect(sel().previous.value.filter((e) => e.count.atoms === 22)).toHaveLength(1);
    expect(sel().previous.value[0].count.atoms).toBe(22);
    await p.run('selection.set', { target: 'A:1.CA', granularity: 'element' });
    await p.run('selection.add', { target: 'A:2.CA', granularity: 'element' });
    await p.run('selection.toggle', { target: 'A:1.CA', granularity: 'element' });
    expect(sel().additions.value).toHaveLength(1);
    await p.run('selection.remove', { target: 'A:2' });
    expect(sel().additions.value).toHaveLength(0);
  });

  it('a structure switched keeps the selection on its new version: by unit, else from its address', async () => {
    await p.run('selection.set', { target: 'A:1-10' });
    const before = sel().summary.value.count.residues;
    await p.run('structure.set-symmetry', {
      structure: one.structure,
      symmetry: 'symmetry-mates',
      params: { radius: 2 },
    });
    const data = p.models.scene.structureData(one.structure)!;
    expect(sel().lociOf(one.structure)?.structure).toBe(data);
    expect(sel().summary.value.count.residues).toBeGreaterThanOrEqual(before);
    await p.run('structure.set-assembly', { structure: one.structure, assembly: 'model' });
    expect(sel().lociOf(one.structure)?.structure).toBe(p.models.scene.structureData(one.structure));
    expect(sel().summary.value.count.residues).toBeGreaterThanOrEqual(before);
  });
});

describe('named selections (plugin › Selection › Named)', () => {
  it('saves the selection as a query, applies it again, an undo step; an existing name is replaced', async () => {
    await p.run('selection.set', { target: 'ligand' });
    const steps = p.models.history.steps.value.length;
    await p.run('selection.save-named', { name: 'Retinoic' });
    expect(p.models.history.steps.value.length).toBe(steps + 1);
    expect(sel().named.value.filter((n) => n.name === 'Retinoic')).toEqual([
      { name: 'Retinoic', target: sel().asTarget() },
    ]);
    await p.run('selection.clear');
    expect((await p.run<Picked>('selection.apply-named', { name: 'Retinoic' })).data!.count).toBe(22);
    // read by name in a target field, and inside PyMOL text
    expect(p.plugin.targets.resolve('Retinoic').count.atoms).toBe(22);
    expect(p.plugin.targets.resolve('Retinoic or resi 1').count.residues).toBe(2);
    // any case is one name, kept as it was written last
    await p.run('selection.save-named', { name: 'retinoic', target: 'water' });
    expect(p.plugin.models.selection.named.value.filter((n) => /^retinoic$/i.test(n.name))).toHaveLength(1);
    await p.run('selection.save-named', { name: 'Retinoic', target: 'water' });
    expect(sel().named.value.filter((n) => n.name === 'Retinoic')).toHaveLength(1);
    await p.run('history.undo');
    await p.run('history.undo');
    expect(p.plugin.targets.resolve('Retinoic').count.atoms).toBe(22);
    await p.run('selection.remove-named', { name: 'Retinoic' });
    expect(sel().named.value.some((n) => n.name === 'Retinoic')).toBe(false);
    await expect(p.run('selection.apply-named', { name: 'Retinoic' })).rejects.toMatchObject({
      code: 'struct.selection.no-named',
    });
    await p.run('history.undo');
  });

  it('EC-70: naming an empty selection says to select something first', async () => {
    const r = await p.plugin.commands.run('selection.save-named', { name: 'Nothing' });
    expect(r).toMatchObject({ ok: false, code: 'invalid', field: 'target' });
    expect(!r.ok && r.detail?.code).toBe('struct.selection.empty');
  });

  it('EC-279: a live target saved under a name is stored as what it selects now', async () => {
    await p.run('selection.set', { target: 'A:1-3' });
    await p.run('selection.save-named', { name: 'First', target: { select: { live: 'selection' } } });
    expect(sel().named.value.find((n) => n.name === 'First')?.target.select).toEqual({ address: 'A:1-3' });
  });

  it('EC-271: a named selection that selects nothing here is not-found by its name, and kept', async () => {
    await p.run('selection.save-named', { name: 'Far', target: 'A:500-600' });
    await expect(p.run('selection.apply-named', { name: 'Far' })).rejects.toMatchObject({
      code: 'struct.target.not-found',
      data: { name: 'Far' },
    });
    expect(sel().named.value.some((n) => n.name === 'Far')).toBe(true);
  });
});

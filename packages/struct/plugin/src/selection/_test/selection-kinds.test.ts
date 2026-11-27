/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

// A selection of any kind (plugin › Selection › A selection of any kind): parts by node, one kind each, through the
// same commands as atoms (set, toggle, extend, clear, restore), at each kind's level; the history and Restore cover
// every kind; a rebuild remaps a part; a click on a volume, a shape or a list selects in Select mode; structure readers
// say what they read; Clipping, the camera and Focus place from any part. Small data made in the test: a CCP4 blob, a
// box shape, a list of 12 picks (named apart from the particle suites the routine runs exclude).

import { OrderedSet } from '@molstar/core/data/int/ordered-set';
import { Mat4, Vec3 } from '@molstar/core/math/linear-algebra';
import { Sphere3D } from '@molstar/core/math/geometry';
import { Shape as ShapeData, ShapeGroup } from '@molstar/model/model/shape';
import { atomsNear } from '../around.js';
import { loadKinds } from '../model.js';
import { Loci } from '@molstar/model/model/loci';
import { StructureElement } from '@molstar/model/model/structure/structure/element';
import { ButtonsType } from '@molstar/core/util/input/input-observer';
import type { InteractivityManager } from '@molstar/plugin/state/manager/interactivity';
import { BoxShape3D } from '@molstar/plugin/state/transforms/shape/box';
import { ShapeRepresentation3D } from '@molstar/plugin/state/transforms/shape/representation';
import { Volume as V } from '@molstar/model/model/volume/volume';
import { afterAll, afterEach, beforeAll, describe, expect, it } from 'vitest';
import type { LoadResult } from '../../load/types.js';
import type { StructPluginInternals } from '../../plugin.js';
import { load1cbs as loadCif } from '../../models/_test/scene-fixture.js';
import { ccp4Map, picksStar, testStructPlugin } from '../../testing.js';
import { Clipping } from '../../features/clipping/index.js';
import { Particles } from '../../features/particles/index.js';
import { Selection } from '../../features/selection/index.js';
import { Shape } from '../../features/shape/index.js';
import { Tools } from '../../features/tools/index.js';
import { Volume } from '../../features/volume/index.js';
import { QueryLanguages } from '../languages.js';
import type { NodePart } from '../types.js';

let p: StructPluginInternals;
beforeAll(async () => {
  p = (await testStructPlugin({
    features: [QueryLanguages, Selection, Tools, Volume, Shape, Particles, Clipping],
  })) as StructPluginInternals;
});
afterAll(() => p.dispose());
afterEach(async () => {
  await p.commands.run('selection.clear');
  await p.commands.run('selection.set-mode', { mode: 'interact' });
  for (const kind of ['volume', 'shape', 'particles'] as const) {
    const level = { volume: 'cell', shape: 'group', particles: 'particle' }[kind];
    await p.commands.run('selection.set-granularity', { kind, level });
  }
  await p.commands.run('selection.set-granularity', { level: 'residue' });
  await p.commands.run('selection.set-mode', { mode: 'interact' });
  await p.host.engine.build().delete(p.host.engine.state.data.tree.root.ref).commit();
  await p.settle();
});

const value = async <T>(r: Promise<{ ok: boolean; message: string; value?: unknown }>) => {
  const x = await r;
  if (!x.ok) throw new Error(x.message);
  return x.value as T;
};
const run = <T = unknown>(id: string, args: object = {}) => value<T>(p.commands.run(id, args));
const summary = () => p.models.selection.summary.value;

async function loadMap() {
  const r = await value<LoadResult>(p.api.data.loadVolume({ file: ccp4Map('blob.ccp4') }) as never);
  await p.settle();
  return {
    node: r.made.find((m) => m.kind === 'volume')!.ref,
    repr: r.made.find((m) => m.kind === 'volume-representation')!.ref,
  };
}
async function loadBox() {
  const provider = p.host.engine.build().toRoot().apply(BoxShape3D, {});
  const repr = provider.apply(ShapeRepresentation3D, {});
  await provider.commit();
  await p.settle();
  return repr.ref;
}
async function loadPicks(n = 12) {
  const enc = new TextEncoder();
  const r = await value<LoadResult>(
    p.api.data.loadFiles({ files: [{ name: 'picks.star', bytes: enc.encode(picksStar(n)) }] }) as never,
  );
  await p.settle();
  return r.made.find((m) => m.kind === 'particles')!.ref;
}
async function load1cbs() {
  const { structure } = await loadCif(p.host.engine);
  await p.settle();
  return structure;
}

/** A canvas click on what the engine picked (the bridge's event). */
function click(loci: unknown, modifiers: Partial<InteractivityManager.ClickEvent['modifiers']> = {}) {
  p.input.click({
    current: { loci, repr: undefined },
    modifiers: { shift: false, alt: false, control: false, meta: false, ...modifiers },
    button: ButtonsType.Flag.Primary,
    buttons: ButtonsType.Flag.Primary,
  } as never);
}

describe('a volume’s part (cells, the whole volume)', () => {
  it('set, toggle and extend cells; the summary in words; clear and Restore bring them back', async () => {
    const { node } = await loadMap();
    const part = (cells: NodePart['cells']): NodePart => ({ node, cells });
    await run('selection.set', { part: part([[0, 9]]) });
    expect(summary()).toMatchObject({ label: '10 volume cells', kinds: ['volume'], empty: false, nodes: [node] });
    await run('selection.toggle', { part: part([5]) });
    expect(summary().label).toBe('9 volume cells');
    await run('selection.toggle', { part: part([5]) });
    expect(summary().label).toBe('10 volume cells');
    // Shift+click from the last pick: the cells between, added
    await run('selection.toggle', { part: part([20]) });
    await run('selection.extend', { part: part([25]) });
    expect(summary().label).toBe('16 volume cells');
    await run('selection.clear');
    expect(summary()).toMatchObject({ label: 'Nothing selected', empty: true });
    expect(p.models.selection.previous.value[0].label).toBe('16 volume cells');
    await run('selection.previous');
    expect(summary().label).toBe('16 volume cells');
  });

  it('the whole volume at its level; a level of another kind is refused on its field', async () => {
    const { node } = await loadMap();
    await run('selection.set-granularity', { kind: 'volume', level: 'whole-volume' });
    expect(p.models.selection.levels.value).toMatchObject({ volume: 'whole-volume', structure: 'residue' });
    await run('selection.toggle', { part: { node, cells: [3] } });
    expect(summary().label).toBe('1 volume');
    const bad = await p.commands.run('selection.set-granularity', { kind: 'volume', level: 'residue' });
    expect(bad).toMatchObject({ ok: false, field: 'level', detail: { code: 'struct.selection.bad-level' } });
  });

  it('a click on its isosurface in Select mode toggles the cell at the volume’s level; in Interact it does nothing', async () => {
    const { node, repr } = await loadMap();
    const volume = (p.host.engine.state.data.cells.get(repr)!.obj!.data as { sourceData: V }).sourceData;
    const cell = V.Cell.Loci(volume, [
      { indices: OrderedSet.ofSingleton(7 as V.CellIndex), instances: OrderedSet.ofSingleton(0 as V.InstanceIndex) },
    ]);
    click(cell);
    await p.settle();
    expect(summary().empty).toBe(true);
    await run('selection.set-mode', { mode: 'select' });
    click(cell);
    await p.settle();
    expect(summary()).toMatchObject({ label: '1 volume cell', nodes: [node] });
    click(cell);
    await p.settle();
    expect(summary().empty).toBe(true);
  });

  it('the bindings in Interact: Cmd/Ctrl+click toggles a cell, Shift+click extends from it', async () => {
    const { repr } = await loadMap();
    const volume = (p.host.engine.state.data.cells.get(repr)!.obj!.data as { sourceData: V }).sourceData;
    const at = (i: number) =>
      V.Cell.Loci(volume, [
        { indices: OrderedSet.ofSingleton(i as V.CellIndex), instances: OrderedSet.ofSingleton(0 as V.InstanceIndex) },
      ]);
    click(at(2), { control: true });
    await p.settle();
    expect(summary().label).toBe('1 volume cell');
    click(at(6), { shift: true });
    await p.settle();
    expect(summary().label).toBe('5 volume cells');
  });

  it('a rebuild (the isosurface’s level changed) keeps the cells; the node removed drops them and their history', async () => {
    const { node, repr } = await loadMap();
    await run('selection.set', { part: { node, cells: [[0, 3]] } });
    const params = p.host.engine.state.data.cells.get(repr)!.transform.params as { type: { params: object } };
    await p.host.engine
      .build()
      .to(repr)
      .update({ ...params, type: { ...params.type, params: { ...params.type.params, alpha: 0.5 } } })
      .commit();
    await p.settle();
    expect(summary().label).toBe('4 volume cells');
    await run('selection.set', { part: { node, cells: [[0, 1]] } });
    expect(p.models.selection.previous.value.length).toBeGreaterThan(0);
    await p.host.engine.build().delete(node).commit();
    await p.settle();
    expect(summary().empty).toBe(true);
    expect(p.models.selection.previous.value).toEqual([]);
  });

  it('Clipping › Around it from the selected cells cuts the volume’s representation (a sphere about them)', async () => {
    const { node, repr } = await loadMap();
    await run('selection.set', { part: { node, cells: [[0, 4]] } });
    const added = await run<{ ref: string }>('clipping.add', { target: 'selection', place: 'around' });
    const cut = (await run<readonly { ref: string; shape: string; representations: string[] }[]>('clipping.list')).find(
      (c) => c.ref === added.ref,
    )!;
    expect(cut).toMatchObject({ shape: 'sphere', representations: [repr] });
    // the cut sits around the cells, not the whole map
    const listed = await run<readonly { ref: string }[]>('clipping.representations', { target: 'selection' });
    expect(listed.map((r) => r.ref)).toEqual([repr]);
  });
});

describe('a shape’s part (groups, an instance, the whole shape)', () => {
  it('a group, then the whole shape at its level; a click on it in Select mode at the shape’s level', async () => {
    const node = await loadBox();
    await run('selection.set', { part: { node, groups: [0] } });
    expect(summary()).toMatchObject({ label: '1 shape group', kinds: ['shape'] });
    await run('selection.set', { part: { node, groups: [0] }, level: 'whole-shape' });
    expect(summary().label).toBe('1 shape');
    await run('selection.clear');
    await run('selection.set-mode', { mode: 'select' });
    await run('selection.set-granularity', { kind: 'shape', level: 'whole-shape' });
    const loci = (
      p.host.engine.state.data.cells.get(node)!.obj!.data as { repr: { getAllLoci(): unknown[] } }
    ).repr.getAllLoci()[0] as { shape: unknown };
    click({ kind: 'group-loci', shape: loci.shape, groups: [{ ids: OrderedSet.ofSingleton(0), instance: 0 }] });
    await p.settle();
    expect(summary()).toMatchObject({ label: '1 shape', nodes: [node] });
  });

  it('a rebuild from the same source keeps the groups; a shape made again from new data drops them (its groups mean other things)', async () => {
    const node = await loadBox();
    await run('selection.set', { part: { node, groups: [0] } });
    // the representation's own params: the same source, the groups kept
    const params = p.host.engine.state.data.cells.get(node)!.transform.params as Record<string, unknown>;
    await p.host.engine
      .build()
      .to(node)
      .update({ ...params, alpha: 0.5 } as never)
      .commit();
    await p.settle();
    expect(p.models.selection.nodes.value.get(node)?.words).toBe('1 shape group');
    // the provider's params: the shape made from new data, the part gone as with a removed node
    const provider = p.host.engine.state.data.cells.get(node)!.transform.parent;
    await p.host.engine
      .build()
      .to(provider)
      .update({
        ...(p.host.engine.state.data.cells.get(provider)!.transform.params as object),
        scale: [2, 2, 2],
      } as never)
      .commit();
    await p.settle();
    expect(p.models.selection.nodes.value.has(node)).toBe(false);
  });
});

describe('a particle list’s part (particles, the whole list)', () => {
  it('particles toggled and extended along their indices; the whole list at its level', async () => {
    const node = await loadPicks(12);
    await run('selection.set', { part: { node, particles: [1] } });
    await run('selection.add', { part: { node, particles: [3] } });
    expect(summary().label).toBe('2 particles');
    await run('selection.extend', { part: { node, particles: [6] } });
    // from 3 (the last pick) to 6: 4 added beside 1
    expect(summary().label).toBe('5 particles');
    await run('selection.set', { part: { node, particles: [1] }, level: 'whole-list' });
    expect(summary().label).toBe('1 particle list');
  });
});

describe('several kinds at once; what reads them', () => {
  it('atoms and a volume’s cells: the summary by kind; Color reads the atoms; a selection of cells only is refused with why', async () => {
    const structure = await load1cbs();
    const { node } = await loadMap();
    await run('selection.set', { target: 'A:12' });
    await run('selection.add', { part: { node, cells: [[0, 13]] } });
    expect(summary()).toMatchObject({
      kinds: ['structure', 'volume'],
      structures: [structure],
      nodes: [node],
      others: '14 volume cells',
    });
    expect(summary().label).toMatch(/^1 residue \(\d+ atoms\) · 14 volume cells$/);
    // a structure reader reads the atoms only
    await run('representation.color', { target: 'selection', color: 0xf28e2b });
    expect(p.models.looks.layers(structure).value).toHaveLength(1);
    // a set of atoms replaces the whole selection, the cells too
    await run('selection.set', { part: { node, cells: [0] } });
    expect(summary().kinds).toEqual(['volume']);
    const refused = await p.commands.run('representation.color', { target: 'selection', color: 0xf28e2b });
    expect(refused).toMatchObject({ ok: false });
    expect(refused.message).toBe('Select atoms first (the selection is 1 volume cell)');

    // a named selection is atoms: Save as… says so
    const saved = await p.commands.run('selection.save-named', { name: 'cells' });
    expect(saved).toMatchObject({ ok: false, message: 'Select atoms first (the selection is 1 volume cell)' });
  });

  it('Around from cells only: the atoms within N Å of the cells’ sphere, the cells kept; Expand to Structure makes the volume whole, its other levels refused with why', async () => {
    const structure = await load1cbs();
    const { node } = await loadMap();
    await run('selection.set', { part: { node, cells: [[0, 728]] } });
    const sphere = Loci.getBoundingSphere(p.models.selection.nodes.value.get(node)!.loci)!;
    const atoms = await run<{ count: number }>('selection.around', { radius: 8, wholeResidues: false });
    expect(atoms.count).toBeGreaterThan(0);
    expect(summary().kinds).toEqual(['structure', 'volume']);
    // every atom within the sphere grown by the radius
    const loci = p.models.selection.lociOf(structure)!;
    const pos = Vec3();
    StructureElement.Loci.forEachLocation(loci, (l) => {
      StructureElement.Location.position(pos, l);
      expect(Vec3.distance(pos, sphere.center)).toBeLessThanOrEqual(sphere.radius + 8 + 1e-3);
    });
    await run('selection.set', { part: { node, cells: [[0, 3]] } });
    const refused = await p.commands.run('selection.expand', { by: 'residue' });
    expect(refused).toMatchObject({ ok: false, field: 'by', detail: { code: 'struct.selection.bad-level' } });
    expect(refused.message).toBe('No residues in 4 volume cells: Structure makes each whole');
    await run('selection.expand', { by: 'structure' });
    expect(summary().label).toBe('1 volume');
  });

  it('Hide over cells only is refused with why (it reads atoms; a volume hides from its node), the cells kept', async () => {
    await load1cbs();
    const { node } = await loadMap();
    await run('selection.set', { part: { node, cells: [[0, 3]] } });
    const hide = await p.commands.run('representation.hide', { target: 'selection' });
    expect(hide).toMatchObject({ ok: false, message: 'Select atoms first (the selection is 4 volume cells)' });
    expect(summary().label).toBe('4 volume cells');
  });

  it('why a structure reader has nothing, in words with no verb on the count: one item, many, several kinds', async () => {
    const { node } = await loadMap();
    const box = await loadBox();
    const noAtoms = () => p.models.selection.noAtoms();
    await run('selection.set', { part: { node, cells: [0] } });
    expect(noAtoms()).toBe('Select atoms first (the selection is 1 volume cell)');
    await run('selection.set', { part: { node, cells: [[0, 13]] } });
    expect(noAtoms()).toBe('Select atoms first (the selection is 14 volume cells)');
    await run('selection.add', { part: { node: box }, level: 'whole-shape' });
    expect(noAtoms()).toBe('Select atoms first (the selection is 14 volume cells · 1 shape)');
  });

  it('a level in words, never its id plus an “s”: Expand to entities, picking by chain in every instance', async () => {
    await load1cbs();
    await run('selection.set', { target: 'A:12' });
    expect((await p.commands.run('selection.expand', { by: 'entity' })).message).toBe('Expanded to whole entities');
    expect((await p.commands.run('selection.expand', { by: 'entity' })).message).toBe('Already whole entities');
    const picking = await p.commands.run('selection.set-granularity', { level: 'chain-instances' });
    expect(picking.message).toBe('Picking by chain in every instance');
    await run('selection.set-granularity', { level: 'residue' });
  });

  it('Around: an empty part (its sphere radius 0 at the origin) adds nothing; a sphere over a whole structure takes it whole, no atom searched', async () => {
    const structure = await load1cbs();
    const node = await loadBox();
    const data = p.models.scene.structureData(structure)!;
    // a shape whose group bounds nothing: the engine gives a zero sphere at the origin
    const empty = ShapeData.create(
      'empty',
      {},
      {} as never,
      () => 0 as never,
      () => 1,
      () => '',
      1,
      [Mat4.identity()],
    );
    (empty as { getGroupBoundingSphere?: unknown }).getGroupBoundingSphere = (_: unknown, out?: Sphere3D) =>
      Sphere3D.copy(out ?? Sphere3D(), Sphere3D.zero());
    const part = ShapeGroup.Loci(empty, [{ ids: OrderedSet.ofSingleton(0), instance: 0 }]);
    p.models.selection.applyNode('set', node, part, (await loadKinds()).KindAdapters, 'shape');
    const r = await run<{ count: number }>('selection.around', { radius: 100 });
    expect(r.count).toBe(0);
    expect(p.models.selection.lociOf(structure)).toBeUndefined();
    // a sphere over the whole structure: every atom, by whole units (no per-atom search)
    const counts = { searched: 0 };
    const all = atomsNear(data, [Sphere3D.expand(Sphere3D(), data.boundary.sphere, 1)], 0, counts);
    expect(StructureElement.Loci.size(all)).toBe(data.elementCount);
    expect(counts.searched).toBe(0);
  });

  it('Invert and Select all over atoms and cells: one history entry each; Restore brings the selection before back', async () => {
    await load1cbs();
    const { node } = await loadMap();
    await run('selection.set', { target: 'A:12' });
    await run('selection.add', { part: { node, cells: [[0, 3]] } });
    const before = summary().label;
    const entries = p.models.selection.previous.value.length;
    await run('selection.invert');
    expect(p.models.selection.previous.value.length).toBe(entries + 1);
    expect(p.models.selection.previous.value[0].label).toBe(before);
    await run('selection.all');
    expect(p.models.selection.previous.value.length).toBe(entries + 2);
    await run('selection.restore', { index: 1 });
    expect(summary().label).toBe(before);
  });

  it('Select all and Invert act within the kinds selected; the camera frames the cells', async () => {
    await load1cbs();
    const { node } = await loadMap();
    await run('selection.set', { part: { node, cells: [[0, 9]] } });
    await run('selection.invert');
    const total = p.models.selection.nodes.value.get(node)!.count + 10;
    expect(summary().kinds).toEqual(['volume']);
    await run('selection.invert');
    expect(p.models.selection.nodes.value.get(node)!.count).toBe(10);
    await run('selection.all');
    expect(summary()).toMatchObject({ kinds: ['volume'], label: '1 volume' });
    expect(total).toBeGreaterThan(10);
    // headless: the pending camera framed on the volume's part
    const framed = await p.commands.run('camera.frame', { target: 'selection' });
    expect(framed.ok, framed.message).toBe(true);
  });
});

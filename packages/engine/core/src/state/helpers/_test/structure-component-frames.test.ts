/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

import { afterEach, describe, expect, it, vi } from 'vitest';
import '@molstar/model/script/runtime/query/table'; // (registers the symbols of the queries)
import { CIF } from '@molstar/io/reader/cif';
import { StateTransformer } from '@molstar/core/state';
import { Column, Table } from '@molstar/core/data/db';
import { Mat4, Vec3 } from '@molstar/core/math/linear-algebra';
import { trajectoryFromMmCIF } from '@molstar/model/formats/structure/mmcif';
import { IndexPairBonds } from '@molstar/model/formats/structure/property/bonds/index-pair';
import { Coordinates, type Frame, Model, Structure, StructureElement, Time } from '@molstar/model/model/structure';
import {
  type StructureComponentParams,
  createStructureComponent,
  updateStructureComponent,
} from '../structure-component.js';

// A component of a list of atoms over the frames of a trajectory

/** Chains A and B of 4 residues, 1.5 Å apart so that atoms of the two are bonded, and chain C far from them */
function mmcif() {
  const lines = [
    'data_T',
    'loop_',
    ...'group_PDB id type_symbol label_atom_id label_alt_id label_comp_id label_asym_id label_entity_id label_seq_id pdbx_PDB_ins_code Cartn_x Cartn_y Cartn_z occupancy B_iso_or_equiv auth_seq_id auth_comp_id auth_asym_id auth_atom_id pdbx_PDB_model_num'
      .split(' ')
      .map((c) => `_atom_site.${c}`),
  ];
  let id = 1;
  for (const [asym, y] of [
    ['A', 0],
    ['B', 1.5],
    ['C', 50],
  ] as const) {
    let x = 0;
    for (let r = 1; r <= 4; r++) {
      for (const name of ['N', 'CA', 'C', 'O']) {
        lines.push(
          `ATOM ${id++} ${name[0]} ${name} . ALA ${asym} 1 ${r} ? ${(x += 1.4)} ${y} 0 1 10 ${r} ALA ${asym} ${name} 1`,
        );
      }
    }
  }
  return `${lines.join('\n')}\n`;
}

/** Three frames of the file's atoms, each shifted along x */
async function createFrames(): Promise<Model[]> {
  const parsed = await CIF.parseText(mmcif()).run();
  if (parsed.isError) throw new Error(parsed.message);
  const topology = (await trajectoryFromMmCIF(parsed.result.blocks[0], parsed.result).run()).representative;
  const { x, y, z } = topology.atomicConformation;
  const frames: Frame[] = [0, 1, 2].map((k) => ({
    elementCount: x.length,
    time: Time(k, 'step'),
    x: Float32Array.from(x, (v) => v + k),
    y: Float32Array.from(y),
    z: Float32Array.from(z),
    xyzOrdering: { isIdentity: true },
  }));
  const trajectory = Model.trajectoryFromModelAndCoordinates(
    topology,
    Coordinates.create(frames, Time(1, 'step'), Time(0, 'step')),
  );
  return [0, 1, 2].map((i) => trajectory.getFrameAtIndex(i) as Model);
}

/** The first frame's root, its bonds between units computed, as after a first draw */
function rootOf(model: Model, dynamicBonds = false) {
  const root = Structure.ofModel(model, { dynamicBonds });
  expect(root.interUnitBonds.edgeCount).toBeGreaterThan(0);
  return root;
}

function bundle(structure: Structure, asyms: string[], label = ''): StructureComponentParams {
  const params = StructureElement.Bundle.fromSchema(structure, {
    items: asyms.map((label_asym_id) => ({ label_asym_id })),
  });
  return { type: { name: 'bundle', params }, nullIfEmpty: true, label };
}

/** The elements, their positions and the bonds between units */
function describeStructure(s: Structure) {
  const p = Vec3();
  const units = s.units.map((u) => ({
    id: u.id,
    elements: Array.from(u.elements),
    positions: Array.from(u.elements, (e) => Array.from(u.conformation.position(e, p))),
  }));
  const bonds: string[] = [];
  for (const u of s.units) {
    for (const pair of s.interUnitBonds.getConnectedUnits(u.id)) {
      for (const i of pair.connectedIndices) {
        for (const edge of pair.getEdges(i))
          bonds.push(`${pair.unitA}:${i}-${pair.unitB}:${edge.indexB}:${edge.props.order}`);
      }
    }
  }
  return { units, bonds: bonds.sort() };
}

const toStructure = () => vi.spyOn(StructureElement.Bundle, 'toStructure');
afterEach(() => vi.restoreAllMocks());

/** The component of `params` on `first`, updated to `next`: whether it was made again, and it beside a new one */
function update(first: Structure, next: Structure, params: StructureComponentParams, newParams = params) {
  const cache: any = {};
  const obj = createStructureComponent(first, params, cache) as any;
  expect(obj.data.interUnitBonds.edgeCount).toBeGreaterThan(0);
  const made = toStructure();
  const result = updateStructureComponent(next, obj, params, newParams, cache);
  const remade = made.mock.calls.length > 0;
  made.mockRestore();
  const fresh = createStructureComponent(next, newParams, {} as any) as any;
  return { obj, cache, result, remade, fresh };
}

describe('a component of a bundle on the next frame', async () => {
  const frames = await createFrames();

  it('is remapped to it, and is the component made anew', () => {
    const root = rootOf(frames[0]);
    const next = root.remapModel(frames[1]);
    const { obj, cache, result, remade, fresh } = update(root, next, bundle(root, ['A', 'B']));
    expect(remade).toBe(false);
    expect(result).toBe(StateTransformer.UpdateResult.Updated);
    expect(obj.data.model).toBe(frames[1]);
    expect(obj.data.parent).toBe(next);
    expect(cache.source).toBe(next);
    expect(cache.isSource).toBe(false);
    expect(describeStructure(obj.data)).toEqual(describeStructure(fresh.data));
    expect(describeStructure(obj.data).bonds.length).toBeGreaterThan(0);
    expect(obj.description).toBe(fresh.description);
  });

  it('takes a changed label with it', () => {
    const root = rootOf(frames[0]);
    const p = bundle(root, ['A', 'B'], 'One');
    const { obj, remade } = update(root, root.remapModel(frames[1]), p, { ...p, label: 'Two' });
    expect(remade).toBe(false);
    expect(obj.label).toBe('Two');
  });

  it('is made again with bonds computed per frame', () => {
    const root = rootOf(frames[0], true);
    const { obj, remade, fresh } = update(root, root.remapModel(frames[1]), bundle(root, ['A', 'B']));
    expect(remade).toBe(true);
    expect(describeStructure(obj.data)).toEqual(describeStructure(fresh.data));
  });

  it('is made again where the frame also moves the structure', () => {
    const root = rootOf(frames[0]);
    const moved = Structure.transform(root.remapModel(frames[1]), Mat4.fromTranslation(Mat4(), Vec3.create(0, 0, 9)));
    const { obj, remade, fresh } = update(root, moved, bundle(root, ['A', 'B']));
    expect(remade).toBe(true);
    expect(describeStructure(obj.data)).toEqual(describeStructure(fresh.data));
  });

  it('is made again when its list changed', () => {
    const root = rootOf(frames[0]);
    const { obj, remade, fresh } = update(
      root,
      root.remapModel(frames[1]),
      bundle(root, ['A', 'B']),
      bundle(root, ['A', 'B', 'C']),
    );
    expect(remade).toBe(true);
    expect(describeStructure(obj.data)).toEqual(describeStructure(fresh.data));
  });

  it('is made again where the frame brings other bonds', async () => {
    const [a, b] = await createFrames();
    const pairs = (from: number, to: number) =>
      IndexPairBonds.fromData({
        pairs: Table.ofColumns(
          { indexA: Column.Schema.int, indexB: Column.Schema.int },
          { indexA: Column.ofIntArray([from]), indexB: Column.ofIntArray([to]) },
        ),
        count: a.atomicHierarchy.atoms._rowCount,
      });
    IndexPairBonds.Provider.set(a, pairs(0, 16));
    IndexPairBonds.Provider.set(b, pairs(1, 17));
    const root = rootOf(a);
    const { remade } = update(root, root.remapModel(b), bundle(root, ['A', 'B']));
    expect(remade).toBe(true);
  });

  it('is empty for a structure of other atoms, and made again when they are back', () => {
    const root = rootOf(frames[0]);
    const p = { ...bundle(root, ['A', 'B']), nullIfEmpty: false };
    const cache: any = {};
    const obj = createStructureComponent(root, p, cache) as any;
    const other = root.subsetBuilder(true);
    other.setUnit(root.units[0].id, root.units[0].elements);
    updateStructureComponent(other.getStructure(), obj, p, p, cache);
    expect(obj.data.elementCount).toBe(0);
    const next = root.remapModel(frames[1]);
    updateStructureComponent(next, obj, p, p, cache);
    expect(obj.data.elementCount).toBe(32);
    expect(obj.data.model).toBe(frames[1]);
  });
});

describe('a static component', async () => {
  const frames = await createFrames();

  it('is queried again where the frame brings other bonds', async () => {
    const [a, b] = await createFrames();
    const pairs = () =>
      IndexPairBonds.fromData({
        pairs: Table.ofColumns(
          { indexA: Column.Schema.int, indexB: Column.Schema.int },
          { indexA: Column.ofIntArray([0]), indexB: Column.ofIntArray([16]) },
        ),
        count: a.atomicHierarchy.atoms._rowCount,
      });
    IndexPairBonds.Provider.set(a, pairs());
    IndexPairBonds.Provider.set(b, pairs());
    const root = rootOf(a);
    const all: StructureComponentParams = { type: { name: 'static', params: 'all' }, nullIfEmpty: true, label: '' };
    const cache: any = {};
    const obj = createStructureComponent(root, all, cache) as any;
    expect(updateStructureComponent(root.remapModel(b), obj, all, all, cache)).toBe(
      StateTransformer.UpdateResult.Recreate,
    );
  });

  it('is remapped to the next frame', () => {
    const root = rootOf(frames[0]);
    const all: StructureComponentParams = { type: { name: 'static', params: 'polymer' }, nullIfEmpty: true, label: '' };
    const cache: any = {};
    const obj = createStructureComponent(root, all, cache) as any;
    const next = root.remapModel(frames[1]);
    expect(updateStructureComponent(next, obj, all, all, cache)).toBe(StateTransformer.UpdateResult.Updated);
    expect(obj.data.model).toBe(frames[1]);
  });
});

/**
 * Copyright (c) 2027 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author Alexander Rose <alexander.rose@weirdbyte.de>
 */

import { expect, it } from 'vitest';
import { PluginContext } from '@molstar/engine/context';
import { DefaultPluginSpec } from '@molstar/engine/default-spec';
import { Model, Structure } from '@molstar/model/model/structure';
import { Coordinates, type Frame, Time } from '@molstar/model/model/structure/coordinates';
import { PolymerSequenceWrapper } from '../polymer.js';

const loop = (category: string, fields: string, rows: string[]) => [
  'loop_',
  ...fields.split(' ').map((f) => `_${category}.${f}`),
  ...rows,
];
/** A chain of three residues, the last of them not modeled. */
const MissingLast = [
  'data_TEST',
  ...loop('entity', 'id type', ['1 polymer']),
  ...loop(
    'entity_poly_seq',
    'entity_id num mon_id hetero',
    [1, 2, 3].map((i) => `1 ${i} ALA n`),
  ),
  ...loop(
    'pdbx_unobs_or_zero_occ_residues',
    'id polymer_flag occupancy_flag PDB_model_num auth_asym_id auth_comp_id auth_seq_id PDB_ins_code label_asym_id label_comp_id label_seq_id',
    ['1 Y 1 1 A ALA 3 ? A ALA 3'],
  ),
  ...loop(
    'atom_site',
    'group_PDB id type_symbol label_atom_id label_comp_id label_asym_id label_entity_id label_seq_id Cartn_x Cartn_y Cartn_z auth_seq_id auth_asym_id pdbx_PDB_model_num',
    [1, 2].map((i) => `ATOM ${i} C CA ALA A 1 ${i} ${i * 3.8} 0.0 0.0 ${i} A 1`),
  ),
  '',
].join('\n');

it('the residues not modeled are the same in every frame of a trajectory of coordinates', async () => {
  const plugin = new PluginContext(DefaultPluginSpec());
  await plugin.init();
  const data = await plugin.builders.data.rawData({ data: MissingLast });
  const model = (await plugin.builders.structure.parseTrajectory(data, 'mmcif')).data!.representative;
  plugin.dispose();
  const frame = (i: number): Frame => ({
    elementCount: 2,
    time: Time(i, 'ps'),
    x: [i, i + 4],
    y: [0, 0],
    z: [0, 0],
    xyzOrdering: { isIdentity: true },
  });
  const coordinates = Coordinates.create([0, 1, 2].map(frame), Time(1, 'ps'), Time(0, 'ps'));
  const moved = Model.trajectoryFromModelAndCoordinates(model, coordinates);
  const colors = [model, ...[0, 1, 2].map((i) => moved.getFrameAtIndex(i) as Model)].map((m) => {
    const structure = Structure.ofModel(m);
    const wrapper = new PolymerSequenceWrapper({ structure, units: structure.units });
    return [0, 1, 2].map((i) => wrapper.residueColor(i));
  });
  expect(colors[0][0]).toBe(colors[0][1]);
  expect(colors[0][2]).not.toBe(colors[0][0]);
  expect(colors.slice(1)).toEqual([colors[0], colors[0], colors[0]]);
});

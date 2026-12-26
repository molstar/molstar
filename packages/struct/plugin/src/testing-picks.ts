/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

// Small particle lists made in code (plugin › Testing): a RELION STAR of picks, a Simularium trajectory in its JSON
// form; no file read, so the browser's stories load them too. A few hundred particles: the particle suites' memory
// rule is about their fixtures' size, these stay small.

/** A RELION STAR of `n` picks in one tomogram (`TS_01`), on a grid, each with its angles. */
export function picksStar(n: number): string {
  const lines = [
    'data_optics',
    'loop_',
    '_rlnOpticsGroup #1',
    '_rlnTomoTiltSeriesPixelSize #2',
    '0 10.000000',
    '',
    'data_particles',
    'loop_',
    '_rlnCoordinateX #1',
    '_rlnCoordinateY #2',
    '_rlnCoordinateZ #3',
    '_rlnAngleRot #4',
    '_rlnAngleTilt #5',
    '_rlnAnglePsi #6',
    '_rlnMicrographName #7',
    '_rlnOpticsGroup #8',
  ];
  for (let i = 0; i < n; i++) {
    const x = 20 + (i % 10) * 8;
    const y = 20 + (Math.floor(i / 10) % 10) * 8;
    const z = 20 + Math.floor(i / 100) * 8;
    lines.push(`${x} ${y} ${z} ${(i * 37) % 360} ${(i * 11) % 180} ${(i * 53) % 360} TS_01.mrc 0`);
  }
  return `${lines.join('\n')}\n`;
}

/** A Simularium trajectory (JSON) of `n` spheres of three agent types over `frames` frames, drifting along x. */
export function framesSimularium(n: number, frames: number): string {
  const types = ['actin', 'myosin', 'tropomyosin'];
  const bundleData = Array.from({ length: frames }, (_, f) => {
    const data: number[] = [];
    for (let i = 0; i < n; i++) {
      // vis type, instance, type, x, y, z, rotation, radius, no subpoints
      data.push(1000, i, i % types.length, (i % 10) * 6 - 27 + f * 2, Math.floor(i / 10) * 6 - 27, 0, 0, 0, 0, 2, 0);
    }
    return { frameNumber: f, time: f * 0.5, data };
  });
  return JSON.stringify({
    trajectoryInfo: {
      version: 3,
      timeUnits: { magnitude: 1, name: 'ns' },
      timeStepSize: 0.5,
      totalSteps: frames,
      spatialUnits: { magnitude: 1, name: 'nm' },
      size: { x: 100, y: 100, z: 100 },
      typeMapping: Object.fromEntries(types.map((name, i) => [`${i}`, { name, geometry: { displayType: 'SPHERE' } }])),
    },
    spatialData: { version: 1, msgType: 1, bundleStart: 0, bundleSize: frames, bundleData },
  });
}

/** An assembly CellPack wrote (mmCIF): its data block's name says so; an entity of two atoms placed twice. */
export const cellPackCif = (): string => `data_cellpack_test
loop_
_entity.id
_entity.type
_entity.pdbx_description
1 polymer interior.a
#
loop_
_atom_site.group_PDB
_atom_site.id
_atom_site.type_symbol
_atom_site.label_atom_id
_atom_site.label_comp_id
_atom_site.label_asym_id
_atom_site.label_entity_id
_atom_site.label_seq_id
_atom_site.Cartn_x
_atom_site.Cartn_y
_atom_site.Cartn_z
_atom_site.auth_seq_id
_atom_site.auth_asym_id
_atom_site.pdbx_PDB_model_num
ATOM 1 C CA ALA A 1 1 0.0 0.0 0.0 1 A 1
ATOM 2 C CA ALA A 1 2 3.8 0.0 0.0 2 A 1
#
loop_
_pdbx_struct_assembly_gen.assembly_id
_pdbx_struct_assembly_gen.oper_expression
_pdbx_struct_assembly_gen.asym_id_list
1 1,2 A
#
loop_
_pdbx_struct_oper_list.id
_pdbx_struct_oper_list.matrix[1][1]
_pdbx_struct_oper_list.matrix[1][2]
_pdbx_struct_oper_list.matrix[1][3]
_pdbx_struct_oper_list.vector[1]
_pdbx_struct_oper_list.matrix[2][1]
_pdbx_struct_oper_list.matrix[2][2]
_pdbx_struct_oper_list.matrix[2][3]
_pdbx_struct_oper_list.vector[2]
_pdbx_struct_oper_list.matrix[3][1]
_pdbx_struct_oper_list.matrix[3][2]
_pdbx_struct_oper_list.matrix[3][3]
_pdbx_struct_oper_list.vector[3]
1 1 0 0 0 0 1 0 0 0 0 1 0
2 1 0 0 50 0 1 0 0 0 0 1 0
#
`;

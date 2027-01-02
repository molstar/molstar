/**
 * Copyright (c) 2027 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author Alexander Rose <alexander.rose@weirdbyte.de>
 */

import { describe, expect, it } from 'vitest';
import { Column } from '@molstar/core/data/db';
import type { Task } from '@molstar/core/task';
import { CIF } from '@molstar/io/reader/cif';
import { parseGRO } from '@molstar/io/reader/gro/parser';
import { parseLammpsData } from '@molstar/io/reader/lammps/data/parser';
import { parseMol } from '@molstar/io/reader/mol/parser';
import { parseMol2 } from '@molstar/io/reader/mol2/parser';
import { parsePDB } from '@molstar/io/reader/pdb/parser';
import { parsePsf } from '@molstar/io/reader/psf/parser';
import { parseSdf } from '@molstar/io/reader/sdf/parser';
import { parseXyz } from '@molstar/io/reader/xyz/parser';
import { Model } from '@molstar/model/model/structure/model';
import { Structure, type Unit } from '@molstar/model/model/structure/structure';
import { Coordinates, Time } from '../../../model/structure/coordinates/coordinates.js';
import type { Trajectory } from '../../../model/structure/trajectory.js';
import { trajectoryFromCifCore } from '../cif-core.js';
import { atomRowsById } from '../common/atom-rows.js';
import { trajectoryFromGRO } from '../gro.js';
import { trajectoryFromLammpsData } from '../lammps-data.js';
import { trajectoryFromMmCIF } from '../mmcif.js';
import { trajectoryFromMol } from '../mol.js';
import { trajectoryFromMol2 } from '../mol2.js';
import { trajectoryFromPDB } from '../pdb.js';
import { AtomSiteAnisotrop } from '../property/anisotropic.js';
import { IndexPairBonds } from '../property/bonds/index-pair.js';
import { AtomPartialCharge } from '../property/partial-charge.js';
import { topologyFromPsf } from '../psf.js';
import { trajectoryFromSdf } from '../sdf.js';
import { trajectoryFromXyz } from '../xyz.js';

// Whatever order and ids a file gives its atoms, each has its own position, element, charge, bonds and the rest
// (model.md §2 "Rows of a model"). An atom is told by its x, and what it should have is by its number here.

interface Atom {
  name: string;
  /** 1 or 2: two molecules, which a file may mix */
  mol: number;
  at: [number, number, number];
}
const Atoms: Atom[] = [
  { name: 'C1', mol: 1, at: [1, 1, 1] },
  { name: 'O1', mol: 1, at: [2.4, 1, 1] },
  { name: 'N1', mol: 1, at: [1.1, 2.4, 1] },
  { name: 'S1', mol: 2, at: [12, 1, 1] },
  { name: 'F1', mol: 2, at: [13.6, 1, 1] },
  { name: 'P1', mol: 2, at: [12.1, 3, 1] },
];
const Bonds = [
  [0, 1],
  [0, 2],
  [3, 4],
  [3, 5],
];
const Together = [0, 1, 2, 3, 4, 5];
// (the first atom's molecule is the model's first)
const Mixed = [0, 3, 1, 4, 2, 5];
const MixedOtherwise = [5, 2, 4, 1, 3, 0];

/** An atom as a file has it: its number in `Atoms` and the id it is given. */
type Row = Atom & { n: number; id: number };
const Ids: { [name: string]: (n: number, row: number) => number } = {
  'by row': (_, row) => row + 1,
  'in another order': (n) => n + 1,
  'with gaps': (n) => 10 * n + 11,
};

/** What a format says of an atom beside its position, by the atom's number. */
const Values = {
  element: (n: number) => Atoms[n].name[0],
  charge: (n: number) => (n + 1) / 10,
  formal: (n: number) => (n % 3) - 1,
  b: (n: number) => n + 20,
  u11: (n: number) => (n + 1) / 100,
  vx: (n: number) => n + 1,
};
type Value = keyof typeof Values;

interface Format {
  /** The models of a file of these atoms; where it has no models, of its first */
  read: (models: Row[][]) => Promise<Model[]>;
  says: (Value | 'bonds')[];
  /** Whether atoms have ids, by which bonds name them */
  ids?: boolean;
  models?: boolean;
}

const parsed = async <T>(task: Task<{ isError: false; result: T } | { isError: true; message: string } | any>) => {
  const result = await task.run();
  if (result.isError) throw new Error(result.message);
  return result.result as T;
};
const modelsOf = async (task: Task<Trajectory>) => {
  const trajectory = await task.run();
  return Array.from({ length: trajectory.frameCount }, (_, i) => trajectory.getFrameAtIndex(i) as Model);
};
const lines = (...all: (string | string[])[]) => `${all.flat().join('\n')}\n`;
/** Bonds by what `name` gives the atoms. */
const bondLines = (rows: Row[], line: (a: Row, b: Row, i: number) => string) => {
  const byNumber = new Map(rows.map((r) => [r.n, r]));
  return Bonds.map(([a, b], i) => line(byNumber.get(a)!, byNumber.get(b)!, i));
};
const residue = (r: Row) => (r.mol === 1 ? 'LIG' : 'SOL');

const pdbLine = (r: Row, end = '') =>
  `HETATM${`${r.id}`.padStart(5)}  ${r.name.padEnd(3)} ${residue(r)} ${'AB'[r.mol - 1]}${'1'.padStart(4)}    ${r.at.map((v) => v.toFixed(3).padStart(8)).join('')}  1.00${Values.b(r.n).toFixed(2).padStart(6)}${end}`;
const pdb = (models: Row[][], end: (r: Row) => string, variant?: 'pdbqt', more: string[] = []) => {
  const text = lines(
    models.flatMap((rows, i) => [`MODEL     ${i + 1}`, ...rows.map((r) => pdbLine(r, end(r))), 'ENDMDL']),
    more,
    'END',
  );
  return parsed<any>(parsePDB(text, 'T', variant as any)).then((file) => modelsOf(trajectoryFromPDB(file)));
};
const v3000 = (rows: Row[]) =>
  lines(
    ['T', '', '', '  0  0  0     0  0            999 V3000', 'M  V30 BEGIN CTAB'],
    `M  V30 COUNTS ${rows.length} ${Bonds.length} 0 0 0`,
    'M  V30 BEGIN ATOM',
    rows.map((r) => `M  V30 ${r.id} ${r.name[0]} ${r.at.join(' ')} 0`),
    ['M  V30 END ATOM', 'M  V30 BEGIN BOND'],
    bondLines(rows, (a, b, i) => `M  V30 ${i + 1} 1 ${a.id} ${b.id}`),
    ['M  V30 END BOND', 'M  V30 END CTAB', 'M  END'],
  );
const v2000 = (rows: Row[]) => {
  const n = (v: number) => `${v}`.padStart(3);
  const charged = rows.map((r, i) => [i + 1, Values.formal(r.n)]).filter(([, q]) => q !== 0);
  return lines(
    ['T', '', '', `${n(rows.length)}${n(Bonds.length)}  0  0  0  0  0  0  0  0999 V2000`],
    rows.map((r) => `${r.at.map((v) => v.toFixed(4).padStart(10)).join('')} ${r.name[0].padEnd(3)} 0  0  0  0  0  0`),
    bondLines(rows, (a, b) => `${n(rows.indexOf(a) + 1)}${n(rows.indexOf(b) + 1)}  1  0`),
    `M  CHG${n(charged.length)}${charged.map(([i, q]) => ` ${n(i)} ${n(q)}`).join('')}`,
    'M  END',
  );
};

const Formats: { [name: string]: Format } = {
  mmCIF: {
    says: ['element', 'b', 'formal', 'u11', 'bonds'],
    ids: true,
    models: true,
    read: async (models) => {
      const site =
        'group_PDB id type_symbol label_atom_id label_comp_id label_asym_id label_entity_id label_seq_id Cartn_x Cartn_y Cartn_z auth_seq_id B_iso_or_equiv pdbx_formal_charge pdbx_PDB_model_num';
      const before = models.map((_, m) => models.slice(0, m).reduce((sum, rows) => sum + rows.length, 0) * 20);
      const own = models.map((rows, m) => rows.map((r) => ({ ...r, id: r.id + before[m] })));
      const text = lines(
        ['data_T', 'loop_', ...site.split(' ').map((c) => `_atom_site.${c}`)],
        own.flatMap((rows, m) =>
          rows.map(
            (r) =>
              `HETATM ${r.id} ${r.name[0]} ${r.name} ${residue(r)} ${'AB'[r.mol - 1]} ${r.mol} . ${r.at.join(' ')} 1 ${Values.b(r.n)} ${Values.formal(r.n)} ${m + 1}`,
          ),
        ),
        ['loop_', '_atom_site_anisotrop.id', '_atom_site_anisotrop.U[1][1]'],
        own.flatMap((rows) => [...rows].reverse().map((r) => `${r.id} ${Values.u11(r.n)}`)),
        'loop_',
        ['atom_id_1', 'atom_id_2', 'value_order', 'type_id'].map((c) => `_molstar_bond_site.${c}`),
        own.flatMap((rows) => bondLines(rows, (a, b) => `${a.id} ${b.id} sing covale`)),
        // to an atom the file does not have
        [`${own[0][0].id} 9999 sing covale`, `9999 ${own[0][1].id} sing covale`],
      );
      const file = await parsed<any>(CIF.parseText(text));
      return modelsOf(trajectoryFromMmCIF(file.blocks[0]));
    },
  },
  PDB: {
    says: ['element', 'b', 'bonds'],
    ids: true,
    models: true,
    read: (models) =>
      pdb(
        models,
        (r) => r.name[0].padStart(12),
        undefined,
        bondLines(models[0], (a, b) => `CONECT${`${a.id}`.padStart(5)}${`${b.id}`.padStart(5)}`),
      ),
  },
  PDBQT: {
    says: ['element', 'b', 'charge'],
    ids: true,
    models: true,
    read: (models) => pdb(models, (r) => `    ${Values.charge(r.n).toFixed(3).padStart(6)} ${r.name[0]} `, 'pdbqt'),
  },
  GRO: {
    says: ['element', 'vx'],
    models: true,
    read: async (models) => {
      const text = lines(
        models.flatMap((rows, m) => [
          `T t= ${m}.0`,
          `${rows.length}`,
          ...rows.map(
            (r, i) =>
              `${`${r.mol}`.padStart(5)}${residue(r).padEnd(5)}${r.name.padStart(5)}${`${i + 1}`.padStart(5)}${r.at.map((v) => (v / 10).toFixed(3).padStart(8)).join('')}${[Values.vx(r.n) / 10, 0, 0].map((v) => v.toFixed(4).padStart(8)).join('')}`,
          ),
          '   9.00000   9.00000   9.00000',
        ]),
      );
      return modelsOf(trajectoryFromGRO(await parsed<any>(parseGRO(text))));
    },
  },
  XYZ: {
    says: ['element'],
    models: true,
    read: async (models) => {
      const text = lines(
        models.flatMap((rows) => [`${rows.length}`, 'T', ...rows.map((r) => `${r.name[0]} ${r.at.join(' ')}`)]),
      );
      return modelsOf(trajectoryFromXyz(await parsed<any>(parseXyz(text))));
    },
  },
  'MOL V2000': {
    says: ['element', 'formal', 'bonds'],
    read: async ([rows]) => modelsOf(trajectoryFromMol(await parsed<any>(parseMol(v2000(rows))))),
  },
  'MOL V3000': {
    says: ['element', 'bonds'],
    ids: true,
    read: async ([rows]) => modelsOf(trajectoryFromMol(await parsed<any>(parseMol(v3000(rows))))),
  },
  'SDF V3000': {
    says: ['element', 'bonds'],
    ids: true,
    read: async ([rows]) => {
      const file = await parsed<any>(parseSdf(`${v3000(rows)}\n$$$$\n`));
      return modelsOf(trajectoryFromSdf(file.compounds[0]));
    },
  },
  MOL2: {
    says: ['element', 'charge', 'bonds'],
    ids: true,
    read: async ([rows]) => {
      const text = lines(
        ['@<TRIPOS>MOLECULE', 'T', `${rows.length} ${Bonds.length} 2`, 'SMALL', 'USER_CHARGES', '', '@<TRIPOS>ATOM'],
        rows.map(
          (r) => `${r.id} ${r.name} ${r.at.join(' ')} ${r.name[0]} ${r.mol} ${residue(r)} ${Values.charge(r.n)}`,
        ),
        '@<TRIPOS>BOND',
        bondLines(rows, (a, b, i) => `${i + 1} ${a.id} ${b.id} 1`),
      );
      return modelsOf(trajectoryFromMol2(await parsed<any>(parseMol2(text, 'T'))));
    },
  },
  'LAMMPS data': {
    says: ['element', 'charge', 'bonds'],
    ids: true,
    read: async ([rows]) => {
      const masses = { C: 12.011, O: 15.999, N: 14.007, S: 32.06, F: 18.998, P: 30.974 };
      const type = (r: Row) => Object.keys(masses).indexOf(r.name[0]) + 1;
      const text = lines(
        [
          'LAMMPS data',
          '',
          `${rows.length} atoms`,
          `${Bonds.length} bonds`,
          '6 atom types',
          '1 bond types',
          '',
          'Masses',
          '',
        ],
        Object.entries(masses).map(([e, m], i) => `${i + 1} ${m} # ${e}`),
        ['', 'Atoms # full', ''],
        rows.map((r) => `${r.id} ${r.mol} ${type(r)} ${Values.charge(r.n)} ${r.at.join(' ')}`),
        ['', 'Bonds', ''],
        bondLines(rows, (a, b, i) => `${i + 1} 1 ${a.id} ${b.id}`),
      );
      return modelsOf(trajectoryFromLammpsData(await parsed<any>(parseLammpsData(text))));
    },
  },
  'CIF core': {
    says: ['element', 'u11', 'bonds'],
    read: async ([rows]) => {
      const cell = ['a', 'b', 'c'].map((v) => `_cell_length_${v} 100`);
      const angles = ['alpha', 'beta', 'gamma'].map((v) => `_cell_angle_${v} 90`);
      const length = (a: Row, b: Row) => Math.hypot(...a.at.map((v, i) => v - b.at[i])).toFixed(3);
      const text = lines(
        ['data_T', ...cell, ...angles, "_symmetry_space_group_name_H-M 'P 1'"],
        ['loop_', ...['label', 'type_symbol', 'fract_x', 'fract_y', 'fract_z'].map((c) => `_atom_site_${c}`)],
        rows.map((r) => `${r.name} ${r.name[0]} ${r.at.map((v) => v / 100).join(' ')}`),
        ['loop_', ...['label', 'U_11', 'U_22', 'U_33', 'U_23', 'U_13', 'U_12'].map((c) => `_atom_site_aniso_${c}`)],
        [...rows].reverse().map((r) => `${r.name} ${Values.u11(r.n)} 0.2 0.3 0 0 0`),
        'loop_',
        ['atom_site_label_1', 'atom_site_label_2', 'distance'].map((c) => `_geom_bond_${c}`),
        bondLines(rows, (a, b) => `${a.name} ${b.name} ${length(a, b)}`),
        // to an atom the file does not have
        'N1 H9 1.0',
        'H9 O1 1.0',
      );
      const file = await parsed<any>(CIF.parseText(text));
      return modelsOf(trajectoryFromCifCore(file.blocks[0]));
    },
  },
  'PSF with coordinates': {
    says: ['element', 'bonds'],
    read: async ([rows]) => {
      const n = (v: number) => `${v}`.padStart(8);
      const text = lines(
        ['PSF', '', `${n(1)} !NTITLE`, ' REMARKS T', '', `${n(rows.length)} !NATOM`],
        rows.map(
          (r) =>
            `${n(r.id)} ${'AB'[r.mol - 1]}    1    ${residue(r)}  ${r.name.padEnd(4)} ${r.name.padEnd(4)}   0.000000       12.0110           0`,
        ),
        ['', `${n(Bonds.length)} !NBOND: bonds`],
        bondLines(rows, (a, b) => `${n(a.id)}${n(b.id)}`),
        '',
      );
      const topology = await topologyFromPsf(await parsed<any>(parsePsf(text))).run();
      const axis = (i: number) => Float32Array.from(rows, (r) => r.at[i]);
      const coordinates = Coordinates.create(
        [
          {
            elementCount: rows.length,
            time: Time(0, 'ps'),
            x: axis(0),
            y: axis(1),
            z: axis(2),
            xyzOrdering: { isIdentity: true },
          },
        ],
        Time(1, 'ps'),
        Time(0, 'ps'),
      );
      return modelsOf(Model.trajectoryFromTopologyAndCoordinates(topology, coordinates));
    },
  },
};

/** What the model says of each atom, by its number; an atom is told by its x. */
function readBack(model: Model, says: Format['says']) {
  const { x, B_iso_or_equiv } = model.atomicConformation;
  const { type_symbol, pdbx_formal_charge } = model.atomicHierarchy.atoms;
  const numbers = Array.from(x, (v) => Atoms.findIndex((a) => Math.abs(a.at[0] - v) < 0.01));
  const aniso = AtomSiteAnisotrop.Provider.get(model);
  const read: { [value in Value]: (i: number) => string | number | undefined } = {
    element: (i) => type_symbol.value(i),
    charge: (i) => AtomPartialCharge.Provider.get(model)?.data.value(i),
    formal: (i) => pdbx_formal_charge.value(i),
    b: (i) => B_iso_or_equiv.value(i),
    u11: (i) => aniso?.data.U.value(aniso.elementToAnsiotrop[i])[0],
    vx: (i) => Model.Velocities.get(model)?.vx[i],
  };
  const values = says.filter((v): v is Value => v !== 'bonds');
  const atoms: { [n: number]: (string | number | undefined)[] } = {};
  numbers.forEach((n, i) => {
    atoms[n] = values.map((v) => read[v](i)).map((v) => (typeof v === 'number' ? +v.toFixed(3) : v));
  });
  if (!says.includes('bonds')) return { atoms };

  // the list itself, where there is one: a bond to an atom that is not in the file may not show in the units
  const listed = IndexPairBonds.Provider.get(model)?.bonds.edgeCount;
  if (listed !== undefined) expect(listed, 'bonds listed').toBe(Bonds.length);

  const structure = Structure.ofModel(model);
  const bonds = new Set<string>();
  const add = (a: number, b: number) => bonds.add([numbers[a], numbers[b]].sort().join('-'));
  for (const u of structure.units as Unit.Atomic[])
    for (let i = 0; i < u.bonds.edgeCount * 2; i++) add(u.elements[u.bonds.a[i]], u.elements[u.bonds.b[i]]);
  for (const e of structure.interUnitBonds.edges)
    add(structure.unitMap.get(e.unitA).elements[e.indexA], structure.unitMap.get(e.unitB).elements[e.indexB]);
  return { atoms, bonds: [...bonds].sort() };
}

function expected(says: Format['says']) {
  const values = says.filter((v): v is Value => v !== 'bonds');
  const atoms = Object.fromEntries(Atoms.map((_, n) => [n, values.map((v) => Values[v](n))]));
  return says.includes('bonds') ? { atoms, bonds: Bonds.map((b) => b.join('-')) } : { atoms };
}

describe.each(Object.entries(Formats))('the atoms of a file: %s', (_, { read, says, ids, models }) => {
  const rowsOf = (order: number[], id = Ids['by row']): Row[] =>
    order.map((n, row) => ({ ...Atoms[n], n, id: id(n, row) }));

  it.each(ids ? Object.keys(Ids) : ['by row'])('have their own, with ids %s', async (id) => {
    for (const order of [Together, Mixed, MixedOtherwise]) {
      const [model] = await read([rowsOf(order, Ids[id])]);
      expect(readBack(model, says), `${order}`).toEqual(expected(says));
    }
  });

  it.runIf(models)('have their own in each model, of one order and of others', async () => {
    const all = await read(
      [Together, Together, Mixed, MixedOtherwise].map((order) => rowsOf(order, Ids['in another order'])),
    );
    expect(all.length).toBe(4);
    for (const [i, model] of all.entries()) expect(readBack(model, says), `model ${i + 1}`).toEqual(expected(says));
  });
});

describe('partial charges', () => {
  const rows = (order: number[]): Row[] => order.map((n) => ({ ...Atoms[n], n, id: n + 1 }));

  it('are of the model that coordinates move', async () => {
    const [, second] = await Formats.PDBQT.read([rows(Together), rows(Mixed)]);
    const frame = {
      elementCount: 6,
      time: Time(0, 'ps'),
      // by the rows of the second model
      x: Float32Array.from(Mixed, (n) => Atoms[n].at[0]),
      y: new Float32Array(6),
      z: new Float32Array(6),
      xyzOrdering: { isIdentity: true },
    };
    const coordinates = Coordinates.create([frame, frame], Time(1, 'ps'), Time(0, 'ps'));
    const frames = Model.trajectoryFromModelAndCoordinates(second, coordinates);
    for (let i = 0; i < 2; i++) {
      const model = frames.getFrameAtIndex(i) as Model;
      expect(readBack(model, ['charge'])).toEqual(expected(['charge']));
    }
  });

  it('are of each model, where the models have the same atoms', async () => {
    const second = rows(Together);
    const charge = (r: Row) => (second.includes(r) ? 0.9 : 0.1);
    const models = await pdb(
      [rows(Together), second],
      (r) => `    ${charge(r).toFixed(3).padStart(6)} ${r.name[0]} `,
      'pdbqt',
    );
    expect(models[1].atomicHierarchy).toBe(models[0].atomicHierarchy);
    const charges = () => models.map((m) => AtomPartialCharge.Provider.get(m)?.data.value(0).toFixed(1));
    expect(charges()).toEqual(['0.1', '0.9']);
    AtomPartialCharge.Provider.delete(models[1]);
    expect(charges()).toEqual(['0.1', undefined]);
  });
});

describe('the anisotropy of a PDB file', () => {
  it('is of each model, whose serials are the same', async () => {
    const line = (r: Row, u11: number) =>
      `${r.name[0].padStart(12)}\nANISOU${`${r.id}`.padStart(5)}  ${r.name.padEnd(3)} ${residue(r)} ${'AB'[r.mol - 1]}   1  ${[u11, 1, 1, 0, 0, 0].map((u) => `${u}`.padStart(7)).join('')}${r.name[0].padStart(8)}`;
    const rows = (order: number[]): Row[] => order.map((n) => ({ ...Atoms[n], n, id: n + 1 }));
    const second = rows(Mixed);
    const u11 = (n: number, model: number) => 1000 * n + 5000 * model;
    const models = await pdb([rows(Together), second], (r) => line(r, u11(r.n, second.includes(r) ? 1 : 0)));
    for (const [i, model] of models.entries())
      expect(readBack(model, ['u11']).atoms, `model ${i + 1}`).toEqual(
        Object.fromEntries(Atoms.map((_, n) => [n, [u11(n, i) / 10000]])),
      );
  });
});

describe('atomRowsById', () => {
  it('finds an atom by its id, whatever the ids are', () => {
    for (const ids of [[1, 2, 3], [7, 8, 9], [3, 1, 2], [10, 20, 35], [5]]) {
      const rowOf = atomRowsById(Column.ofIntArray(ids));
      expect(ids.map(rowOf)).toEqual(ids.map((_, i) => i));
      for (const id of [0, -1, 4, 6, 11, 36]) if (!ids.includes(id)) expect(rowOf(id), `${ids}: ${id}`).toBeUndefined();
    }
    expect(['N1', 'H9'].map(atomRowsById(Column.ofStringArray(['C1', 'N1'])))).toEqual([1, undefined]);
    expect(atomRowsById(Column.ofIntArray([]))(1)).toBeUndefined();
    // where an id repeats, the last one's
    expect(atomRowsById(Column.ofIntArray([4, 4, 2]))(4)).toBe(1);
  });
});

// a bond of the file to an atom it does not have, before one of an order and a key of its own
describe('a bond to an atom that is not in the file is dropped, the others keep what they have', () => {
  const listed = (model: Model) => {
    const { a, b, edgeProps, edgeCount } = IndexPairBonds.Provider.get(model)!.bonds;
    return Array.from({ length: edgeCount * 2 }, (_, i) => [a[i], b[i], edgeProps.order[i], edgeProps.key[i]])
      .filter(([x, y]) => x <= y)
      .map((edge) => edge.join(' '));
  };

  it('MOL V3000', async () => {
    const text = v3000(Together.map((n) => ({ ...Atoms[n], n, id: n + 1 })))
      .replace('M  V30 1 1 1 2', 'M  V30 1 1 9 1')
      .replace('M  V30 2 1 1 3', 'M  V30 2 2 1 3');
    const [model] = await modelsOf(trajectoryFromMol(await parsed<any>(parseMol(text))));
    expect(listed(model).map((edge) => edge.slice(0, 5))).toEqual(['0 2 2', '3 4 1', '3 5 1']);
  });

  it('LAMMPS data and MOL2', async () => {
    const lammps = lines(
      ['LAMMPS data', '', '3 atoms', '2 bonds', '1 atom types', '1 bond types', '', 'Masses', '', '1 12.011', ''],
      ['Atoms # full', '', '1 1 1 0 0 0 0', '2 1 1 0 1.5 0 0', '3 1 1 0 3 0 0', '', 'Bonds', '', '7 1 1 9', '8 1 2 3'],
    );
    const [data] = await modelsOf(trajectoryFromLammpsData(await parsed<any>(parseLammpsData(lammps))));
    expect(listed(data)).toEqual(['1 2 1 8']);

    const mol2 = lines(
      ['@<TRIPOS>MOLECULE', 'T', '3 2 1', 'SMALL', 'NO_CHARGES', '', '@<TRIPOS>ATOM'],
      ['1 C1 0 0 0 C.3 1 LIG 0', '2 C2 1.5 0 0 C.3 1 LIG 0', '3 C3 3 0 0 C.3 1 LIG 0'],
      ['@<TRIPOS>BOND', '7 1 9 1', '8 2 3 2'],
    );
    const [mol] = await modelsOf(trajectoryFromMol2(await parsed<any>(parseMol2(mol2, 'T'))));
    expect(listed(mol)).toEqual(['1 2 2 8']);
  });
});

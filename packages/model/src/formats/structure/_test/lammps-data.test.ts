/**
 * Copyright (c) 2026-2027 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author Himanshu Raj <himanshuraj6771@gmail.com>
 * @author Alexander Rose <alexander.rose@weirdbyte.de>
 */

import { describe, expect, it } from 'vitest';
import { parseLammpsData } from '@molstar/io/reader/lammps/data/parser';
import { parseLammpsTrajectory } from '@molstar/io/reader/lammps/traj/parser';
import { trajectoryFromLammpsData } from '@molstar/model/formats/structure/lammps-data';
import { coordinatesFromLammpsTrajectory } from '@molstar/model/formats/structure/lammps-trajectory';
import { Model } from '@molstar/model/model/structure/model';
import { Structure, type Unit } from '@molstar/model/model/structure/structure';
import { AtomPartialCharge } from '../property/partial-charge.js';

async function parse(data: string) {
  const result = await parseLammpsData(data).run();
  if (result.isError) throw new Error(result.message);
  return result.result;
}

describe('lammps data parser', () => {
  describe('atom_style variants', () => {
    it('parses atomic style (atomId, atomType, x, y, z)', async () => {
      const data = `LAMMPS data file

2 atoms
1 atom types

Atoms # atomic

1 1 0.0 0.0 0.0
2 1 1.5 0.0 0.0
`;
      const file = await parse(data);
      expect(file.atoms?.count).toBe(2);
      expect(file.atoms?.atomId.value(0)).toBe(1);
      expect(file.atoms?.atomType.value(1)).toBe(1);
    });

    it('parses full style (atomId, moleculeId, atomType, charge, x, y, z)', async () => {
      const data = `LAMMPS data file

1 atoms
1 atom types

Atoms # full

1 1 1 -0.5 0.0 0.0 0.0
`;
      const file = await parse(data);
      expect(file.atoms?.count).toBe(1);
      expect(file.atoms?.moleculeId?.value(0)).toBe(1);
      expect(file.atoms?.charge?.value(0)).toBe(-0.5);
    });

    it('parses bond style (atomId, moleculeId, atomType, x, y, z)', async () => {
      const data = `LAMMPS data file

1 atoms
1 atom types

Atoms # bond

1 1 1 0.0 0.0 0.0
`;
      const file = await parse(data);
      expect(file.atoms?.count).toBe(1);
      expect(file.atoms?.moleculeId?.value(0)).toBe(1);
    });

    it('parses molecular style (atomId, moleculeId, atomType, x, y, z)', async () => {
      const data = `LAMMPS data file

1 atoms
1 atom types

Atoms # molecular

1 2 1 0.0 0.0 0.0
`;
      const file = await parse(data);
      expect(file.atoms?.count).toBe(1);
      expect(file.atoms?.moleculeId?.value(0)).toBe(2);
    });

    it('defaults to full style when no style comment is present', async () => {
      const data = `LAMMPS data file

1 atoms
1 atom types

Atoms

1 1 1 0.0 0.0 0.0 0.0
`;
      const file = await parse(data);
      expect(file.atoms?.count).toBe(1);
    });
  });

  describe('Masses section', () => {
    it('parses element symbol from a trailing "# <symbol>" comment', async () => {
      const data = `LAMMPS data file

2 atoms
2 atom types

Masses

1 12.011  # C
2 1.008   # H

Atoms # atomic

1 1 0.0 0.0 0.0
2 2 1.0 0.0 0.0
`;
      const file = await parse(data);
      expect(file.masses?.count).toBe(2);
      expect(file.masses?.symbol.value(0)).toBe('C');
      expect(file.masses?.symbol.value(1)).toBe('H');
    });

    it('skips a whole-line "#" comment before the first data row', async () => {
      const data = `LAMMPS data file

3 atoms
3 atom types

Masses

# masses for each atom type
1 12.011 # C
2 1.008  # H
3 15.999 # O

Atoms # atomic

1 1 0.0 0.0 0.0
2 2 1.0 0.0 0.0
3 3 2.0 0.0 0.0
`;
      const file = await parse(data);
      expect(file.masses?.count).toBe(3);
      expect(file.masses?.atomType.value(0)).toBe(1);
      expect(file.masses?.mass.value(0)).toBe(12.011);
      expect(file.masses?.symbol.value(2)).toBe('O');
    });

    it('skips multiple consecutive comment/blank lines before data rows', async () => {
      const data = `LAMMPS data file

1 atoms
1 atom types

Masses

# first comment line
# second comment line

1 12.011 # C

Atoms # atomic

1 1 0.0 0.0 0.0
`;
      const file = await parse(data);
      expect(file.masses?.count).toBe(1);
      expect(file.masses?.atomType.value(0)).toBe(1);
      expect(file.masses?.symbol.value(0)).toBe('C');
    });

    it('handles a mass line with no trailing comment (empty symbol token, not a crash)', async () => {
      const data = `LAMMPS data file

1 atoms
1 atom types

Masses

1 12.011

Atoms # atomic

1 1 0.0 0.0 0.0
`;
      const file = await parse(data);
      expect(file.masses?.count).toBe(1);
      expect(file.masses?.mass.value(0)).toBe(12.011);
      expect(file.masses?.symbol.value(0)).toBe('');
    });

    it('leaves masses undefined when the section is absent', async () => {
      const data = `LAMMPS data file

1 atoms
1 atom types

Atoms # atomic

1 1 0.0 0.0 0.0
`;
      const file = await parse(data);
      expect(file.masses).toBeUndefined();
    });

    it('infers element symbol from mass when comment is absent', async () => {
      const data = `LAMMPS data file

1 atoms
1 atom types

Masses

1 12.011

Atoms # atomic

1 1 0 0 0
`;

      const file = await parse(data);

      expect(file.masses?.symbol.value(0)).toBe('');
    });

    it('returns empty symbol when mass cannot be matched', async () => {
      const data = `LAMMPS data file

1 atoms
1 atom types

Masses

1 999.999

Atoms # atomic

1 1 0 0 0
`;

      const file = await parse(data);

      expect(file.masses?.symbol.value(0)).toBe('');
    });

    it('infers element symbol from mass', async () => {
      const data = `LAMMPS data file

1 atoms
1 atom types

Masses

1 12 # Hello Mol* Community !!!

Atoms # atomic

1 1 0 0 0
`;
      const file = await parse(data);

      const traj = await trajectoryFromLammpsData(file).run();
      const model = traj.representative;

      expect(model.atomicHierarchy.atoms.type_symbol.value(0)).toBe('C');
    });
  });

  describe('box and header counts', () => {
    it('parses atom/atom-type/bond counts and the box from the header', async () => {
      const data = `LAMMPS data file

4 atoms
2 atom types
1 bonds

0.0 10.0 xlo xhi
0.0 10.0 ylo yhi
0.0 10.0 zlo zhi

Atoms # atomic

1 1 0.0 0.0 0.0
2 1 1.0 0.0 0.0
3 2 0.0 1.0 0.0
4 2 1.0 1.0 0.0

Bonds

1 1 1 2
`;
      const file = await parse(data);
      expect(file.atoms?.count).toBe(4);
      expect(file.bonds?.count).toBe(1);
      expect(file.box).toBeDefined();
      expect(file.box?.lower).toEqual([0.0, 0.0, 0.0]);
      expect(file.box?.length).toEqual([10.0, 10.0, 10.0]);
    });
  });
});

// LAMMPS writes the atoms of a data file as its processors have them; its dumps are read in id order
describe('the model of a data file whose atoms are not in id order', () => {
  /** `id molecule` of each row; x is the id, y and z two and three times it, the charge a tenth of it */
  async function model(rows: string[]): Promise<Model> {
    const atoms = rows.map((row) => `${row} 1 0.${row[0]} ${row[0]} ${2 * +row[0]} ${3 * +row[0]}`);
    const bonds = ['1 1 1 3', '2 1 3 5', '3 1 2 4'];
    const text = `LAMMPS data file\n\n${rows.length} atoms\n1 atom types\n3 bonds\n\nAtoms # full\n\n${atoms.join('\n')}\n\nBonds\n\n${bonds.join('\n')}\n`;
    return (await trajectoryFromLammpsData(await parse(text)).run()).representative;
  }
  const byId = (m: Model, values: ArrayLike<number>) =>
    Object.fromEntries(Array.from(values, (v, i) => [m.atomicConformation.atomId.value(i), +v.toFixed(3)]));
  const ids = (f: (id: number) => number) => Object.fromEntries([1, 2, 3, 4, 5].map((id) => [id, +f(id).toFixed(3)]));
  const InAnyOrder = ['5 1', '1 1', '2 2', '4 2', '3 1'];

  it('has their own positions, charges and bonds', async () => {
    const m = await model(InAnyOrder);
    expect(byId(m, m.atomicConformation.x)).toEqual(ids((id) => id));
    expect(byId(m, m.atomicConformation.y)).toEqual(ids((id) => 2 * id));
    expect(byId(m, m.atomicConformation.z)).toEqual(ids((id) => 3 * id));
    const { chainAtomSegments, chains } = m.atomicHierarchy;
    const molecules = Array.from(chainAtomSegments.index, (c) => +chains.label_asym_id.value(c));
    expect(byId(m, molecules)).toEqual(ids((id) => (id % 2 ? 1 : 2)));
    expect(byId(m, AtomPartialCharge.Provider.get(m)!.data.toArray())).toEqual(ids((id) => id / 10));
    const bonds: string[] = [];
    for (const u of Structure.ofModel(m).units as Unit.Atomic[]) {
      const idOf = (i: number) => m.atomicConformation.atomId.value(u.elements[i]);
      for (let i = 0; i < u.bonds.edgeCount * 2; i++) {
        const [a, b] = [idOf(u.bonds.a[i]), idOf(u.bonds.b[i])];
        if (a < b) bonds.push(`${a}-${b}`);
      }
    }
    expect(bonds.sort()).toEqual(['1-3', '2-4', '3-5']);
  });

  it('is moved by a dump, whatever order that has', async () => {
    const m = await model(InAnyOrder);
    const frame = (step: number, order: number[]) =>
      `ITEM: TIMESTEP\n${step}\nITEM: NUMBER OF ATOMS\n5\nITEM: BOX BOUNDS pp pp pp\n0 900\n0 900\n0 900\nITEM: ATOMS id type x y z\n${order.map((id) => `${id} 1 ${id * 10 + step} 0 0`).join('\n')}\n`;
    const dump = await parseLammpsTrajectory(frame(0, [1, 2, 3, 4, 5]) + frame(1, [4, 1, 5, 3, 2])).run();
    if (dump.isError) throw new Error(dump.message);
    const coordinates = await coordinatesFromLammpsTrajectory(dump.result).run();
    const moved = Model.trajectoryFromModelAndCoordinates(m, coordinates);
    for (const i of [0, 1]) {
      const { x } = (moved.getFrameAtIndex(i) as Model).atomicConformation;
      expect(byId(m, x)).toEqual(ids((id) => id * 10 + i));
    }
  });

  it('keeps the file’s order where ids repeat', async () => {
    const m = await model(['5 1', '2 1', '2 1']);
    expect([...m.atomicConformation.x]).toEqual([5, 2, 2]);
  });
});

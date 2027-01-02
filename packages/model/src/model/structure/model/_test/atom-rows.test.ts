/**
 * Copyright (c) 2027 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author Alexander Rose <alexander.rose@weirdbyte.de>
 */

import { describe, expect, it } from 'vitest';
import { Column } from '@molstar/core/data/db';
import { SymmetryOperator } from '@molstar/core/math/geometry';
import { Mat4, Vec3 } from '@molstar/core/math/linear-algebra';
import { CIF } from '@molstar/io/reader/cif';
import { IndexPairBonds } from '../../../../formats/structure/property/bonds/index-pair.js';
import { trajectoryFromMmCIF } from '../../../../formats/structure/mmcif.js';
import { Cell } from '@molstar/core/math/geometry/spacegroup/cell';
import { Coordinates, type Frame, Time } from '../../coordinates.js';
import { Structure } from '../../structure.js';
import type { Unit } from '../../structure/unit.js';
import { Model } from '../model.js';
import { ModelPeriodicity } from '../periodic.js';

// Atoms by their rows in the file (model.md §2): a file of models whose atoms differ, the last two not in the model's
// order, so an atom's row in the file, its row in its model and its place in the model are three numbers. Neither order
// is its own inverse: one taken for the other shows.

/** `chain residue atom` of each row; a residue's atoms 1.4 Å apart, the chains beside each other */
const Files = [
  ['A 1 N', 'A 1 CA', 'A 1 C'],
  ['A 1 N', 'A 1 CA', 'B 1 N', 'B 1 CA'],
  ['A 1 N', 'B 1 N', 'A 1 CA', 'B 1 CA', 'A 1 C'],
  ['B 1 N', 'B 1 CA', 'A 2 N', 'A 1 N', 'A 1 CA'],
];
/** By rows of the model: inside chains, and between them */
const Bonds: [number, number][][] = [
  [[1, 2]],
  [
    [0, 1],
    [1, 3],
  ],
  [
    [0, 2],
    [2, 4],
    [0, 1],
  ],
  [
    [0, 1],
    [3, 4],
    [1, 2],
  ],
];

async function models({ bonds = false, files = Files } = {}): Promise<Model[]> {
  const lines = [
    'data_T',
    'loop_',
    ...'group_PDB id type_symbol label_atom_id label_alt_id label_comp_id label_asym_id label_entity_id label_seq_id Cartn_x Cartn_y Cartn_z occupancy B_iso_or_equiv auth_seq_id auth_asym_id pdbx_PDB_model_num'
      .split(' ')
      .map((c) => `_atom_site.${c}`),
  ];
  const pairs: string[] = [];
  let id = 1;
  files.forEach((rows, m) => {
    for (const [a, b] of bonds ? Bonds[m] : []) pairs.push(`${id + a} ${id + b} sing covale`);
    for (const row of rows) {
      const [chain, seq, atom] = row.split(' ');
      const x = ['N', 'CA', 'C'].indexOf(atom) * 1.4 + (+seq - 1) * 4;
      const y = chain === 'A' ? 0 : 1.5;
      lines.push(`ATOM ${id++} ${atom[0]} ${atom} . ALA ${chain} 1 ${seq} ${x} ${y} 0 1 10 ${seq} ${chain} ${m + 1}`);
    }
  });
  if (bonds) {
    lines.push('#', 'loop_');
    for (const c of ['atom_id_1', 'atom_id_2', 'value_order', 'type_id']) lines.push(`_molstar_bond_site.${c}`);
    lines.push(...pairs);
  }
  const parsed = await CIF.parseText(`${lines.join('\n')}\n`).run();
  if (parsed.isError) throw new Error(parsed.message);
  const trajectory = await trajectoryFromMmCIF(parsed.result.blocks[0], parsed.result).run();
  return files.map((_, i) => trajectory.getFrameAtIndex(i) as Model);
}

/** `chain residue atom` of each atom of the model */
function namesOf({ atomicHierarchy: h }: Model): string[] {
  return Array.from({ length: h.atoms._rowCount }, (_, i) => {
    const [r, c] = [h.residueAtomSegments.index[i], h.chainAtomSegments.index[i]];
    return `${h.chains.label_asym_id.value(c)} ${h.residues.label_seq_id.value(r)} ${h.atoms.label_atom_id.value(i)}`;
  });
}

/** What each atom has, by its name */
const byName = (m: Model, values: ArrayLike<number>) => Object.fromEntries(namesOf(m).map((n, i) => [n, values[i]]));
/** The same as the file has it: a row's value is ten times its number, and `add` */
const ofRows = (file: string[], add = 0) => Object.fromEntries(file.map((n, row) => [n, row * 10 + add]));

const rowsOf = (n: number, add = 0) => Float32Array.from({ length: n }, (_, i) => i * 10 + add);
function coordinates(n: number, more: Partial<Frame> = {}): Coordinates {
  const frame = { elementCount: n, time: Time(0, 'step'), x: rowsOf(n), y: rowsOf(n, 1), z: rowsOf(n, 2) };
  return Coordinates.create(
    [{ ...frame, xyzOrdering: { isIdentity: true }, ...more }],
    Time(1, 'step'),
    Time(0, 'step'),
  );
}
const Right = Vec3.create(Math.PI / 2, Math.PI / 2, Math.PI / 2);
const frameOf = (m: Model, c: Coordinates) => Model.trajectoryFromModelAndCoordinates(m, c).getFrameAtIndex(0) as Model;

/** A structure's bonds by the names of their atoms, those of a copy with its operator's key */
function bondsOf(m: Model, s = Structure.ofModel(m)): string[] {
  const names = namesOf(m);
  const out = new Set<string>();
  const name = (u: Unit, i: number) => {
    const { key } = u.conformation.operator;
    return `${names[u.elements[i]]}${key < 0 ? '' : ` #${key}`}`;
  };
  for (const u of s.units as Unit.Atomic[])
    for (let i = 0; i < u.bonds.edgeCount * 2; i++)
      out.add([name(u, u.bonds.a[i]), name(u, u.bonds.b[i])].sort().join(' - '));
  for (const e of s.interUnitBonds.edges)
    out.add([name(s.unitMap.get(e.unitA), e.indexA), name(s.unitMap.get(e.unitB), e.indexB)].sort().join(' - '));
  return [...out].sort();
}

describe('the models of a file whose atoms differ', () => {
  it('number their atoms by the file, and by themselves', async () => {
    const ms = await models();
    expect(ms.map((m) => [...m.atomicHierarchy.atomSourceIndex.toArray()])).toEqual([
      [0, 1, 2],
      [3, 4, 5, 6],
      [7, 9, 11, 8, 10],
      [12, 13, 15, 16, 14],
    ]);
    expect(ms.map((m) => [...Array.from(Model.getAtomRows(m).rows)])).toEqual([
      [0, 1, 2],
      [0, 1, 2, 3],
      [0, 2, 4, 1, 3],
      [0, 1, 3, 4, 2],
    ]);
    expect(ms.map((m) => Model.getAtomRows(m).isIdentity)).toEqual([true, true, false, false]);
    for (const m of ms) {
      const { rows } = Model.getAtomRows(m);
      const { invertedIndex, isIdentity } = Model.getInvertedAtomSourceIndex(m);
      expect(Array.from(rows, (row) => invertedIndex[row])).toEqual(Array.from(rows, (_, i) => i));
      expect(isIdentity).toBe(Model.getAtomRows(m).isIdentity);
    }
  });

  for (const [i, file] of Files.entries()) {
    it(`are moved by the frames of coordinates: model ${i + 1}`, async () => {
      const m = (await models())[i];
      const n = file.length;
      const velocities = { vx: rowsOf(n, 3), vy: rowsOf(n, 4), vz: rowsOf(n, 5) };
      const frame = frameOf(m, coordinates(n, { velocities }));
      const { x, y, z } = frame.atomicConformation;
      expect([x, y, z].map((v) => byName(m, v))).toEqual([0, 1, 2].map((add) => ofRows(file, add)));
      const { vx, vy, vz } = Model.Velocities.get(frame)!;
      expect([vx, vy, vz].map((v) => byName(m, v))).toEqual([3, 4, 5].map((add) => ofRows(file, add)));
    });

    it(`have the bonds the file lists: model ${i + 1}`, async () => {
      const m = (await models({ bonds: true }))[i];
      const expected = Bonds[i].map(([a, b]) => [file[a], file[b]].sort().join(' - ')).sort();
      expect(bondsOf(m)).toEqual(expected);
    });
  }

  it('one file of coordinates moves models of different orders, in any sequence', async () => {
    const [, , c, d] = await models();
    for (const order of [
      [c, d, c],
      [d, c, d],
    ]) {
      const moved = coordinates(5);
      for (const m of order) {
        expect(byName(m, frameOf(m, moved).atomicConformation.x)).toEqual(ofRows(Files[m === c ? 2 : 3]));
      }
    }
  });

  it('by the unwrapped coordinates a frame has, too', async () => {
    const m = (await models())[3];
    const unwrapped = { x: rowsOf(5, 6), y: rowsOf(5, 7), z: rowsOf(5, 8), xyzOrdering: { isIdentity: true } };
    const frame = frameOf(m, coordinates(5, { cell: Cell.create(Vec3.create(99, 99, 99), Right), unwrapped }));
    const { x, y, z } = Model.UnwrappedConformation.get(frame)!;
    expect([x, y, z].map((v) => byName(m, v))).toEqual([6, 7, 8].map((add) => ofRows(Files[3], add)));
    expect(byName(m, frame.atomicConformation.x)).toEqual(ofRows(Files[3]));
  });

  it('share a hierarchy where their atoms are in one order, not where the file has another for one', async () => {
    const files = [Files[1], Files[1], ['A 1 N', 'B 1 N', 'A 1 CA', 'B 1 CA']];
    const [a, b, c] = await models({ files });
    expect(namesOf(c)).toEqual(namesOf(a));
    expect([b, c].map((m) => m.atomicHierarchy === a.atomicHierarchy)).toEqual([true, false]);
    for (const [i, m] of [a, b, c].entries()) {
      expect(byName(m, frameOf(m, coordinates(4)).atomicConformation.x)).toEqual(ofRows(files[i]));
    }
  });

  it('have the bonds listed for each copy of them', async () => {
    // a bond in a chain and one between two; the first's rows are, as places in the model, each in the other chain
    const cases: [number, [number, number], [number, number]][] = [
      [2, [2, 4], [1, 4]],
      [3, [3, 4], [1, 2]],
    ];
    for (const [i, inside, between] of cases) {
      const m = (await models())[i];
      const file = Files[i];
      // in copy 1, in copy 2, and from one to the other
      const bonds = [
        [...inside, 1, 1],
        [...between, 1, 1],
        [...inside, 2, 2],
        [...between, 1, 2],
      ];
      const column = (k: number) => Column.ofIntArray(bonds.map((b) => b[k]));
      const pairs = { indexA: column(0), indexB: column(1), operatorA: column(2), operatorB: column(3) };
      IndexPairBonds.Provider.set(m, IndexPairBonds.fromData({ pairs, count: file.length }));
      const copies = Structure.Builder();
      for (const key of [1, 2]) {
        const moved = Mat4.fromTranslation(Mat4(), Vec3.create(0, 0, key));
        const operator = SymmetryOperator.create(`${key}`, moved, { key });
        for (const u of Structure.ofModel(m).units) copies.addUnit(u.kind, m, operator, u.elements, u.traits);
      }
      const expected = bonds.map(([a, b, p, q]) => [`${file[a]} #${p}`, `${file[b]} #${q}`].sort().join(' - '));
      expect(bondsOf(m, copies.getStructure())).toEqual(expected.sort());
    }
  });

  it('are made whole by the bonds listed, of atoms by rows too', async () => {
    const m = (await models())[2];
    const pairs = Bonds[2].slice(0, 2);
    IndexPairBonds.Provider.set(
      m,
      IndexPairBonds.fromData({
        pairs: { indexA: Column.ofIntArray(pairs.map((p) => p[0])), indexB: Column.ofIntArray(pairs.map((p) => p[1])) },
        count: 5,
      }),
    );
    const names = namesOf(m);
    const { parent, order } = ModelPeriodicity.getPlan(m);
    const linked = Array.from(parent, (p, i) => (p < 0 ? '' : [names[i], names[p]].sort().join(' - '))).filter(Boolean);
    expect(linked.sort()).toEqual(['A 1 C - A 1 CA', 'A 1 CA - A 1 N']);
    // a parent is placed before the atoms placed by it
    const at = Array.from(order);
    expect([...at].sort()).toEqual([0, 1, 2, 3, 4]);
    parent.forEach((p, i) => p < 0 || expect(at.indexOf(p)).toBeLessThan(at.indexOf(i)));
  });
});

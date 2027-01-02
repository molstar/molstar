/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 * @author 0G-Bhqc <3472741086@qq.com>
 */

import fs from 'node:fs';
import path from 'node:path';
import { describe, expect, it, vi } from 'vitest';
import { CIF } from '@molstar/io/reader/cif';
import { trajectoryFromMmCIF } from '@molstar/model/formats/structure/mmcif';
import { StructConn } from '@molstar/model/formats/structure/property/bonds/struct_conn';
import { Structure, Unit } from '@molstar/model/model/structure';
import { InterUnitGraph } from '@molstar/core/math/graph/inter-unit-graph';
import { BondType, MoleculeType } from '../../../../model/types.js';
import { computeInterUnitBonds } from '../inter-compute.js';
import { getElementThreshold, getPairingThreshold, MaxPairingThreshold } from '../common.js';

const examples = path.resolve(import.meta.dirname, '../../../../../../../../../data/examples');

async function load1tup() {
  const parsed = await CIF.parseBinary(new Uint8Array(fs.readFileSync(path.join(examples, '1tup.bcif')))).run();
  if (parsed.isError) throw new Error(parsed.message);
  return (await trajectoryFromMmCIF(parsed.result.blocks[0], parsed.result).run()).representative;
}

describe('inter-unit distance bonds', () => {
  it('MaxPairingThreshold is the largest pairing threshold of any element pair (perf-audit-2 05/P16)', () => {
    let max = 0;
    for (let i = -1; i < 130; i++) {
      for (let j = -1; j < 130; j++) {
        max = Math.max(max, getPairingThreshold(i, j, getElementThreshold(i), getElementThreshold(j)));
      }
    }
    expect(MaxPairingThreshold).toBe(max);
    expect(MaxPairingThreshold).toBeLessThan(4);
  });

  it('are searched at the largest pairing threshold, not the 4 Å candidate radius', async () => {
    const model = await load1tup();
    const structure = Structure.ofModel(model);
    const radii: number[] = [];
    const spies = structure.units.map((u) => {
      const find = u.lookup3d.find.bind(u.lookup3d);
      return vi.spyOn(u.lookup3d, 'find').mockImplementation((x, y, z, r) => (radii.push(r), find(x, y, z, r)));
    });
    const bonds = computeInterUnitBonds(structure);
    for (const s of spies) s.mockRestore();
    expect(bonds.edgeCount).toBeGreaterThan(0);
    expect(radii.filter((r) => r === 4).length).toBe(0);
    expect(radii.filter((r) => r === MaxPairingThreshold).length).toBeGreaterThan(0);
  });
});

// Water and ion units pair with another unit only through a common struct_conn record (1tup: Zn, metalc); a unit's
// partners are read once, not per pair and computation (perf-audit-2 05/P17).
describe('inter-unit bonds of ion units', () => {
  it('read the struct_conn rows of a unit once; the bonds are the same', async () => {
    const model = await load1tup();
    const structure = Structure.ofModel(model);
    const isIon = (u: Unit) =>
      Unit.isAtomic(u) &&
      model.atomicHierarchy.derived.residue.moleculeType[u.residueIndex[u.elements[0]]] === MoleculeType.Ion;
    const ions = structure.units.filter(isIon);
    expect(ions.length).toBeGreaterThan(0);

    const structConn = StructConn.Provider.get(model)!;
    const get = vi.spyOn(structConn.byAtomIndex, 'get');
    const a = computeInterUnitBonds(structure);
    const firstReads = get.mock.calls.length;
    expect(firstReads).toBeGreaterThan(0);

    // the second computation reads only the rows of the atoms that get bonds
    const b = computeInterUnitBonds(structure);
    const secondReads = get.mock.calls.length - firstReads;
    get.mockRestore();
    expect(secondReads).toBeLessThan(firstReads);

    expect(b.edgeCount).toBe(a.edgeCount);
    // every Zn is bonded through its metalc records
    for (const u of ions) expect(a.getConnectedUnits(u.id).length).toBeGreaterThan(0);
  });
});

// A child made of whole parent units (a component of chain units) shares the parent's unit-pair lists between its units
// instead of rebuilding every edge (perf-audit-2 05/P20).
describe('inter-unit bonds of a child of whole units', () => {
  it('are the parent bonds between its units, without a rebuild', async () => {
    const parent = Structure.ofModel(await load1tup());
    const bonds = parent.interUnitBonds;
    // the Zn ions and the units bonded to them, and one unit without bonds
    const zn = parent.units.filter((u) => bonds.getConnectedUnits(u.id).length > 0);
    const lone = parent.units.find((u) => bonds.getConnectedUnits(u.id).length === 0)!;
    const units = [...zn.slice(0, zn.length - 1), lone].sort((a, b) => a.id - b.id);
    expect(units.length).toBeGreaterThan(2);
    const child = Structure.create(units, { parent });

    const add = vi.spyOn(InterUnitGraph.Builder.prototype, 'add');
    const childBonds = child.interUnitBonds;
    const adds = add.mock.calls.length;
    add.mockRestore();
    expect(adds).toBe(0);

    const ids = new Set(units.map((u) => u.id));
    const key = (e: { unitA: number; unitB: number; indexA: number; indexB: number }) =>
      `${e.unitA}:${e.indexA}-${e.unitB}:${e.indexB}`;
    const expected = bonds.edges.filter((e) => ids.has(e.unitA) && ids.has(e.unitB)).map(key);
    expect(expected.length).toBeGreaterThan(0);
    expect(expected.length).toBeLessThan(bonds.edgeCount);
    expect(childBonds.edges.map(key).sort()).toEqual(expected.sort());
    expect(childBonds.edgeCount).toBe(expected.length);
    for (const e of childBonds.edges) {
      expect(childBonds.getEdgeIndex(e.indexA, e.unitA, e.indexB, e.unitB)).toBeGreaterThanOrEqual(0);
    }
  });
});

async function loadMmCif(cif: string) {
  const parsed = await CIF.parseText(cif).run();
  if (parsed.isError) throw new Error(parsed.message);
  return Structure.ofModel((await trajectoryFromMmCIF(parsed.result.blocks[0], parsed.result).run()).representative);
}

const ATOM_SITE_HEADER = `loop_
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
_atom_site.auth_comp_id
_atom_site.auth_asym_id
_atom_site.auth_atom_id
_atom_site.pdbx_PDB_model_num`;

function mmcifWithAtoms(atoms: string[], extra = '') {
  return `data_T
${ATOM_SITE_HEADER}
${atoms.join('\n')}
${extra}
`;
}

describe('inter-unit steric clash suppression', () => {
  it('suppresses spurious bonds on clashing altloc conformer while preserving non-clashing conformer (1AKE-style)', async () => {
    // Peripheral covalent-window pairs (%B: NH2-O2D 1.46 A, NH1-PD 1.70 A) appear before
    // the clashing pair (%B: NH1-O1D 0.52 A) to verify clash propagation is order-independent.
    // Conformer %A forms a valid 1.80 A S-C link and has no clash.
    const structure = await loadMmCif(
      mmcifWithAtoms([
        'ATOM 1 N NH2 B ARG A 1 1 0.000 0.000 0.000 0.50 10.0 167 ARG A NH2 1',
        'ATOM 2 N NH1 B ARG A 1 1 4.000 0.000 0.000 0.50 10.0 167 ARG A NH1 1',
        'ATOM 3 S SG A ARG A 1 1 10.000 0.000 0.000 0.50 10.0 167 ARG A SG 1',
        'HETATM 4 O O2D B AP5 C 2 . 1.460 0.000 0.000 0.50 10.0 215 AP5 A O2D 1',
        'HETATM 5 P PD B AP5 C 2 . 4.000 1.700 0.000 0.50 10.0 215 AP5 A PD 1',
        'HETATM 6 O O1D B AP5 C 2 . 4.520 0.000 0.000 0.50 10.0 215 AP5 A O1D 1',
        'HETATM 7 C C1 A AP5 C 2 . 11.800 0.000 0.000 0.50 10.0 215 AP5 A C1 1',
      ]),
    );

    const bonds = computeInterUnitBonds(structure);
    // Only the non-clashing %A-%A bond remains (2 directed edges = 1 undirected bond).
    expect(bonds.edgeCount).toBe(2);
    const e = bonds.edges[0];
    const uA = structure.unitMap.get(e.unitA) as Unit.Atomic;
    const uB = structure.unitMap.get(e.unitB) as Unit.Atomic;
    expect(uA.model.atomicHierarchy.atoms.label_alt_id.value(uA.elements[e.indexA])).toBe('A');
    expect(uB.model.atomicHierarchy.atoms.label_alt_id.value(uB.elements[e.indexB])).toBe('A');
  });

  it('preserves genuine distance-inferred covalent bond without struct_conn (7ORE-style)', async () => {
    // CYS117%A SG - 0EI%A C32 at 1.836 A (no struct_conn), plus incompatible 0EI%B
    // overlapping CYS117%A coordinates (incompatible altlocs must not trigger a clash).
    const structure = await loadMmCif(
      mmcifWithAtoms([
        'ATOM 1 C C . CYS A 1 117 0.000 0.000 0.000 1.00 10.0 154 CYS A C 1',
        'ATOM 2 S SG A CYS A 1 117 2.500 0.000 0.000 0.50 10.0 154 CYS A SG 1',
        'ATOM 3 S SG B CYS A 1 117 2.500 3.000 0.000 0.50 10.0 154 CYS A SG 1',
        'HETATM 4 C C32 A 0EI B 2 . 4.336 0.000 0.000 0.50 10.0 501 0EI A C32 1',
        'HETATM 5 C C31 A 0EI B 2 . 5.800 0.000 0.000 0.50 10.0 501 0EI A C31 1',
        'HETATM 6 C C32 B 0EI C 2 . 2.600 0.000 0.000 0.30 10.0 501 0EI A C32 1',
      ]),
    );

    const bonds = computeInterUnitBonds(structure);
    expect(bonds.edgeCount).toBe(2);
    expect(bonds.edges[0].props.flag).toBe(BondType.Flag.Covalent | BondType.Flag.Computed);
  });

  it('keeps authoritative struct_conn and IndexPairBonds on overlapping chains but suppresses computed bonds (1HTG-style)', async () => {
    // Two overlapping G37 copies in chains C and D without label_alt_id:
    // C1-C1 at 0.45 A (clash) and C2-C2 at 1.48 A (covalent distance window).
    const atoms = [
      'HETATM 1 C C1 . G37 C 1 . 0.000 0.000 0.000 0.50 10.0 300 G37 C C1 1',
      'HETATM 2 C C2 . G37 C 1 . 3.000 0.000 0.000 0.50 10.0 300 G37 C C2 1',
      'HETATM 3 C C1 . G37 D 1 . 0.450 0.000 0.000 0.50 10.0 600 G37 D C1 1',
      'HETATM 4 C C2 . G37 D 1 . 4.480 0.000 0.000 0.50 10.0 600 G37 D C2 1',
    ];
    const structConnBlock = `loop_
_struct_conn.id
_struct_conn.conn_type_id
_struct_conn.ptnr1_label_asym_id
_struct_conn.ptnr1_label_comp_id
_struct_conn.ptnr1_label_seq_id
_struct_conn.ptnr1_label_atom_id
_struct_conn.ptnr1_auth_seq_id
_struct_conn.ptnr1_symmetry
_struct_conn.ptnr2_label_asym_id
_struct_conn.ptnr2_label_comp_id
_struct_conn.ptnr2_label_seq_id
_struct_conn.ptnr2_label_atom_id
_struct_conn.ptnr2_auth_seq_id
_struct_conn.ptnr2_symmetry
_struct_conn.pdbx_dist_value
_struct_conn.pdbx_value_order
covale1 covale C G37 . C2 300 1_555 D G37 . C2 600 1_555 1.48 sing`;
    const indexPairsBlock = `loop_
_molstar_bond_site.atom_id_1
_molstar_bond_site.atom_id_2
_molstar_bond_site.value_order
_molstar_bond_site.type_id
2 4 sing covale`;

    const withStructConn = await loadMmCif(mmcifWithAtoms(atoms, structConnBlock));
    const scBonds = computeInterUnitBonds(withStructConn);
    expect(scBonds.edgeCount).toBe(2);
    expect((scBonds.edges[0].props.flag & BondType.Flag.Computed) === 0).toBe(true);

    const withoutStructConn = await loadMmCif(mmcifWithAtoms(atoms));
    expect(computeInterUnitBonds(withoutStructConn).edgeCount).toBe(0);
    expect(computeInterUnitBonds(withoutStructConn, { forceCompute: true }).edgeCount).toBe(0);

    const withIndexPairs = await loadMmCif(mmcifWithAtoms(atoms, indexPairsBlock));
    expect(computeInterUnitBonds(withIndexPairs).edgeCount).toBe(2);
    expect(computeInterUnitBonds(withIndexPairs, { forceCompute: true }).edgeCount).toBe(0);
  });

  it('suppresses peripheral bonds when heavy atoms overlap at exact dist === 0', async () => {
    const structure = await loadMmCif(
      mmcifWithAtoms([
        'HETATM 1 C C1 . LIG C 1 . 0.000 0.000 0.000 1.00 10.0 1 LIG C C1 1',
        'HETATM 2 C C2 . LIG C 1 . 3.000 0.000 0.000 1.00 10.0 1 LIG C C2 1',
        'HETATM 3 C C1 . LIG D 1 . 0.000 0.000 0.000 1.00 10.0 2 LIG D C1 1',
        'HETATM 4 C C2 . LIG D 1 . 4.500 0.000 0.000 1.00 10.0 2 LIG D C2 1',
      ]),
    );

    expect(computeInterUnitBonds(structure).edgeCount).toBe(0);
  });

  it('propagates a shared (empty altloc) heavy-atom clash to altloc conformers of the same residue pair', async () => {
    const structure = await loadMmCif(
      mmcifWithAtoms([
        'ATOM 1 N N . CYS A 1 1 0.000 0.000 0.000 1.00 10.0 10 CYS A N 1',
        'ATOM 2 C C . CYS A 1 1 1.400 0.000 0.000 1.00 10.0 10 CYS A C 1',
        'ATOM 3 S SG A CYS A 1 1 4.000 0.000 0.000 0.50 10.0 10 CYS A SG 1',
        'HETATM 4 C C1 . LIG B 2 . 0.400 0.000 0.000 1.00 10.0 200 LIG B C1 1',
        'HETATM 5 C C2 A LIG B 2 . 5.800 0.000 0.000 0.50 10.0 200 LIG B C2 1',
      ]),
    );

    expect(structure.isCoarseGrained).toBe(false);
    expect(computeInterUnitBonds(structure).edgeCount).toBe(0);
  });
});

/**
 * Copyright (c) 2019-2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author Alexander Rose <alexander.rose@weirdbyte.de>
 * @author Ryan DiRisio <rjdiris@gmail.com>
 * @author Paul Pillot <paul.pillot@tandemai.com>
 * @author David Sehnal <david.sehnal@gmail.com>
 * @author LucaCardoni <80883026+LucaCardoni@users.noreply.github.com>
 * @author 0G-Bhqc <3472741086@qq.com>
 */

import { describe, expect, it, vi } from 'vitest';
import { TokenBuilder, Tokenizer } from '@molstar/io/reader/common/text/tokenizer';
import { guessElementSymbolTokens } from '../util.js';
import { pdbToMmCif } from '../pdb/to-cif.js';
import { getPdbxUnobsOrZeroOccResidues } from '../pdb/entity.js';
import { PdbFile } from '@molstar/io/reader/pdb/schema';
import { trajectoryFromPDB } from '../pdb.js';
import { ModelSecondaryStructure } from '../property/secondary-structure.js';
import { SecondaryStructureType } from '@molstar/model/model/structure/model/types';
import { ModelSymmetry } from '../property/symmetry.js';
import { Task } from '@molstar/core/task';

/** Helper: build a PdbFile from a raw PDB string. */
function makePdb(pdbText: string): PdbFile {
  const lines = Tokenizer.readAllLines(pdbText);
  return { lines, variant: 'pdb' };
}

const records = [
  ['ATOM     19 HD23 LEU A   1     151.940 143.340 155.670  0.00  0.00', 'H'],
  ['ATOM     38  CA  SER A   3     146.430 138.150 162.270  0.00  0.00', 'C'],
  ['ATOM     38 NA   SER A   3     146.430 138.150 162.270  0.00  0.00', 'NA'],
  ['ATOM     38  NAA SER A   3     146.430 138.150 162.270  0.00  0.00', 'N'],
];

describe('PDB to-cif', () => {
  it('guess-element-symbol', () => {
    for (let i = 0, il = records.length; i < il; ++i) {
      const [data, element] = records[i];
      const tokens = TokenBuilder.create(data, 2);
      guessElementSymbolTokens(tokens, data, 12, 16);
      expect(data.substring(tokens.indices[0], tokens.indices[1])).toBe(element);
    }
  });
});

describe('PDB SEQRES-to-label_seq_id alignment', () => {
  it('assigns label_seq_id using SEQRES alignment for a complete chain', async () => {
    // SEQRES declares ALA GLY VAL; ATOM records observe ALA GLY VAL at auth_seq_id 1-3.
    // All residues match, so label_seq_id should be 1, 2, 3.
    const pdb = makePdb(
      [
        'SEQRES   1 A    3  ALA GLY VAL                                               ',
        'ATOM      1  CA  ALA A   1       1.000   2.000   3.000  1.00  0.00           C  ',
        'ATOM      2  CA  GLY A   2       4.000   5.000   6.000  1.00  0.00           C  ',
        'ATOM      3  CA  VAL A   3       7.000   8.000   9.000  1.00  0.00           C  ',
        'END                                                                             ',
      ].join('\n'),
    );

    const cif = await pdbToMmCif(pdb);
    const atomSite = cif.categories['atom_site'];
    const labelSeqId = atomSite.getField('label_seq_id')!;

    expect(labelSeqId.int(0)).toBe(1);
    expect(labelSeqId.int(1)).toBe(2);
    expect(labelSeqId.int(2)).toBe(3);
  });

  it('offsets label_seq_id when leading SEQRES residues are missing from ATOM', async () => {
    // SEQRES: MET ALA GLY VAL (4 residues)
    // ATOM: only ALA GLY VAL at auth_seq_id 2-4.
    // MET is unobserved, so ALA aligns to SEQRES position 2, GLY→3, VAL→4.
    const pdb = makePdb(
      [
        'SEQRES   1 A    4  MET ALA GLY VAL                                           ',
        'ATOM      1  CA  ALA A   2       1.000   2.000   3.000  1.00  0.00           C  ',
        'ATOM      2  CA  GLY A   3       4.000   5.000   6.000  1.00  0.00           C  ',
        'ATOM      3  CA  VAL A   4       7.000   8.000   9.000  1.00  0.00           C  ',
        'END                                                                             ',
      ].join('\n'),
    );

    const cif = await pdbToMmCif(pdb);
    const atomSite = cif.categories['atom_site'];
    const labelSeqId = atomSite.getField('label_seq_id')!;

    expect(labelSeqId.int(0)).toBe(2); // ALA -> SEQRES pos 2
    expect(labelSeqId.int(1)).toBe(3); // GLY -> SEQRES pos 3
    expect(labelSeqId.int(2)).toBe(4); // VAL -> SEQRES pos 4
  });

  it('handles an internal gap in observed residues', async () => {
    // SEQRES: ALA GLY VAL LEU (4 residues)
    // ATOM: ALA VAL LEU (GLY is missing in the middle)
    // Alignment: ALA→1, VAL→3, LEU→4
    const pdb = makePdb(
      [
        'SEQRES   1 A    4  ALA GLY VAL LEU                                           ',
        'ATOM      1  CA  ALA A   1       1.000   2.000   3.000  1.00  0.00           C  ',
        'ATOM      2  CA  VAL A   3       4.000   5.000   6.000  1.00  0.00           C  ',
        'ATOM      3  CA  LEU A   4       7.000   8.000   9.000  1.00  0.00           C  ',
        'END                                                                             ',
      ].join('\n'),
    );

    const cif = await pdbToMmCif(pdb);
    const atomSite = cif.categories['atom_site'];
    const labelSeqId = atomSite.getField('label_seq_id')!;

    expect(labelSeqId.int(0)).toBe(1); // ALA -> SEQRES pos 1
    expect(labelSeqId.int(1)).toBe(3); // VAL -> SEQRES pos 3
    expect(labelSeqId.int(2)).toBe(4); // LEU -> SEQRES pos 4
  });

  it('aligns identical chains alike and a chain with the same SEQRES but other residues on its own', async () => {
    // Chains A and B: SEQRES MET ALA GLY VAL, observed ALA VAL. Chain C: the same SEQRES, observed MET GLY.
    const pdb = makePdb(
      [
        'SEQRES   1 A    4  MET ALA GLY VAL                                           ',
        'SEQRES   1 B    4  MET ALA GLY VAL                                           ',
        'SEQRES   1 C    4  MET ALA GLY VAL                                           ',
        'ATOM      1  CA  ALA A   2       1.000   2.000   3.000  1.00  0.00           C  ',
        'ATOM      2  CA  VAL A   4       4.000   5.000   6.000  1.00  0.00           C  ',
        'TER       3      VAL A   4                                                     ',
        'ATOM      4  CA  ALA B   2       1.000   2.000   3.000  1.00  0.00           C  ',
        'ATOM      5  CA  VAL B   4       4.000   5.000   6.000  1.00  0.00           C  ',
        'TER       6      VAL B   4                                                     ',
        'ATOM      7  CA  MET C   1       1.000   2.000   3.000  1.00  0.00           C  ',
        'ATOM      8  CA  GLY C   3       4.000   5.000   6.000  1.00  0.00           C  ',
        'END                                                                             ',
      ].join('\n'),
    );

    const cif = await pdbToMmCif(pdb);
    const labelSeqId = cif.categories['atom_site'].getField('label_seq_id')!;
    // Pins today's scoring: a gap inside costs 11, more than a mismatch (-3) loses against a match (+5), and the leading
    // gap costs 11 whatever its length, so ALA pairs with GLY (3) rather than leaving GLY out.
    expect(Array.from({ length: 6 }, (_, i) => labelSeqId.int(i))).toEqual([3, 4, 3, 4, 1, 4]);
  });

  it('assigns label_seq_id for multiple chains independently', async () => {
    // Chain A SEQRES: MET ALA, ATOM: ALA (at pos 2)
    // Chain B SEQRES: GLY VAL LEU, ATOM: GLY VAL LEU (at pos 1,2,3)
    const pdb = makePdb(
      [
        'SEQRES   1 A    2  MET ALA                                                   ',
        'SEQRES   1 B    3  GLY VAL LEU                                                ',
        'ATOM      1  CA  ALA A   2       1.000   2.000   3.000  1.00  0.00           C  ',
        'TER       2      ALA A   2                                                     ',
        'ATOM      3  CA  GLY B   1       4.000   5.000   6.000  1.00  0.00           C  ',
        'ATOM      4  CA  VAL B   2       7.000   8.000   9.000  1.00  0.00           C  ',
        'ATOM      5  CA  LEU B   3      10.000  11.000  12.000  1.00  0.00           C  ',
        'END                                                                             ',
      ].join('\n'),
    );

    const cif = await pdbToMmCif(pdb);
    const atomSite = cif.categories['atom_site'];
    const labelSeqId = atomSite.getField('label_seq_id')!;

    // Chain A: ALA aligns to SEQRES position 2
    expect(labelSeqId.int(0)).toBe(2);
    // Chain B: GLY→1, VAL→2, LEU→3
    expect(labelSeqId.int(1)).toBe(1);
    expect(labelSeqId.int(2)).toBe(2);
    expect(labelSeqId.int(3)).toBe(3);
  });

  it('keys observed residues once per residue (perf-audit-2 04/P6)', async () => {
    const pdb = makePdb(
      [
        'SEQRES   1 A    4  MET ALA GLY VAL                                           ',
        'ATOM      1  N   ALA A   2       1.000   2.000   3.000  1.00  0.00           N  ',
        'ATOM      2  CA  ALA A   2       1.500   2.500   3.500  1.00  0.00           C  ',
        'ATOM      3  C   ALA A   2       2.000   3.000   4.000  1.00  0.00           C  ',
        'ATOM      4  N   GLY A   3       4.000   5.000   6.000  1.00  0.00           N  ',
        'ATOM      5  CA  GLY A   3       4.500   5.500   6.500  1.00  0.00           C  ',
        'END                                                                             ',
      ].join('\n'),
    );
    const site = (await pdbToMmCif(pdb)).categories['atom_site'];
    const f = (n: string) => site.getField(n)!;
    const atom_site = {
      label_asym_id: f('label_asym_id'),
      auth_asym_id: f('auth_asym_id'),
      label_entity_id: f('label_entity_id'),
      label_seq_id: f('label_seq_id'),
      pdbx_PDB_model_num: f('pdbx_PDB_model_num'),
    };
    const add = vi.spyOn(Set.prototype, 'add');
    let unobs;
    try {
      unobs = getPdbxUnobsOrZeroOccResidues(new Map([['A', ['MET', 'ALA', 'GLY', 'VAL']]]), () => '1', atom_site, 1);
      expect(add.mock.calls.filter((c) => typeof c[0] === 'string' && /^\d+\|/.test(c[0])).length).toBe(2);
    } finally {
      add.mockRestore();
    }
    expect(unobs.getField('label_seq_id')!.toIntArray()).toEqual([1, 4]);
  });

  it('populates pdbx_unobs_or_zero_occ_residues for missing SEQRES residues', async () => {
    // SEQRES: MET ALA GLY VAL (4 residues), ATOM: ALA GLY (pos 2,3)
    // MET (pos 1) and VAL (pos 4) should appear in unobs
    const pdb = makePdb(
      [
        'SEQRES   1 A    4  MET ALA GLY VAL                                           ',
        'ATOM      1  N   ALA A   2       1.000   2.000   3.000  1.00  0.00           N  ',
        'ATOM      2  CA  ALA A   2       1.500   2.500   3.500  1.00  0.00           C  ',
        'ATOM      3  C   ALA A   2       2.000   3.000   4.000  1.00  0.00           C  ',
        'ATOM      4  N   GLY A   3       4.000   5.000   6.000  1.00  0.00           N  ',
        'ATOM      5  CA  GLY A   3       4.500   5.500   6.500  1.00  0.00           C  ',
        'ATOM      6  C   GLY A   3       5.000   6.000   7.000  1.00  0.00           C  ',
        'END                                                                             ',
      ].join('\n'),
    );

    const cif = await pdbToMmCif(pdb);
    const unobs = cif.categories['pdbx_unobs_or_zero_occ_residues'];
    expect(unobs).toBeDefined();

    const unobsSeqId = unobs.getField('label_seq_id')!;
    const unobsCompId = unobs.getField('label_comp_id')!;
    expect(unobsSeqId.rowCount).toBe(2);

    // Positions 1 (MET) and 4 (VAL) are unobserved
    expect(unobsSeqId.int(0)).toBe(1);
    expect(unobsCompId.str(0)).toBe('MET');
    expect(unobsSeqId.int(1)).toBe(4);
    expect(unobsCompId.str(1)).toBe('VAL');

    // entity_poly_seq should list all 4 SEQRES residues with 1-based numbering
    const entityPolySeq = cif.categories['entity_poly_seq'];
    expect(entityPolySeq).toBeDefined();
    const epsNum = entityPolySeq.getField('num')!;
    const epsMonId = entityPolySeq.getField('mon_id')!;
    expect(epsNum.rowCount).toBe(4);
    expect(epsNum.int(0)).toBe(1);
    expect(epsMonId.str(0)).toBe('MET');
    expect(epsNum.int(1)).toBe(2);
    expect(epsMonId.str(1)).toBe('ALA');
    expect(epsNum.int(2)).toBe(3);
    expect(epsMonId.str(2)).toBe('GLY');
    expect(epsNum.int(3)).toBe(4);
    expect(epsMonId.str(3)).toBe('VAL');
  });

  it('handles multiple atoms per residue correctly', async () => {
    // SEQRES: MET ALA, ATOM: ALA with N, CA, C atoms
    // All 3 atoms of ALA should get label_seq_id = 2
    const pdb = makePdb(
      [
        'SEQRES   1 A    2  MET ALA                                                   ',
        'ATOM      1  N   ALA A   2       1.000   2.000   3.000  1.00  0.00           N  ',
        'ATOM      2  CA  ALA A   2       1.500   2.500   3.500  1.00  0.00           C  ',
        'ATOM      3  C   ALA A   2       2.000   3.000   4.000  1.00  0.00           C  ',
        'END                                                                             ',
      ].join('\n'),
    );

    const cif = await pdbToMmCif(pdb);
    const atomSite = cif.categories['atom_site'];
    const labelSeqId = atomSite.getField('label_seq_id')!;

    expect(labelSeqId.int(0)).toBe(2);
    expect(labelSeqId.int(1)).toBe(2);
    expect(labelSeqId.int(2)).toBe(2);
  });

  it('produces linear label_seq_id with overlapping auth_seq_id and insertion codes (1NSA-like, regression #1730)', async () => {
    // Regression test for https://github.com/molstar/molstar/issues/1730
    // 1NSA has residues numbered 7A, 8A, ... (with insertion code) followed by
    // 4, 5, 6, 7, 8, ... (without insertion code). The overlapping auth_seq_id
    // values (e.g. 7A vs 7) previously caused interleaved label_seq_id, breaking
    // residue ordering. The fix ensures label_seq_id is strictly sequential when
    // insertion codes are present, even without SEQRES.
    const pdb = makePdb(
      [
        'ATOM      1  CA  HIS A   7A      1.000   2.000   3.000  1.00  0.00           C  ',
        'ATOM      2  CA  PHE A   8A      4.000   5.000   6.000  1.00  0.00           C  ',
        'ATOM      3  CA  GLY A   9A      7.000   8.000   9.000  1.00  0.00           C  ',
        'ATOM      4  CA  ALA A   4      10.000  11.000  12.000  1.00  0.00           C  ',
        'ATOM      5  CA  VAL A   5      13.000  14.000  15.000  1.00  0.00           C  ',
        'ATOM      6  CA  LEU A   6      16.000  17.000  18.000  1.00  0.00           C  ',
        'ATOM      7  CA  ILE A   7      19.000  20.000  21.000  1.00  0.00           C  ',
        'ATOM      8  CA  PRO A   8      22.000  23.000  24.000  1.00  0.00           C  ',
        'END                                                                             ',
      ].join('\n'),
    );

    const cif = await pdbToMmCif(pdb);
    const atomSite = cif.categories['atom_site'];
    const labelSeqId = atomSite.getField('label_seq_id')!;

    // label_seq_id must be strictly increasing: 1, 2, 3, 4, 5, 6, 7, 8
    for (let i = 0; i < labelSeqId.rowCount; ++i) {
      expect(labelSeqId.int(i)).toBe(i + 1);
    }
  });

  it('produces linear label_seq_id with insertion codes when SEQRES is present', async () => {
    // Same 1NSA-like scenario but now with a SEQRES record.
    // The alignment should still produce strictly sequential label_seq_id.
    const pdb = makePdb(
      [
        'SEQRES   1 A    8  HIS PHE GLY ALA VAL LEU ILE PRO                           ',
        'ATOM      1  CA  HIS A   7A      1.000   2.000   3.000  1.00  0.00           C  ',
        'ATOM      2  CA  PHE A   8A      4.000   5.000   6.000  1.00  0.00           C  ',
        'ATOM      3  CA  GLY A   9A      7.000   8.000   9.000  1.00  0.00           C  ',
        'ATOM      4  CA  ALA A   4      10.000  11.000  12.000  1.00  0.00           C  ',
        'ATOM      5  CA  VAL A   5      13.000  14.000  15.000  1.00  0.00           C  ',
        'ATOM      6  CA  LEU A   6      16.000  17.000  18.000  1.00  0.00           C  ',
        'ATOM      7  CA  ILE A   7      19.000  20.000  21.000  1.00  0.00           C  ',
        'ATOM      8  CA  PRO A   8      22.000  23.000  24.000  1.00  0.00           C  ',
        'END                                                                             ',
      ].join('\n'),
    );

    const cif = await pdbToMmCif(pdb);
    const atomSite = cif.categories['atom_site'];
    const labelSeqId = atomSite.getField('label_seq_id')!;

    // All 8 residues observed, aligned to SEQRES positions 1–8
    for (let i = 0; i < labelSeqId.rowCount; ++i) {
      expect(labelSeqId.int(i)).toBe(i + 1);
    }
  });
});

describe('PDB label_atom_id unicity', () => {
  it('preserves unique atom names within a residue', async () => {
    const pdb = makePdb(
      [
        'ATOM   2161  CG2 MOL A 303      31.377  65.493  27.278  1.00 32.12           C  ',
        'ATOM   2162  OG2 MOL A 303      31.727  64.432  26.692  1.00 30.76           O  ',
        'ATOM   2163  OG3 MOL A 303      30.170  65.084  27.156  1.00 32.03           O  ',
        'END                                                                             ',
      ].join('\n'),
    );

    const cif = await pdbToMmCif(pdb);
    const atomSite = cif.categories['atom_site'];
    const labelAtomId = atomSite.getField('label_atom_id')!;

    expect(labelAtomId.str(0)).toBe('CG2');
    expect(labelAtomId.str(1)).toBe('OG2');
    expect(labelAtomId.str(2)).toBe('OG3');
  });

  it('deduplicates repeated atom names within a residue', async () => {
    const pdb = makePdb(
      [
        'ATOM   2161  C   MOL A 303      31.377  65.493  27.278  1.00 32.12           C  ',
        'ATOM   2162  O   MOL A 303      31.727  64.432  26.692  1.00 30.76           O  ',
        'ATOM   2163  O   MOL A 303      30.170  65.084  27.156  1.00 32.03           O  ',
        'END                                                                             ',
      ].join('\n'),
    );

    const cif = await pdbToMmCif(pdb);
    const atomSite = cif.categories['atom_site'];
    const labelAtomId = atomSite.getField('label_atom_id')!;

    expect(labelAtomId.str(0)).toBe('C');
    expect(labelAtomId.str(1)).toBe('O');
    expect(labelAtomId.str(2)).toBe('O_1'); // deduplicated
  });

  it('No suffix added to same atom names for altlocs)', async () => {
    const pdb = makePdb(
      [
        'HETATM 2161  CG2 SRY A 303      31.377  65.493  27.278  1.00 32.12           C  ',
        'HETATM 2162  OG2ASRY A 303      31.727  64.432  26.692  0.50 30.76           O  ',
        'HETATM 2163  OG2BSRY A 303      30.170  65.084  27.156  0.50 32.03           O  ',
        'END                                                                             ',
      ].join('\n'),
    );

    const cif = await pdbToMmCif(pdb);
    const atomSite = cif.categories['atom_site'];
    const labelAtomId = atomSite.getField('label_atom_id')!;
    const labelAltId = atomSite.getField('label_alt_id')!;

    expect(labelAtomId.str(0)).toBe('CG2');
    expect(labelAtomId.str(1)).toBe('OG2');
    expect(labelAtomId.str(2)).toBe('OG2');
    expect(labelAltId.str(1)).toBe('A');
    expect(labelAltId.str(2)).toBe('B');
  });
});

describe('PDB entities with SEQRES', () => {
  const capAtoms = [
    'ATOM      1  CH3 ACE A   1      10.000   6.000  -6.000  1.00  0.00           C  ',
    'ATOM      2  C   ACE A   1      10.800   6.100  -5.000  1.00  0.00           C  ',
    'ATOM      3  O   ACE A   1      10.300   6.200  -3.900  1.00  0.00           O  ',
    'ATOM      4  N   ALA A   2      12.100   6.100  -5.200  1.00  0.00           N  ',
    'ATOM      5  CA  ALA A   2      13.000   6.000  -4.100  1.00  0.00           C  ',
    'ATOM      6  C   ALA A   2      14.400   6.300  -4.600  1.00  0.00           C  ',
    'ATOM      7  O   ALA A   2      14.700   6.900  -5.600  1.00  0.00           O  ',
    'END                                                                             ',
  ];

  it('includes protein caps listed in SEQRES in the polymer entity', async () => {
    const pdb = makePdb(
      ['SEQRES   1 A    2  ACE ALA                                                   ', ...capAtoms].join('\n'),
    );

    const cif = await pdbToMmCif(pdb);
    const entity = cif.categories['entity'];
    expect(entity.rowCount).toBe(1);
    expect(entity.getField('type')!.str(0)).toBe('polymer');
    expect(entity.getField('pdbx_description')!.str(0)).toBe('Polymer 1');

    const labelEntityId = cif.categories['atom_site'].getField('label_entity_id')!;
    for (let i = 0; i < labelEntityId.rowCount; ++i) {
      expect(labelEntityId.str(i)).toBe('1');
    }

    const epsMonId = cif.categories['entity_poly_seq'].getField('mon_id')!;
    expect(epsMonId.rowCount).toBe(2);
    expect(epsMonId.str(0)).toBe('ACE');
    expect(epsMonId.str(1)).toBe('ALA');
  });

  it('derives polymer entity subtype past leading protein cap', async () => {
    const pdb = makePdb(
      ['SEQRES   1 A    2  ACE ALA                                                   ', ...capAtoms].join('\n'),
    );

    const trajectory = await trajectoryFromPDB(pdb).run();
    const model = await Task.resolveInContext(trajectory.getFrameAtIndex(0));
    expect(model.entities.data.type.value(0)).toBe('polymer');
    expect(model.entities.subtype.value(0)).toBe('polypeptide(L)');
    expect(model.properties.chemicalComponentMap.get('ACE')!.mon_nstd_flag).toBe('y');
  });

  it('keeps protein caps as separate entity without SEQRES', async () => {
    const cif = await pdbToMmCif(makePdb(capAtoms.join('\n')));
    const entity = cif.categories['entity'];
    expect(entity.rowCount).toBe(2);
    expect(entity.getField('type')!.str(0)).toBe('non-polymer');
    expect(entity.getField('type')!.str(1)).toBe('polymer');
  });

  it('keeps protein caps not listed in SEQRES as separate entity', async () => {
    const pdb = makePdb(
      [
        'SEQRES   1 A    2  ALA GLY                                                   ',
        'ATOM      1  CA  ALA A   1       1.000   2.000   3.000  1.00  0.00           C  ',
        'ATOM      2  CA  GLY A   2       4.000   5.000   6.000  1.00  0.00           C  ',
        'HETATM    3  C   FMT A   3       7.000   8.000   9.000  1.00  0.00           C  ',
        'END                                                                             ',
      ].join('\n'),
    );

    const cif = await pdbToMmCif(pdb);
    const entity = cif.categories['entity'];
    expect(entity.rowCount).toBe(2);
    expect(entity.getField('type')!.str(0)).toBe('polymer');
    expect(entity.getField('type')!.str(1)).toBe('non-polymer');
    expect(entity.getField('pdbx_description')!.str(1)).toBe('FMT');
  });

  it('upgrades SEQRES entity to polymer when first residue is non-polymer', async () => {
    const pdb = makePdb(
      [
        'SEQRES   1 A    2  XYZ ALA                                                   ',
        'HETATM    1  C1  XYZ A   1       1.000   2.000   3.000  1.00  0.00           C  ',
        'ATOM      2  CA  ALA A   2       4.000   5.000   6.000  1.00  0.00           C  ',
        'END                                                                             ',
      ].join('\n'),
    );

    const cif = await pdbToMmCif(pdb);
    const entity = cif.categories['entity'];
    expect(entity.rowCount).toBe(1);
    expect(entity.getField('type')!.str(0)).toBe('polymer');
    expect(entity.getField('pdbx_description')!.str(0)).toBe('Polymer 1');
  });
});

describe('PDB CONECT', () => {
  /** Three atoms of a ligand and the given CONECT records (serials 1..3) */
  async function structConn(conect: string[]) {
    const pdb = makePdb(
      [
        'HETATM    1  C1  LIG A   1       0.000   0.000   0.000  1.00  0.00           C  ',
        'HETATM    2  C2  LIG A   1       1.300   0.000   0.000  1.00  0.00           C  ',
        'HETATM    3  O3  LIG A   1       2.600   0.000   0.000  1.00  0.00           O  ',
        ...conect,
        'END                                                                             ',
      ].join('\n'),
    );
    const cif = await pdbToMmCif(pdb);
    const conn = cif.categories['struct_conn'];
    const rows: string[] = [];
    for (let i = 0; i < conn.rowCount; i++) {
      const a = conn.getField('ptnr1_label_atom_id')!.str(i);
      const b = conn.getField('ptnr2_label_atom_id')!.str(i);
      rows.push(`${a}-${b} ${conn.getField('pdbx_value_order')?.str(i) ?? 'sing'}`);
    }
    return rows;
  }

  it('keeps a bond listed on either atom only, once (perf-audit-2 04/B11)', async () => {
    expect(await structConn(['CONECT    2    1'])).toEqual(['C1-C2 sing']);
    expect(await structConn(['CONECT    1    2', 'CONECT    2    1    3', 'CONECT    3    2'])).toEqual([
      'C1-C2 sing',
      'C2-O3 sing',
    ]);
    // listed twice on the higher serial's record only: a double bond
    expect(await structConn(['CONECT    3    2    2'])).toEqual(['C2-O3 doub']);
    expect(await structConn(['CONECT    2    3    3', 'CONECT    3    2'])).toEqual(['C2-O3 doub']);
  });

  it('writes a triple bond as the mmCIF value order (perf-audit-2 04/B5)', async () => {
    expect(await structConn(['CONECT    1    2    2    2'])).toEqual(['C1-C2 trip']);
  });
});

describe('PDB secondary structure', () => {
  // auth_seq_id 101-106 is 1-6 in SEQRES
  const seqres = 'SEQRES   1 A    6  ALA GLY SER VAL THR LEU';
  const atoms = ['ALA', 'GLY', 'SER', 'VAL', 'THR', 'LEU'].map(
    (name, i) =>
      `ATOM      ${i + 1}  CA  ${name} A ${101 + i}       ${i}.000   0.000   0.000  1.00  0.00           C  `,
  );
  const sheet = 'SHEET    1   A 1 SER A 103  THR A 105  0';
  const helix = 'HELIX    1   1 ALA A  101  GLY A  102  1                                   2';

  /** The residues in a strand, by auth_seq_id */
  async function strands(records: string[]) {
    const trajectory = await trajectoryFromPDB(makePdb([...records, ...atoms, 'END'].join('\n'))).run();
    const model = await Task.resolveInContext(trajectory.getFrameAtIndex(0));
    const { type } = ModelSecondaryStructure.Provider.get(model)!;
    const { auth_seq_id } = model.atomicHierarchy.residues;
    return Array.from(auth_seq_id.toArray()).filter((_, i) =>
      SecondaryStructureType.is(type[i], SecondaryStructureType.Flag.Beta),
    );
  }

  it('assigns strands by residue number when label_seq_id comes from SEQRES', async () => {
    expect(await strands([sheet])).toEqual([103, 104, 105]);
    expect(await strands([seqres, helix, sheet])).toEqual([103, 104, 105]);
    expect(await strands([seqres, sheet])).toEqual([103, 104, 105]);
  });

  it('reads the last residue of helices and strands', async () => {
    const cif = await pdbToMmCif(
      makePdb(
        [
          'HELIX    1   1 LEU B 1006  ILE B 1012  1                                   7',
          'SHEET    1   A 1 SER B1003  THR B1005  0',
          ...atoms,
          'END',
        ].join('\n'),
      ),
    );
    const { struct_conf, struct_sheet_range } = cif.categories;
    expect(struct_conf.getField('end_auth_asym_id')!.str(0)).toBe('B');
    expect(struct_conf.getField('end_auth_seq_id')!.int(0)).toBe(1012);
    expect(struct_sheet_range.getField('end_label_comp_id')!.str(0)).toBe('THR');
  });
});

describe('PDB TER records with REMARK 350 assemblies', () => {
  const remark350 = (chains: string) => [
    'REMARK 350 BIOMOLECULE: 1                                                       ',
    `REMARK 350 APPLY THE FOLLOWING TO CHAINS: ${chains.padEnd(30)}        `,
    'REMARK 350   BIOMT1   1  1.000000  0.000000  0.000000        0.00000            ',
    'REMARK 350   BIOMT2   1  0.000000  1.000000  0.000000        0.00000            ',
    'REMARK 350   BIOMT3   1  0.000000  0.000000  1.000000        0.00000            ',
  ];

  it('splits post-TER polymer-like HETATM into its own chain and entity and updates assembly_gen', async () => {
    const pdb = makePdb(
      [
        'COMPND    2 MOLECULE: TEST;                                                     ',
        'COMPND    3 CHAIN: A;                                                           ',
        ...remark350('A'),
        'ATOM      1  N   ALA A   1       0.000   0.000   0.000  1.00  0.00           N  ',
        'ATOM      2  CA  ALA A   1       1.458   0.000   0.000  1.00  0.00           C  ',
        'TER       3      ALA A   1                                                      ',
        'HETATM    4  N   PHE A 101      10.000   0.000   0.000  1.00  0.00           N  ',
        'HETATM    5  CA  PHE A 101      11.458   0.000   0.000  1.00  0.00           C  ',
        'END                                                                             ',
      ].join('\n'),
    );

    const cif = await pdbToMmCif(pdb);
    const atomSite = cif.categories['atom_site'];
    const labelAsymId = atomSite.getField('label_asym_id')!;
    const labelEntityId = atomSite.getField('label_entity_id')!;
    const authAsymId = atomSite.getField('auth_asym_id')!;

    expect(Array.from({ length: 4 }, (_, i) => authAsymId.str(i))).toEqual(['A', 'A', 'A', 'A']);
    expect(Array.from({ length: 4 }, (_, i) => labelAsymId.str(i))).toEqual(['A', 'A', 'A_1', 'A_1']);
    expect(labelEntityId.str(0)).toBe('1');
    expect(labelEntityId.str(2)).toBe('2');

    const asmGen = cif.categories['pdbx_struct_assembly_gen'];
    expect(asmGen.getField('asym_id_list')!.str(0)).toBe('A,A_1');

    const trajectory = await trajectoryFromPDB(pdb).run();
    const model = await Task.resolveInContext(trajectory.getFrameAtIndex(0));
    expect(model.atomicHierarchy.chains._rowCount).toBe(2);
    expect(model.atomicHierarchy.chains.label_asym_id.toArray()).toEqual(['A', 'A_1']);
    const sym = ModelSymmetry.Provider.get(model);
    expect(sym?.assemblies[0].operatorGroups[0].asymIds).toEqual(['A', 'A_1']);
  });

  it('splits post-TER non-polymer ligand and keeps unsplit chains intact in assembly_gen', async () => {
    const pdb = makePdb(
      [
        ...remark350('A, B'),
        'ATOM      1  CA  ALA A   1       0.000   0.000   0.000  1.00  0.00           C  ',
        'TER       2      ALA A   1                                                      ',
        'HETATM    3  C1  LIG A 101      10.000   0.000   0.000  1.00  0.00           C  ',
        'HETATM    4  O   HOH A 201      12.000   0.000   0.000  1.00  0.00           O  ',
        'ATOM      5  CA  GLY B   1      20.000   0.000   0.000  1.00  0.00           C  ',
        'CONECT    1    3                                                                ',
        'END                                                                             ',
      ].join('\n'),
    );

    const cif = await pdbToMmCif(pdb);
    const labelAsymId = cif.categories['atom_site'].getField('label_asym_id')!;
    expect(Array.from({ length: 4 }, (_, i) => labelAsymId.str(i))).toEqual(['A', 'A_1', 'A_1', 'B']);
    expect(cif.categories['pdbx_struct_assembly_gen'].getField('asym_id_list')!.str(0)).toBe('A,A_1,B');

    const conn = cif.categories['struct_conn'];
    expect(conn.getField('ptnr1_label_asym_id')!.str(0)).toBe('A');
    expect(conn.getField('ptnr2_label_asym_id')!.str(0)).toBe('A_1');
  });

  it('resets TER chain suffixes per model and unions them in assembly_gen', async () => {
    const pdb = makePdb(
      [
        ...remark350('A'),
        'MODEL        1                                                                  ',
        'ATOM      1  CA  ALA A   1       0.000   0.000   0.000  1.00  0.00           C  ',
        'TER       2      ALA A   1                                                      ',
        'HETATM    3  C1  LIG A 101      10.000   0.000   0.000  1.00  0.00           C  ',
        'TER       4      LIG A 101                                                      ',
        'HETATM    5  O   HOH A 201      12.000   0.000   0.000  1.00  0.00           O  ',
        'ENDMDL                                                                          ',
        'MODEL        2                                                                  ',
        'ATOM      6  CA  ALA A   1       0.000   0.000   0.000  1.00  0.00           C  ',
        'TER       7      ALA A   1                                                      ',
        'HETATM    8  C1  LIG A 101      10.000   0.000   0.000  1.00  0.00           C  ',
        'ENDMDL                                                                          ',
        'END                                                                             ',
      ].join('\n'),
    );

    const cif = await pdbToMmCif(pdb);
    const labelAsymId = cif.categories['atom_site'].getField('label_asym_id')!;
    expect(Array.from({ length: 5 }, (_, i) => labelAsymId.str(i))).toEqual(['A', 'A_1', 'A_2', 'A', 'A_1']);
    expect(cif.categories['pdbx_struct_assembly_gen'].getField('asym_id_list')!.str(0)).toBe('A,A_1,A_2');
  });
});

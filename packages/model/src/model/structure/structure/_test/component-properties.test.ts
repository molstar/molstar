/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

import { expect, it } from 'vitest';
import { CIF } from '@molstar/io/reader/cif';
import { trajectoryFromMmCIF } from '../../../../formats/structure/mmcif.js';
import { StructureElement, StructureProperties } from '../../../structure.js';
import { Structure } from '../structure.js';

/** `chem_comp` lists GLY only; the atoms also have an ALA and a ligand. */
const Partial = `data_x
loop_
_chem_comp.id
_chem_comp.type
_chem_comp.mon_nstd_flag
GLY 'peptide linking' y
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
ATOM   1 C CA GLY A 1 1 0 0 0
ATOM   2 C CA ALA A 1 2 4 0 0
HETATM 3 C C1 QQQ B 2 . 9 0 0
`;

// the same words as for a file without `chem_comp`
it('reads a component that the file does not describe', async () => {
  const parsed = await CIF.parse(Partial).run();
  if (parsed.isError) throw new Error(parsed.message);
  const s = Structure.ofModel((await trajectoryFromMmCIF(parsed.result.blocks[0], parsed.result).run()).representative);
  const l = StructureElement.Location.create(s);
  const seen: Record<string, [string, boolean]> = {};
  for (const unit of s.units) {
    l.unit = unit;
    for (let i = 0; i < unit.elements.length; i++) {
      l.element = unit.elements[i];
      seen[StructureProperties.atom.label_comp_id(l)] = [
        StructureProperties.residue.chem_comp_type(l).toLowerCase(),
        StructureProperties.residue.isNonStandard(l),
      ];
    }
  }
  expect(seen.GLY).toEqual(['peptide linking', false]);
  expect(seen.ALA).toEqual(['peptide linking', false]);
  expect(seen.QQQ).toEqual(['other', true]);
});

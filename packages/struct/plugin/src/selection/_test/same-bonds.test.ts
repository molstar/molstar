/**
 * Copyright (c) 2027 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author Alexander Rose <alexander.rose@weirdbyte.de>
 */

import { Column } from '@molstar/core/data/db';
import { IndexPairBonds } from '@molstar/model/formats/structure/property/bonds/index-pair';
import { Structure } from '@molstar/model/model/structure/structure/structure';
import { describe, expect, it } from 'vitest';
import { modelsOfCif } from '../../testing.js';
import { sameStructure } from '../identity.js';

// Entries without a polymer are told by their atoms and the bonds listed (plugin › Measurements, Another entry). The
// bonds are of atoms by their rows in the file, which the model may have in another order.

/** Two ligands, their atoms (`chain atom`) in the order given, with the bonds between them */
async function entry(rows: string[], bonds: [string, string][]) {
  const columns =
    'group_PDB id type_symbol label_atom_id label_comp_id label_asym_id label_entity_id label_seq_id Cartn_x Cartn_y Cartn_z auth_seq_id pdbx_PDB_model_num';
  const atoms = rows.map((row, i) => {
    const [chain, atom] = row.split(' ');
    return `HETATM ${i + 1} ${atom[0]} ${atom} LIG ${chain} 1 . ${i} 0 0 1 1`;
  });
  const [model] = await modelsOfCif(
    ['data_T', 'loop_', ...columns.split(' ').map((c) => `_atom_site.${c}`), ...atoms, ''].join('\n'),
  );
  const pairs = {
    indexA: Column.ofIntArray(bonds.map(([a]) => rows.indexOf(a))),
    indexB: Column.ofIntArray(bonds.map(([, b]) => rows.indexOf(b))),
  };
  IndexPairBonds.Provider.set(model, IndexPairBonds.fromData({ pairs, count: rows.length }));
  return Structure.ofModel(model);
}

describe('entries told by their atoms', () => {
  const Ordered = ['A C1', 'A C2', 'A O3', 'B C1', 'B C2', 'B O3'];
  const Mixed = ['A C1', 'B C1', 'A C2', 'B C2', 'A O3', 'B O3'];
  const bonds: [string, string][] = [
    ['A C1', 'A C2'],
    ['A C2', 'A O3'],
    ['B C1', 'B C2'],
  ];

  it('the same atoms and bonds in another order of the file: the same entry', async () => {
    expect(sameStructure(await entry(Ordered, bonds), await entry(Mixed, bonds))).toBe(true);
  });

  it('another bond: another entry', async () => {
    const other: [string, string][] = [...bonds.slice(0, 2), ['B C1', 'B O3']];
    expect(sameStructure(await entry(Ordered, bonds), await entry(Mixed, other))).toBe(false);
  });
});

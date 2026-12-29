/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

import { describe, expect, it } from 'vitest';
import { CIF } from '@molstar/io/reader/cif';
import { trajectoryFromMmCIF } from '../../../../formats/structure/mmcif.js';
import type { Model } from '../../model.js';
import { Structure } from '../structure.js';
import type { Unit } from '../unit.js';

// The bonds of a frame that lists its own (structure.md §3): the models of an mmCIF file with `_molstar_bond_site`

/** Chains A and B, a residue of 3 atoms each, in a model per list of bonds: pairs of atoms 0-5, in the model */
async function modelsOf(...bonds: [number, number][][]): Promise<Model[]> {
  const lines = [
    'data_T',
    'loop_',
    ...'group_PDB id type_symbol label_atom_id label_alt_id label_comp_id label_asym_id label_entity_id label_seq_id Cartn_x Cartn_y Cartn_z occupancy B_iso_or_equiv auth_seq_id auth_asym_id pdbx_PDB_model_num'
      .split(' ')
      .map((c) => `_atom_site.${c}`),
  ];
  bonds.forEach((_, m) => {
    for (let i = 0; i < 6; i++) {
      const chain = i < 3 ? 'A' : 'B';
      const [name, x] = [['N', 'CA', 'C'][i % 3], (i % 3) * 1.4 + m / 10];
      lines.push(
        `ATOM ${m * 6 + i + 1} ${name[0]} ${name} . ALA ${chain} 1 1 ${x} ${i < 3 ? 0 : 1.5} 0 1 10 1 ${chain} ${m + 1}`,
      );
    }
  });
  lines.push(
    '#',
    'loop_',
    ...['atom_id_1', 'atom_id_2', 'value_order', 'type_id'].map((c) => `_molstar_bond_site.${c}`),
  );
  bonds.forEach((list, m) => {
    for (const [a, b] of list) lines.push(`${m * 6 + a + 1} ${m * 6 + b + 1} sing covale`);
  });
  const parsed = await CIF.parseText(`${lines.join('\n')}\n`).run();
  if (parsed.isError) throw new Error(parsed.message);
  const trajectory = await trajectoryFromMmCIF(parsed.result.blocks[0], parsed.result).run();
  return bonds.map((_, i) => trajectory.getFrameAtIndex(i) as Model);
}

/** Its bonds, as pairs of the model's atoms */
function bondsOf(s: Structure) {
  const out = new Set<string>();
  const add = (a: number, b: number) => out.add(a < b ? `${a}-${b}` : `${b}-${a}`);
  for (const u of s.units as Unit.Atomic[]) {
    const { a, b, edgeCount } = u.bonds;
    for (let i = 0; i < edgeCount * 2; i++) add(u.elements[a[i]], u.elements[b[i]]);
  }
  for (const e of s.interUnitBonds.edges)
    add(s.unitMap.get(e.unitA).elements[e.indexA], s.unitMap.get(e.unitB).elements[e.indexB]);
  return [...out].sort();
}

const Inside: [number, number][] = [
  [0, 1],
  [3, 4],
];

describe('the bonds of a structure on a frame that lists its own', () => {
  it('are the frame’s, inside units and between them; its components’ too', async () => {
    const [a, b] = await modelsOf(
      [...Inside, [0, 3]],
      [
        [1, 2],
        [3, 4],
        [2, 5],
      ],
    );
    expect(a.atomicHierarchy).toBe(b.atomicHierarchy);
    const first = Structure.ofModel(a);
    const component = Structure.create([first.units[0], first.units[1]], { parent: first });
    expect(bondsOf(first)).toEqual(['0-1', '0-3', '3-4']);
    expect(bondsOf(component)).toEqual(['0-1', '0-3', '3-4']);
    const next = first.remapModel(b);
    expect(bondsOf(next)).toEqual(['1-2', '2-5', '3-4']);
    expect(bondsOf(component.remapModel(b, next))).toEqual(['1-2', '2-5', '3-4']);
    expect(bondsOf(component.remapModel(b))).toEqual(['1-2', '2-5', '3-4']);
    // and back
    expect(bondsOf(next.remapModel(a))).toEqual(['0-1', '0-3', '3-4']);
  });

  it('are the frame’s where the frame before has no list', async () => {
    const [a, b] = await modelsOf([], [...Inside, [2, 5]]);
    const first = Structure.ofModel(a);
    expect(bondsOf(first)).not.toEqual(['0-1', '2-5', '3-4']);
    expect(bondsOf(first.remapModel(b))).toEqual(['0-1', '2-5', '3-4']);
  });

  it('are kept, not computed again, where the frame has none of its own', async () => {
    const [a, b] = await modelsOf([], []);
    const first = Structure.ofModel(a);
    const { interUnitBonds } = first;
    const { bonds } = first.units[0] as Unit.Atomic;
    const next = first.remapModel(b);
    expect(next.interUnitBonds).toBe(interUnitBonds);
    expect((next.units[0] as Unit.Atomic).bonds).toBe(bonds);
  });
});

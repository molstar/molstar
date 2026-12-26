/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

import { afterAll, beforeAll, describe, expect, it } from 'vitest';
import { StructureElement } from '@molstar/model/model/structure/structure/element';
import type { Structure } from '@molstar/model/model/structure/structure/structure';
import { atomLoci, type PointerTestPlugin, pointerTestPlugin } from '../../features/hover/_test/pointer-fixture.js';
import { type Place, type PlaceComponent, placeOf } from '../place.js';

// Places (plugin › Targets › Places): out of a pick in two kinds of names, in again as a target.

/** A residue whose CA is in two places, twice in its assembly. */
const TwoPlaces = `data_ALT
_entry.id ALT
_entity.id 1
_entity.type polymer
_pdbx_struct_assembly.id 1
_pdbx_struct_assembly.details dimer
_pdbx_struct_assembly_gen.assembly_id 1
_pdbx_struct_assembly_gen.oper_expression 1,2
_pdbx_struct_assembly_gen.asym_id_list A
loop_
_pdbx_struct_oper_list.id
_pdbx_struct_oper_list.type
${[1, 2, 3].flatMap((i) => [1, 2, 3].map((j) => `_pdbx_struct_oper_list.matrix[${i}][${j}]`)).join('\n')}
${[1, 2, 3].map((i) => `_pdbx_struct_oper_list.vector[${i}]`).join('\n')}
1 'identity operation' 1 0 0 0 1 0 0 0 1 0 0 0
2 'point symmetry operation' -1 0 0 0 -1 0 0 0 1 40 0 0
loop_
${'group_PDB id type_symbol label_atom_id label_alt_id label_comp_id label_asym_id label_entity_id label_seq_id Cartn_x Cartn_y Cartn_z occupancy auth_asym_id auth_seq_id pdbx_PDB_model_num'
  .split(' ')
  .map((c) => `_atom_site.${c}`)
  .join('\n')}
ATOM 1 N N . SER A 1 1 0.0 0.0 0.0 1.0 A 10 1
ATOM 2 C CA A SER A 1 1 1.4 0.0 0.0 0.5 A 10 1
ATOM 3 C CA B SER A 1 1 1.4 0.6 0.0 0.5 A 10 1
ATOM 4 C C . SER A 1 1 2.2 1.3 0.0 1.0 A 10 1
`;

let p: PointerTestPlugin;
beforeAll(async () => {
  p = await pointerTestPlugin();
});
afterAll(() => p.dispose());

const targets = () => p.plugin.targets;
const count = (place: Place | PlaceComponent) => targets().resolve(targets().place(place)).count;

describe('places', () => {
  it('every kind of atom goes out and comes back as itself: protein, ligand, water', () => {
    for (let unit = 0; unit < p.structure.units.length; unit++) {
      const loci = atomLoci(p.structure, 3, unit);
      const place = placeOf(p.engine, loci)!;
      for (const back of [place.at, place.component]) {
        const found = (
          targets() as never as { resolveLoci(t: unknown): { loci: Map<string, StructureElement.Loci> } }
        ).resolveLoci(targets().place(back)).loci;
        const [atoms] = [...found.values()];
        // (a water without a sequence number: the file's names say the residue by the author's number)
        expect(StructureElement.Loci.areEqual(atoms, loci), JSON.stringify(back)).toBe(true);
      }
    }
  });

  it('an atom in two places goes out as the one picked, in an assembly as that copy’s', async () => {
    const q = await pointerTestPlugin();
    try {
      const r = await q.plugin.commands.run('data.load-data', { data: TwoPlaces, format: 'mmcif', assembly: '1' });
      expect(r.ok, JSON.stringify(r)).toBe(true);
      await q.settle();
      const structure = [...q.engine.state.data.cells.values()]
        .map((c) => c.obj?.data as Structure | undefined)
        .find((d) => d?.models?.[0]?.entryId === 'ALT' && d.units.length === 2)!;
      const seen = new Set<string>();
      for (let unit = 0; unit < 2; unit++)
        for (const index of [1, 2]) {
          const place = placeOf(q.engine, atomLoci(structure, index, unit))!;
          expect(place.at).toMatchObject({ atom: 'CA', alt: index === 1 ? 'A' : 'B', structure: 'ALT' });
          seen.add(`${place.at.copy} ${place.at.alt}`);
          for (const back of [place.at, place.component]) {
            const { targets } = q.plugin;
            expect(targets.resolve(targets.place(back)).count.atoms, JSON.stringify(back)).toBe(1);
          }
        }
      expect(seen.size).toBe(4);
    } finally {
      q.dispose();
    }
  });

  it('is as deep as the atoms agree', () => {
    const chain = StructureElement.Loci.all(p.structure);
    const first = { kind: chain.kind, structure: p.structure, elements: [chain.elements[0]] } as StructureElement.Loci;
    expect(placeOf(p.engine, first)?.at).toEqual({ chain: 'A', structure: '1CBS' });
    const residue = StructureElement.Loci.extendToWholeResidues(atomLoci(p.structure, 3));
    expect(placeOf(p.engine, residue)?.at).toMatchObject({ residue: 1, name: 'PRO' });
    expect(placeOf(p.engine, residue)?.at.atom).toBeUndefined();
  });

  it('reads a number, from and to, a name, an atom, a structure by its entry', () => {
    expect(count({ chain: 'A', residue: 45 }).residues).toBe(1);
    expect(count({ chain: 'A', residues: { from: 45, to: 60 } }).residues).toBe(16);
    expect(count({ name: 'REA' }).residues).toBe(1);
    expect(count({ residue: 45, atom: 'CA', structure: '1cbs' }).atoms).toBe(1);
    expect(count({ structure: 'pdb_00001cbs', chain: 'A' }).chains).toBeGreaterThan(0);
    expect(count({ beg_label_seq_id: 1, end_label_seq_id: 3 }).residues).toBe(3);
    expect(count({ residue: 45, insertion: 'A' }).atoms).toBe(0);
  });

  it('residues: a list is those, a range its two ends, both in a list', () => {
    const residues = (r: Place['residues']) => count({ chain: 'A', residues: r }).residues;
    expect(residues([45, 60])).toBe(2);
    expect(residues([45, 60, 72])).toBe(3);
    expect(residues('45-60')).toBe(16);
    expect(residues([10, { from: 45, to: 60 }, '70-71'])).toBe(19);
  });

  it('a number written as text is that number', () => {
    expect(count({ residue: '45' as never }).residues).toBe(1);
    expect(count({ auth_seq_id: '45' as never }).residues).toBe(1);
    expect(count({ residue: '45A' as never }).atoms).toBe(0);
  });

  it('refuses what it cannot read, never the whole structure for it', () => {
    const why = (place: object) => {
      try {
        targets().place(place);
      } catch (e) {
        expect(e).toMatchObject({ code: 'struct.target.invalid-place' });
        return (e as Error).message;
      }
      return undefined;
    };
    expect(why({})).toContain('names nothing');
    expect(why({ chain: undefined })).toContain('names nothing');
    expect(why({ resi: 45 })).toContain("no 'resi'");
    expect(why({ chain: 'A', label_seq_id: 4 })).toContain('two kinds');
    expect(why({ insertion: 'A' })).toContain('residue');
    expect(why({ residue: 1, residues: [1, 2] })).toContain('one of them');
    expect(why({ residue: [45, 60] })).toMatch(/residues: \[45,60\] .*residues: \{ from: 45, to: 60 \}/);
    expect(why({ residue: '45-60' })).toContain("residues: '45-60'");
    expect(why({ residue: Number.NaN })).toContain('NaN is no number');
    expect(why({ residues: 'A:45-60' })).toContain('from: 45');
    expect(why({ residues: [] })).toContain('are none');
    expect(why({ chain: ['A', 'B'] })).toContain('is no text');
    expect(why({ chain: 'A', structure: '9xyz' })).toContain('1CBS');
    expect(why([1] as never)).toContain('no object');
  });
});

/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

import { OrderedSet } from '@molstar/core/data/int/ordered-set';
import { StructureElement } from '@molstar/model/model/structure/structure/element';
import type { UnitIndex } from '@molstar/model/model/structure/structure/element/util';
import type { Structure } from '@molstar/model/model/structure/structure/structure';
import { afterAll, beforeAll, describe, expect, it } from 'vitest';
import { clearScene, load1cbs } from '../../../models/_test/scene-fixture.js';
import { ElementLabel, ResidueLabel } from '../labels.js';
import { type PointerTestPlugin, pointerTestPlugin } from './pointer-fixture.js';

// The label lines over a structure whose numbering is not 1CBS's (plugin › Interaction › Labels): the person's numbering
// with the other beside it, an alternate location named.
let p: PointerTestPlugin;
beforeAll(async () => {
  p = await pointerTestPlugin();
  await clearScene(p.engine);
});
afterAll(() => p.dispose());

/** Residue 1 of chain A is 101 in the author's numbering; its CA has two locations (A, B), a second residue has none. */
const cif = [
  'data_NUMBERING',
  '_entry.id NUMBERING',
  'loop_',
  '_entity.id',
  '_entity.type',
  '_entity.pdbx_description',
  "1 polymer 'a peptide'",
  'loop_',
  '_atom_site.group_PDB',
  '_atom_site.id',
  '_atom_site.type_symbol',
  '_atom_site.label_atom_id',
  '_atom_site.label_alt_id',
  '_atom_site.label_comp_id',
  '_atom_site.label_asym_id',
  '_atom_site.label_entity_id',
  '_atom_site.label_seq_id',
  '_atom_site.pdbx_PDB_ins_code',
  '_atom_site.Cartn_x',
  '_atom_site.Cartn_y',
  '_atom_site.Cartn_z',
  '_atom_site.occupancy',
  '_atom_site.auth_asym_id',
  '_atom_site.auth_seq_id',
  '_atom_site.pdbx_PDB_model_num',
  'ATOM 1 C CA A ALA A 1 1 ? 0.0 0.0 0.0 0.6 A 101 1',
  'ATOM 2 C CA B ALA A 1 1 ? 0.2 0.0 0.0 0.4 A 101 1',
  'ATOM 3 C CA . GLY A 1 2 ? 3.8 0.0 0.0 1.0 A 102 1',
  '',
].join('\n');

const load = async () => {
  const loaded = await load1cbs(p.engine, 'numbering', cif);
  await p.settle();
  return p.engine.state.data.cells.get(loaded.structure)!.obj!.data as Structure;
};
const atom = (structure: Structure, index: number) =>
  StructureElement.Loci(structure, [{ unit: structure.units[0], indices: OrderedSet.ofSingleton(index as UnitIndex) }]);
const target = (atoms: number, residues: number) =>
  ({
    target: { select: { all: true } },
    key: '',
    byStructure: new Map(),
    count: { atoms, residues, chains: 1 },
    rule: 'named',
  }) as never;

describe('label lines over a structure with another numbering', () => {
  it('the residue in the person’s numbering with the other beside it; the label one first when asked (EC-327)', async () => {
    const structure = await load();
    const loci = atom(structure, 0);
    const ctx = (numbering: 'auth' | 'label') => ({ numbering, surface: 'canvas', loci: () => loci }) as const;
    expect(ResidueLabel.line(target(1, 1), ctx('auth'))?.text).toBe('<b>ALA 101</b> <small>label 1</small>');
    expect(ResidueLabel.line(target(1, 1), ctx('label'))?.text).toBe('<b>ALA 1</b> <small>auth 101</small>');
  });

  it('an alternate location is named by the atom’s line (EC-347)', async () => {
    const structure = await load();
    const ctx = (loci: StructureElement.Loci) => ({ numbering: 'auth', surface: 'canvas', loci: () => loci }) as const;
    expect(ElementLabel.line(target(1, 1), ctx(atom(structure, 0)))?.text).toBe(
      '<b>CA</b> <small>alt A</small> <small>C</small>',
    );
    expect(ElementLabel.line(target(1, 1), ctx(atom(structure, 1)))?.text).toBe(
      '<b>CA</b> <small>alt B</small> <small>C</small>',
    );
    // an atom with no location says none
    expect(ElementLabel.line(target(1, 1), ctx(atom(structure, 2)))?.text).toBe('<b>CA</b> <small>C</small>');
  });
});

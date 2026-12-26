/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

// Names in v5's form (plugin › Selection, Names): the label numbering first, the author's in brackets where it
// differs, an atom by its label atom id; as the engine's `lociLabel`.

import { OrderedSet } from '@molstar/core/data/int/ordered-set';
import { lociLabel } from '@molstar/model/model/label';
import { StructureElement } from '@molstar/model/model/structure/structure/element';
import { Structure } from '@molstar/model/model/structure/structure/structure';
import { afterAll, beforeAll, describe, expect, it } from 'vitest';
import { load1cbs, type SceneTestPlugin, sceneFeatures, sceneTestPlugin } from '../../models/_test/scene-fixture.js';
import { printPartName } from '../names.js';

// one ARG, label 108 in chain B, author 111 in chain A; its atoms' author names differ from their label names
const cif = `data_NAMES
_entry.id NAMES
loop_
_entity.id
_entity.type
1 polymer
loop_
_atom_site.group_PDB
_atom_site.id
_atom_site.type_symbol
_atom_site.label_atom_id
_atom_site.auth_atom_id
_atom_site.label_comp_id
_atom_site.label_asym_id
_atom_site.label_entity_id
_atom_site.label_seq_id
_atom_site.Cartn_x
_atom_site.Cartn_y
_atom_site.Cartn_z
_atom_site.auth_asym_id
_atom_site.auth_seq_id
_atom_site.pdbx_PDB_model_num
ATOM 1 N N N1 ARG B 1 108 0.0 0.0 0.0 A 111 1
ATOM 2 C CA CA1 ARG B 1 108 1.5 0.0 0.0 A 111 1
`;

let p: SceneTestPlugin;
let structure: Structure;
beforeAll(async () => {
  p = await sceneTestPlugin({ features: sceneFeatures() });
  const { structure: ref } = await load1cbs(p.engine, 'names', cif);
  structure = p.engine.state.data.cells.get(ref)!.obj!.data as Structure;
});
afterAll(async () => {
  await p.dispose();
});

const atom = (i: number) =>
  StructureElement.Loci(structure, [{ unit: structure.units[0], indices: OrderedSet.ofSingleton(i as never) }]);
const strip = (html: string) => html.replace(/<[^>]+>/g, '');

describe('printPartName', () => {
  it('a residue in the person’s numbering, the other in brackets, in the hover label’s words; its chain the same', () => {
    const all = Structure.toStructureElementLoci(structure);
    expect(printPartName(all, 'auth')).toBe('ARG 111 [108 sequence] · A [B in the file]');
    expect(printPartName(all, 'label')).toBe('ARG 108 [111 author] · B [A by the author]');
  });

  it('an atom by its label atom id', () => {
    expect(printPartName(atom(1), 'auth')).toBe('CA · ARG 111 [108 sequence] · A [B in the file]');
  });

  it('the same residue and chain as the engine’s lociLabel, whose words stay v5’s', () => {
    const v5 = strip(lociLabel(atom(1), { granularity: 'residue' }));
    expect(v5).toContain('ARG 108 [auth 111]');
    expect(v5).toContain('B [auth A]');
  });
});

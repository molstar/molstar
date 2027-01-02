/**
 * Copyright (c) 2026-2027 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 * @author Alexander Rose <alexander.rose@weirdbyte.de>
 */

// Small mmCIF fixtures made in code (plugin › Testing): no file read, so the browser's stories load them too.

/**
 * A 1TQN-like mmCIF (plugin › Testing): a protein (chain A, label and author numbers apart), two HEM copies whose
 * label and author chains differ (`A [B in the file]`, `B [F in the file]`), waters in two chains, and two glycans: one without a
 * description (NAG, NAG, BMA, MAN, MAN: `Man3GlcNAc2`), one described with a xylose and an unknown saccharide.
 * `glycanCopy`: a second instance of the undescribed glycan (chain H, author C).
 */
export function entitiesCif(o: { glycanCopy?: boolean } = {}): string {
  const entities = [
    "1 polymer 'Cytochrome P450 3A4'",
    "2 non-polymer 'PROTOPORPHYRIN IX CONTAINING FE'",
    '3 water water',
    '4 branched ?',
    "5 branched 'xylosylated glycan'",
  ];
  // comp, label_asym, entity, label_seq, auth_asym, auth_seq
  const residues: [string, string, number, string, string, number][] = [
    ['MET', 'A', 1, '1', 'A', 23],
    ['ALA', 'A', 1, '2', 'A', 24],
    ['GLY', 'A', 1, '3', 'A', 25],
    ['HEM', 'B', 2, '.', 'A', 508],
    ['HEM', 'F', 2, '.', 'B', 509],
    ['HOH', 'C', 3, '.', 'A', 601],
    ['HOH', 'C', 3, '.', 'A', 602],
    ['HOH', 'G', 3, '.', 'B', 603],
    ['NAG', 'D', 4, '.', 'A', 701],
    ['NAG', 'D', 4, '.', 'A', 702],
    ['BMA', 'D', 4, '.', 'A', 703],
    ['MAN', 'D', 4, '.', 'A', 704],
    ['MAN', 'D', 4, '.', 'A', 705],
    ['XYS', 'E', 5, '.', 'A', 801],
    ['ZZZ', 'E', 5, '.', 'A', 802],
  ];
  if (o.glycanCopy) {
    for (const [i, comp] of ['NAG', 'NAG', 'BMA', 'MAN', 'MAN'].entries())
      residues.push([comp, 'H', 4, '.', 'C', 711 + i]);
  }
  const lines = [
    'data_ENTITIES',
    '_entry.id ENTITIES',
    'loop_',
    '_entity.id',
    '_entity.type',
    '_entity.pdbx_description',
    ...entities,
    'loop_',
    ...['group_PDB', 'id', 'type_symbol', 'label_atom_id', 'label_comp_id', 'label_asym_id', 'label_entity_id']
      .concat(['label_seq_id', 'Cartn_x', 'Cartn_y', 'Cartn_z', 'auth_asym_id', 'auth_seq_id', 'pdbx_PDB_model_num'])
      .map((c) => `_atom_site.${c}`),
  ];
  residues.forEach(([comp, asym, entity, seq, auth, authSeq], i) => {
    const group = entity === 1 ? 'ATOM' : 'HETATM';
    const [atom, element] = entity === 1 ? ['CA', 'C'] : entity === 3 ? ['O', 'O'] : ['C1', 'C'];
    const x = (i * 3.8).toFixed(1);
    lines.push(
      `${group} ${i + 1} ${element} ${atom} ${comp} ${asym} ${entity} ${seq} ${x} 0.0 0.0 ${auth} ${authSeq} 1`,
    );
  });
  return `${lines.join('\n')}\n`;
}

/**
 * A coarse element to add to a file of atoms (plugin › Testing): a sphere of chain E, of entity 1; the first sphere, as the
 * first atom is of its own kind.
 */
export const sphereCif = `loop_
_ihm_model_list.model_id
_ihm_model_list.model_name
_ihm_model_list.assembly_id
_ihm_model_list.protocol_id
_ihm_model_list.representation_id
1 . 1 1 1
loop_
_ihm_sphere_obj_site.id
_ihm_sphere_obj_site.entity_id
_ihm_sphere_obj_site.seq_id_begin
_ihm_sphere_obj_site.seq_id_end
_ihm_sphere_obj_site.asym_id
_ihm_sphere_obj_site.Cartn_x
_ihm_sphere_obj_site.Cartn_y
_ihm_sphere_obj_site.Cartn_z
_ihm_sphere_obj_site.object_radius
_ihm_sphere_obj_site.rmsf
_ihm_sphere_obj_site.model_id
1 1 1 2 E 20.0 0.0 0.0 3.0 1.0 1
`;

/**
 * 1TQN's elements in a few atoms (plugin › Testing): a methionine of chain A (N, C, O, S: author chain A), the heme's
 * iron and a carbon (label chain B, author A), a water (label C, author B). By element: C, N, O, S, FE; by author chain:
 * A, B; the polymer alone: A.
 */
export function hemeCif(): string {
  // element, atom, comp, label_asym, entity, label_seq, auth_asym, auth_seq
  const atoms: [string, string, string, string, number, string, string, number][] = [
    ['N', 'N', 'MET', 'A', 1, '1', 'A', 23],
    ['C', 'CA', 'MET', 'A', 1, '1', 'A', 23],
    ['C', 'C', 'MET', 'A', 1, '1', 'A', 23],
    ['O', 'O', 'MET', 'A', 1, '1', 'A', 23],
    ['S', 'SD', 'MET', 'A', 1, '1', 'A', 23],
    ['FE', 'FE', 'HEM', 'B', 2, '.', 'A', 508],
    ['C', 'CHA', 'HEM', 'B', 2, '.', 'A', 508],
    ['O', 'O', 'HOH', 'C', 3, '.', 'B', 601],
  ];
  const lines = [
    'data_HEME',
    '_entry.id HEME',
    'loop_',
    '_entity.id',
    '_entity.type',
    '_entity.pdbx_description',
    "1 polymer 'Cytochrome P450 3A4'",
    "2 non-polymer 'PROTOPORPHYRIN IX CONTAINING FE'",
    '3 water water',
    'loop_',
    ...['group_PDB', 'id', 'type_symbol', 'label_atom_id', 'label_comp_id', 'label_asym_id', 'label_entity_id']
      .concat(['label_seq_id', 'Cartn_x', 'Cartn_y', 'Cartn_z', 'auth_asym_id', 'auth_seq_id', 'pdbx_PDB_model_num'])
      .map((c) => `_atom_site.${c}`),
  ];
  atoms.forEach(([element, atom, comp, asym, entity, seq, auth, authSeq], i) => {
    const group = entity === 1 ? 'ATOM' : 'HETATM';
    lines.push(
      `${group} ${i + 1} ${element} ${atom} ${comp} ${asym} ${entity} ${seq} ${(i * 1.5).toFixed(1)} 0.0 0.0 ${auth} ${authSeq} 1`,
    );
  });
  return `${lines.join('\n')}\n`;
}

/** An mmCIF with one model, and a second one: the same atoms, with ids of their own. */
export function withSecondModel(cif: string): string {
  const atoms = cif.split('\n').filter((l) => /^(ATOM|HETATM) /.test(l));
  const second = atoms.map((l) =>
    l.replace(/^(\w+) (\d+)/, (_, group, id) => `${group} ${+id + 100}`).replace(/ 1$/, ' 2'),
  );
  const last = atoms[atoms.length - 1];
  return cif.replace(last, () => `${last}\n${second.join('\n')}`);
}

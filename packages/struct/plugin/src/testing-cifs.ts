/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

// Small mmCIF fixtures made in code (plugin › Testing): no file read, so the browser's stories load them too.

/**
 * A 1TQN-like mmCIF (plugin › Testing): a protein (chain A, label and author numbers apart), two HEM copies whose
 * label and author chains differ (`B [auth A]`, `F [auth B]`), waters in two chains, and two glycans: one without a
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

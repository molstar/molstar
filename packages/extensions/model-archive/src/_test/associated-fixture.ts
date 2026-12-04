/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

// A ModelCIF model whose PAE is not in the file but associated with it, as Model Archive ships its entries: a CIF of
// its own, or an entry of a zip archive. The model lists its pairwise metric; the values are in the other file.

/** The model's residues: author number and name, chain A. */
export const Residues = [
  [1, 'MET'],
  [2, 'LYS'],
  [3, 'VAL'],
  [4, 'LEU'],
] as const;

/** Where the PAE is: a CIF of its own at `url`, or the entry `path` of the zip at `url`. */
export type Associated = { kind: 'cif'; url: string } | { kind: 'zip'; url: string; path: string };

const atomSite = [
  'loop_',
  ...[
    'group_PDB',
    'id',
    'type_symbol',
    'label_atom_id',
    'label_alt_id',
    'label_comp_id',
    'label_asym_id',
    'label_entity_id',
    'label_seq_id',
    'pdbx_PDB_ins_code',
    'Cartn_x',
    'Cartn_y',
    'Cartn_z',
    'occupancy',
    'B_iso_or_equiv',
    'auth_seq_id',
    'auth_asym_id',
    'pdbx_PDB_model_num',
  ].map((f) => `_atom_site.${f}`),
  // C-alphas 3.8 Å apart along a zigzag
  ...Residues.map(
    ([seq, name], k) =>
      `ATOM ${k + 1} C CA . ${name} A 1 ${seq} ? ${(3.3 * k).toFixed(3)} ${(k % 2 ? 1.9 : 0).toFixed(3)} 0.000 1 85.5 ${seq} A 1`,
  ),
  '#',
];

/** The model names its pairwise metric; the values live in the associated file. */
const metrics = [
  'loop_',
  ...['id', 'mode', 'type', 'name', 'software_group_id'].map((f) => `_ma_qa_metric.${f}`),
  "4 local-pairwise PAE 'predicted aligned error' ?",
  '#',
];

function associatedFiles(a: Associated): string[] {
  const files = ['id', 'entry_id', 'file_url', 'file_type', 'file_format', 'file_content'].map(
    (f) => `_ma_entry_associated_files.${f}`,
  );
  if (a.kind === 'cif') {
    return ['loop_', ...files, `1 ma-fixture '${a.url}' file cif 'local pairwise QA scores'`, '#'];
  }
  const details = ['id', 'archive_file_id', 'file_path', 'file_format', 'file_content'].map(
    (f) => `_ma_associated_archive_file_details.${f}`,
  );
  return [
    'loop_',
    ...files,
    `1 ma-fixture '${a.url}' archive zip 'archive with the supplementary files'`,
    '#',
    'loop_',
    ...details,
    `1 1 ${a.path} cif 'local pairwise QA scores'`,
    `2 1 msa.a3m a3m 'multiple sequence alignments'`,
    '#',
  ];
}

/** The model's text, its PAE associated as given (or nowhere). */
export function modelCif(associated?: Associated): string {
  const lines = [
    'data_ma-fixture',
    '_entry.id ma-fixture',
    '#',
    'loop_',
    '_entity.id',
    '_entity.type',
    '1 polymer',
    '#',
    ...atomSite,
    ...metrics,
    ...(associated ? associatedFiles(associated) : []),
  ];
  return `${lines.join('\n')}\n`;
}

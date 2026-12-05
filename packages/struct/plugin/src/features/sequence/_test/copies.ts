/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

// The copies fixture: an assembly of one chain under many operators (a band row standing for its copies), shared by
// the copies tests and the link's allocation case.

/**
 * One chain of `residues` alanines (CA only, a helix at 3 to 12 in the file) and an assembly of `copies` copies of it
 * (translations): a large assembly of one assignment.
 */
export function assemblyCif(copies: number, residues = 120): string {
  const l = ['data_ASM', '_entry.id ASM', 'loop_', '_entity.id', '_entity.type', '_entity.pdbx_description'];
  l.push("1 polymer 'coat protein'", 'loop_', '_entity_poly_seq.entity_id', '_entity_poly_seq.num');
  l.push('_entity_poly_seq.mon_id', '_entity_poly_seq.hetero');
  for (let i = 1; i <= residues; i++) l.push(`1 ${i} ALA n`);
  l.push('loop_', '_struct_conf.conf_type_id', '_struct_conf.id', '_struct_conf.beg_label_comp_id');
  l.push('_struct_conf.beg_label_asym_id', '_struct_conf.beg_label_seq_id', '_struct_conf.end_label_comp_id');
  l.push('_struct_conf.end_label_asym_id', '_struct_conf.end_label_seq_id');
  l.push('HELX_P HELX_P1 ALA A 3 ALA A 12', 'HELX_P HELX_P2 ALA A 40 ALA A 60');
  l.push('loop_', '_pdbx_struct_assembly.id', '_pdbx_struct_assembly.details', "1 'author_defined_assembly'");
  l.push('loop_', '_pdbx_struct_assembly_gen.assembly_id', '_pdbx_struct_assembly_gen.oper_expression');
  l.push('_pdbx_struct_assembly_gen.asym_id_list', `1 '(1-${copies})' A`);
  l.push('loop_', '_pdbx_struct_oper_list.id', '_pdbx_struct_oper_list.type');
  for (const k of ['1_1', '1_2', '1_3', '2_1', '2_2', '2_3', '3_1', '3_2', '3_3'])
    l.push(`_pdbx_struct_oper_list.matrix[${k[0]}][${k[2]}]`);
  for (const k of ['1', '2', '3']) l.push(`_pdbx_struct_oper_list.vector[${k}]`);
  for (let i = 1; i <= copies; i++) l.push(`${i} 'translation' 1 0 0 0 1 0 0 0 1 ${i * 50} 0 0`);
  l.push('loop_');
  for (const c of ['group_PDB', 'id', 'type_symbol', 'label_atom_id', 'label_comp_id', 'label_asym_id'])
    l.push(`_atom_site.${c}`);
  for (const c of ['label_entity_id', 'label_seq_id', 'Cartn_x', 'Cartn_y', 'Cartn_z', 'auth_asym_id', 'auth_seq_id'])
    l.push(`_atom_site.${c}`);
  l.push('_atom_site.pdbx_PDB_model_num');
  for (let i = 1; i <= residues; i++) l.push(`ATOM ${i} C CA ALA A 1 ${i} ${(i * 3.8).toFixed(1)} 0.0 0.0 A ${i} 1`);
  return `${l.join('\n')}\n`;
}

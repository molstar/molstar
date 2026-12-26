/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

// Small made-up entries whose residues have the two numbers a test needs (plugin › Selection, Structures change; Targets
// › Resolution, Numbering): a fusion's repeated numbers, numbers that run backwards, two chains with each other's
// letter, the same entry without some residues or atoms.

export interface NumberedChain {
  /** `label_asym_id`; `auth`: its author's (the same without one). */
  readonly label: string;
  readonly auth?: string;
  readonly residues: number;
  /** The author's number of the residue at `seq` (1-based); the same without it. */
  readonly number?: (seq: number) => number;
  readonly comp?: (seq: number) => string;
  /** Residues (by `seq`) the file has no atoms of. */
  readonly without?: readonly number[];
  readonly atoms?: readonly string[];
  /** Å from the first chain. */
  readonly y?: number;
}

export interface NumberedEntry {
  readonly id?: string;
  readonly chains: readonly NumberedChain[];
  /** Each model's chains, where they differ (default: one model, `chains`). */
  readonly models?: readonly (readonly NumberedChain[])[];
  /** Assemblies by id: the operators of each (1 the identity, n a move by 50(n - 1) Å along y). */
  readonly assemblies?: Readonly<Record<string, readonly number[]>>;
}

export function numberedCif({ id = 'NUM', chains, models = [chains], assemblies = {} }: NumberedEntry): string {
  const comp = (c: NumberedChain, i: number) => c.comp?.(i) ?? 'ALA';
  const l = [`data_${id}`, `_entry.id ${id}`, 'loop_', '_entity.id', '_entity.type'];
  chains.forEach((_, k) => l.push(`${k + 1} polymer`));
  l.push('loop_', '_entity_poly_seq.entity_id', '_entity_poly_seq.num', '_entity_poly_seq.mon_id');
  chains.forEach((c, k) => {
    for (let i = 1; i <= c.residues; i++) l.push(`${k + 1} ${i} ${comp(c, i)}`);
  });
  const gens = Object.entries(assemblies);
  if (gens.length) {
    l.push('loop_', '_pdbx_struct_assembly.id', '_pdbx_struct_assembly.details');
    for (const [a] of gens) l.push(`${a} author`);
    l.push('loop_', '_pdbx_struct_assembly_gen.assembly_id', '_pdbx_struct_assembly_gen.oper_expression');
    l.push('_pdbx_struct_assembly_gen.asym_id_list');
    for (const [a, ops] of gens) l.push(`${a} '${ops.join(',')}' ${chains.map((c) => c.label).join(',')}`);
    l.push('loop_', '_pdbx_struct_oper_list.id', '_pdbx_struct_oper_list.type');
    for (const i of [1, 2, 3]) for (const j of [1, 2, 3]) l.push(`_pdbx_struct_oper_list.matrix[${i}][${j}]`);
    for (const i of [1, 2, 3]) l.push(`_pdbx_struct_oper_list.vector[${i}]`);
    for (const op of [...new Set(gens.flatMap(([, ops]) => ops))].sort((a, b) => a - b))
      l.push(`${op} ${op === 1 ? "'identity operation'" : 'x'} 1 0 0 0 1 0 0 0 1 0 ${50 * (op - 1)} 0`);
  }
  l.push('loop_');
  for (const f of [
    'group_PDB',
    'id',
    'type_symbol',
    'label_atom_id',
    'label_comp_id',
    'label_asym_id',
    'label_entity_id',
    'label_seq_id',
    'Cartn_x',
    'Cartn_y',
    'Cartn_z',
    'auth_asym_id',
    'auth_seq_id',
    'pdbx_PDB_model_num',
  ])
    l.push(`_atom_site.${f}`);
  let serial = 0;
  models.forEach((of, m) =>
    of.forEach((c, k) => {
      for (let i = 1; i <= c.residues; i++) {
        if (c.without?.includes(i)) continue;
        (c.atoms ?? ['N', 'CA', 'C']).forEach((atom, a) => {
          const at = `${(i * 3.8 + a).toFixed(2)} ${(c.y ?? k * 10).toFixed(2)} ${a.toFixed(2)}`;
          l.push(
            `ATOM ${++serial} ${atom[0]} ${atom} ${comp(c, i)} ${c.label} ${k + 1} ${i} ${at} ${c.auth ?? c.label} ${c.number?.(i) ?? i} ${m + 1}`,
          );
        });
      }
    }),
  );
  return `${l.join('\n')}\n`;
}

/** 18 residues: the author's 1–6, a linker 101–106, 1–6 again. */
export const Fusion: NumberedChain = {
  label: 'A',
  residues: 18,
  number: (i) => (i <= 6 ? i : i <= 12 ? 94 + i : i - 12),
};
/** 12 residues the author numbers from 12 down to 1. */
export const Backwards: NumberedChain = { label: 'A', residues: 12, number: (i) => 13 - i };
/** The file's A is the author's B, and its B the author's A. */
export const Swapped: readonly NumberedChain[] = [
  { label: 'A', auth: 'B', residues: 12 },
  { label: 'B', auth: 'A', residues: 12, comp: () => 'GLY' },
];

/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

// The Struct* entries' fixtures: PDB assemblies made in code (no file read: the stories load them too) and RCSB PDB's
// answers in the service's shape (`rcsb_struct_symmetry` of data.rcsb.org's GraphQL), served by a recording port.

import { until } from '@molstar/test-harness/wait';
import { expect } from 'vitest';
import { Task } from '@molstar/core/task';
import { Asset, type AssetManager, DefaultAssetManager } from '@molstar/core/util/assets';
import type { DataType } from '@molstar/core/util/data-source';

/** A chain of the assembly: its label asym id, its entity (1, 2, …). */
type Chain = readonly [asym: string, entity: number];

/**
 * A PDB entry's mmCIF with one biological assembly (`author_and_software_defined_assembly`, the identity operator over
 * every chain): a few CA atoms a chain. `id` must be a PDB id (four characters) for RCSB PDB to annotate it.
 */
export function assemblyCif(id: string, chains: readonly Chain[], entities: readonly string[]): string {
  const lines = [
    `data_${id}`,
    `_entry.id ${id}`,
    'loop_',
    '_entity.id',
    '_entity.type',
    '_entity.pdbx_description',
    ...entities.map((d, i) => `${i + 1} polymer '${d}'`),
    'loop_',
    '_struct_asym.id',
    '_struct_asym.entity_id',
    ...chains.map(([asym, entity]) => `${asym} ${entity}`),
    '_pdbx_struct_assembly.id 1',
    '_pdbx_struct_assembly.details author_and_software_defined_assembly',
    '_pdbx_struct_assembly.method_details PISA',
    `_pdbx_struct_assembly.oligomeric_details ${chains.length === 4 ? 'tetrameric' : 'dimeric'}`,
    `_pdbx_struct_assembly.oligomeric_count ${chains.length}`,
    '_pdbx_struct_assembly_gen.assembly_id 1',
    '_pdbx_struct_assembly_gen.oper_expression 1',
    `_pdbx_struct_assembly_gen.asym_id_list ${chains.map(([a]) => a).join(',')}`,
    '_pdbx_struct_oper_list.id 1',
    "_pdbx_struct_oper_list.type 'identity operation'",
    '_pdbx_struct_oper_list.name 1_555',
    '_pdbx_struct_oper_list.symmetry_operation x,y,z',
    ...['1_1 1', '1_2 0', '1_3 0', '2_1 0', '2_2 1', '2_3 0', '3_1 0', '3_2 0', '3_3 1'].map((m) => {
      const [k, v] = m.split(' ');
      return `_pdbx_struct_oper_list.matrix[${k.replace('_', '][')}] ${v}`;
    }),
    ...['1', '2', '3'].map((k) => `_pdbx_struct_oper_list.vector[${k}] 0`),
    'loop_',
    ...['group_PDB', 'id', 'type_symbol', 'label_atom_id', 'label_comp_id', 'label_asym_id', 'label_entity_id']
      .concat(['label_seq_id', 'Cartn_x', 'Cartn_y', 'Cartn_z', 'auth_asym_id', 'auth_seq_id', 'pdbx_PDB_model_num'])
      .map((c) => `_atom_site.${c}`),
  ];
  let n = 0;
  chains.forEach(([asym, entity], c) => {
    for (let r = 1; r <= 3; r++) {
      n++;
      const x = (r * 3.8).toFixed(1);
      const y = (c * 10).toFixed(1);
      lines.push(`ATOM ${n} C CA ALA ${asym} ${entity} ${r} ${x} ${y} 0.0 ${asym} ${r} 1`);
    }
  });
  return `${lines.join('\n')}\n`;
}

/** 4HHB's assembly 1 in a few atoms: hemoglobin's two alpha (A, C) and two beta chains (B, D). */
export const hemoglobinCif = () =>
  assemblyCif(
    '4HHB',
    [
      ['A', 1],
      ['B', 2],
      ['C', 1],
      ['D', 2],
    ],
    ['Hemoglobin (deoxy) (alpha chain)', 'Hemoglobin (deoxy) (beta chain)'],
  );

/** A heterodimer RCSB PDB annotates with C1 only (two different chains: no rotation relates them). */
export const heterodimerCif = () =>
  assemblyCif(
    '1HET',
    [
      ['A', 1],
      ['B', 2],
    ],
    ['Heavy chain', 'Light chain'],
  );

const member = (asym: string) => ({ asym_id: asym, pdbx_struct_oper_list_ids: ['1'] });

/**
 * What data.rcsb.org answers for 4HHB's assembly 1 (`assembly.rcsb_struct_symmetry`): the global C2 (A2B2, the alpha
 * and beta pairs its clusters), a pseudo D2 (A4, the four chains one cluster), and a local C1.
 */
export const HemoglobinSymmetry = [
  {
    kind: 'Global Symmetry',
    oligomeric_state: 'Hetero 4-mer',
    stoichiometry: ['A2', 'B2'],
    symbol: 'C2',
    type: 'Cyclic',
    clusters: [
      { avg_rmsd: 0.3, members: [member('A'), member('C')] },
      { avg_rmsd: 0.3, members: [member('B'), member('D')] },
    ],
    rotation_axes: [{ order: 2, start: [0, 0, -25], end: [0, 0, 25] }],
  },
  {
    kind: 'Pseudo Symmetry',
    oligomeric_state: 'Homo 4-mer',
    stoichiometry: ['A4'],
    symbol: 'D2',
    type: 'Dihedral',
    clusters: [{ avg_rmsd: 1.2, members: [member('A'), member('B'), member('C'), member('D')] }],
    rotation_axes: [
      { order: 2, start: [0, 0, -25], end: [0, 0, 25] },
      { order: 2, start: [-25, 0, 0], end: [25, 0, 0] },
      { order: 2, start: [0, -25, 0], end: [0, 25, 0] },
    ],
  },
  {
    kind: 'Local Symmetry',
    oligomeric_state: 'Monomer',
    stoichiometry: ['A'],
    symbol: 'C1',
    type: 'Asymmetric',
    clusters: [{ members: [member('A')] }],
  },
];

/** What data.rcsb.org answers for an assembly with no symmetry but C1. */
export const AsymmetricSymmetry = [
  {
    kind: 'Global Symmetry',
    oligomeric_state: 'Hetero 2-mer',
    stoichiometry: ['A1', 'B1'],
    symbol: 'C1',
    type: 'Asymmetric',
    clusters: [{ members: [member('A')] }, { members: [member('B')] }],
  },
];

/** RCSB PDB's GraphQL endpoint (the extension's default service). */
export const RcsbGraphQl = 'https://data.rcsb.org/graphql';

/** The service's answer: the symmetries of the assembly asked for. */
export const rcsbAnswer = (symmetries: readonly object[]) =>
  JSON.stringify({ data: { assembly: { rcsb_struct_symmetry: symmetries } } });

/**
 * An assets port whose RCSB PDB answers `answer` only once released (`release()`), each read recorded (`reads`): what a
 * test removes or replaces a structure under, or asks twice meanwhile. Never the network.
 */
export function gatedAssets(answer: readonly object[]) {
  const reads: string[] = [];
  let open!: () => void;
  const gate = new Promise<void>((r) => (open = r));
  class GatedAssetManager extends DefaultAssetManager {
    override resolve<T extends DataType>(
      asset: Asset,
      type: T,
      options?: boolean | AssetManager.ResolveOptions,
    ): Task<Asset.Wrapper<T>> {
      if (!Asset.isUrl(asset)) return super.resolve(asset, type, options);
      reads.push(asset.url);
      const url = asset.url;
      return Task.create(`Read ${url}`, async (rt) => {
        const signal = typeof options === 'object' ? options.signal : undefined;
        await Promise.race([
          gate,
          new Promise((_, stop) => signal?.addEventListener('abort', () => stop(new Error('Aborted')))),
        ]);
        if (url !== RcsbGraphQl) throw new Error(`Not served: ${url}`);
        return super.resolve(Asset.File(new File([rcsbAnswer(answer)], 'graphql')), type, options).runInContext(rt);
      });
    }
  }
  return Object.assign(() => ({ manager: new GatedAssetManager() }), {
    reads,
    release: () => open(),
    /** Resolves when a read has reached the gate (a condition, not a count of turns). */
    reached: () => until(() => expect(reads.length).toBeGreaterThan(0)),
  });
}

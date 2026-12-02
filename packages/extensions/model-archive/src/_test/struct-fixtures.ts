/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

// The Struct* entries' fixtures: an AlphaFold DB model made in code (no file read: the stories load it too), with its
// pLDDT as a ModelCIF local metric, and AlphaFold DB's answers in the service's shape (the API's listing, the PAE
// JSON), served by a recording port: never the network.

import { until } from '@molstar/test-harness/wait';
import { expect } from 'vitest';
import { Task } from '@molstar/core/task';
import { Asset, type AssetManager, DefaultAssetManager } from '@molstar/core/util/assets';
import type { DataType } from '@molstar/core/util/data-source';

/** The model's chains: an id and a residue count each (`A` 6 residues by default). */
export type Chains = readonly (readonly [chain: string, residues: number])[];

/** A residue's pLDDT in the fixture: four bands over the chain (very high, confident, low, very low). */
export const plddtAt = (k: number) => [95, 80, 60, 40][k % 4];

/** The PAE in the fixture: `|i − j| + 1` Å (row i aligned, column j scored), 1 on the diagonal. */
export const paeAt = (i: number, j: number) => Math.abs(i - j) + 1;

/**
 * An AlphaFold DB model (`AF-<accession>-F1`, `_v<version>` in its header when given): a CA atom a residue, its pLDDT
 * in `ma_qa_metric_local` (and the B-factor), entity 1 a polymer over every chain.
 */
export function afdbCif(accession = 'P69905', chains: Chains = [['A', 6]], version?: number): string {
  const id = `AF-${accession}-F1`;
  const atoms: string[] = [];
  const local: string[] = [];
  let n = 0;
  let k = 0;
  for (const [chain, count] of chains) {
    for (let r = 1; r <= count; r++, k++) {
      n++;
      const x = (r * 3.8).toFixed(3);
      atoms.push(
        `ATOM ${n} C CA . ALA ${chain} 1 ${r} ? ${x} ${(k * 0.1).toFixed(3)} 0.000 1 ${plddtAt(k)} ${r} ${chain} 1`,
      );
      local.push(`${n} 1 ${chain} ${r} ALA 2 ${plddtAt(k)}`);
    }
  }
  return [
    `data_${id}${version ? `_v${version}` : ''}`,
    `_entry.id ${id}`,
    'loop_',
    '_entity.id',
    '_entity.type',
    '1 polymer',
    'loop_',
    ...['id', 'name', 'type', 'mode', 'software_group_id'].map((f) => `_ma_qa_metric.${f}`),
    '1 pLDDT pLDDT global .',
    '2 pLDDT pLDDT local .',
    'loop_',
    ...['group_PDB', 'id', 'type_symbol', 'label_atom_id', 'label_alt_id', 'label_comp_id', 'label_asym_id']
      .concat(['label_entity_id', 'label_seq_id', 'pdbx_PDB_ins_code', 'Cartn_x', 'Cartn_y', 'Cartn_z'])
      .concat(['occupancy', 'B_iso_or_equiv', 'auth_seq_id', 'auth_asym_id', 'pdbx_PDB_model_num'])
      .map((f) => `_atom_site.${f}`),
    ...atoms,
    'loop_',
    ...['ordinal_id', 'model_id', 'label_asym_id', 'label_seq_id', 'label_comp_id', 'metric_id', 'metric_value'].map(
      (f) => `_ma_qa_metric_local.${f}`,
    ),
    ...local.map((l) => l.replace(/^(\d+) 1 /, '$1 1 ')),
    '',
  ].join('\n');
}

/** The model's residue count (the PAE's size). */
export const residuesOf = (chains: Chains = [['A', 6]]) => chains.reduce((s, [, c]) => s + c, 0);

/** AlphaFold DB's PAE JSON for `size` residues (the current form: a list of one object). */
export function afdbPaeJson(size: number): string {
  const rows = Array.from({ length: size }, (_, i) => Array.from({ length: size }, (_, j) => paeAt(i, j)));
  return JSON.stringify([{ predicted_aligned_error: rows, max_predicted_aligned_error: size }]);
}

export const AfdbApi = (accession = 'P69905') => `https://alphafold.ebi.ac.uk/api/prediction/${accession}`;
export const AfdbPae = (accession = 'P69905', version = 6) =>
  `https://alphafold.ebi.ac.uk/files/AF-${accession}-F1-predicted_aligned_error_v${version}.json`;

/** The API's listing of an accession: one entry, its PAE at the conventional address. */
export const afdbApiJson = (accession = 'P69905', version = 6) =>
  JSON.stringify([{ entryId: `AF-${accession}-F1`, paeDocUrl: AfdbPae(accession, version), latestVersion: version }]);

/** What AlphaFold DB answers for a model of `size` residues: the listing and the PAE (none: it does not answer). */
export function afdbAnswers(size: number, accession = 'P69905') {
  return (url: string) =>
    url === AfdbApi(accession) ? afdbApiJson(accession) : url === AfdbPae(accession) ? afdbPaeJson(size) : undefined;
}

/**
 * An assets port whose answers come only once released (`release()`), each read recorded (`reads`): what a test
 * removes a structure under, or asks twice meanwhile. Never the network.
 */
export function gatedAssets(answer: (url: string) => string | undefined) {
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
        await gate;
        const body = answer(url);
        if (body === undefined) throw new Error(`Not served: ${url}`);
        return super.resolve(Asset.File(new File([body], 'answer')), type, options).runInContext(rt);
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

/**
 * A model's CIF without its confidence score (no `ma_qa_metric` loops, no `AF-` entry id: its header still names the
 * entry): nothing of the extension needed at load.
 */
export const withoutScore = (cif: string) =>
  cif
    .replace(/^_entry\.id AF-/m, '_entry.id model-')
    .replace(/loop_\n_ma_qa_metric\.id[\s\S]*?2 pLDDT pLDDT local \.\n/, '')
    .replace(/loop_\n_ma_qa_metric_local[\s\S]*$/, '\n');

/** A copy of a model's atoms as a second model (`pdbx_PDB_model_num` 2): a trajectory of two frames. */
export function twoModels(cif: string): string {
  const atoms = cif.split('\n').filter((l) => l.startsWith('ATOM '));
  const second = atoms.map((l) => l.replace(/ 1$/, ' 2'));
  return cif.replace(atoms[atoms.length - 1], `${atoms[atoms.length - 1]}\n${second.join('\n')}`);
}

/**
 * A ModelCIF with its own PAE metrics (`local-pairwise`, ids 3 and 4: "PAE" `paeAt`, "PAE rerun" twice it) over chain
 * A's `n` residues, beside its pLDDT.
 */
export function ownPaeCif(n = 6): string {
  const rows: string[] = [];
  let k = 0;
  for (const [id, scale] of [
    [3, 1],
    [4, 2],
  ])
    for (let i = 1; i <= n; i++)
      for (let j = 1; j <= n; j++) rows.push(`${++k} 1 A ${i} A ${j} ${id} ${scale * paeAt(i - 1, j - 1)}`);
  return afdbCif('Q0000', [['A', n]])
    .replace(/AF-Q0000-F1/g, 'ma-test-1')
    .replace(
      '2 pLDDT pLDDT local .',
      "2 pLDDT pLDDT local .\n3 PAE PAE local-pairwise .\n4 'PAE rerun' PAE local-pairwise .",
    )
    .concat(
      [
        'loop_',
        ...['ordinal_id', 'model_id', 'label_asym_id_1', 'label_seq_id_1', 'label_asym_id_2', 'label_seq_id_2']
          .concat(['metric_id', 'metric_value'])
          .map((f) => `_ma_qa_metric_local_pairwise.${f}`),
        ...rows,
        '',
      ].join('\n'),
    );
}

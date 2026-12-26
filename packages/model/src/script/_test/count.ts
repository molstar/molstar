/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

import { readFileSync } from 'node:fs';
import { SyncRuntimeContext } from '@molstar/core/task/execution/synchronous';
import type { Script as ScriptLanguage } from '@molstar/core/util/script';
import { CIF, type CifBlock } from '@molstar/io/reader/cif';
import { compileScript } from '@molstar/struct-query-language/compile';
import type { TranspileOptions } from '@molstar/struct-query-language/transpilers/transpiler';
import { trajectoryFromMmCIF } from '../../formats/structure/mmcif.js';
import { Structure, StructureSelection } from '../../model/structure.js';
import { SecondaryStructureProvider } from '../../props/computed/secondary-structure.js';
import { Script } from '../script.js';

// What a selection text should select, counted without MolQL: a test over the file's own `atom_site` rows, its secondary
// structure from the file's own records. A language's table (vmd-counts, jmol-counts) holds both sides against it.

/** An `atom_site` row. */
export interface Row {
  readonly index: number;
  readonly serial: number;
  readonly name: string;
  readonly element: string;
  readonly resname: string;
  readonly chain: string;
  readonly resid: number;
  readonly insertion: string;
  readonly beta: number;
  readonly at: readonly [number, number, number];
  /** One residue of the file. */
  readonly residue: string;
  readonly protein: boolean;
  readonly water: boolean;
  /** What the file's records say of its residue. */
  readonly ss: {
    readonly helix: boolean;
    readonly alpha: boolean;
    readonly ten: boolean;
    readonly turn: boolean;
    readonly sheet: boolean;
  };
}

export interface CountedFile {
  readonly rows: readonly Row[];
  readonly structure: Structure;
}

const examples = new URL('../../../../../data/examples/', import.meta.url);

/** The ranges of a category's records: a residue key's label chain and number in one. */
function rangesOf(block: CifBlock, category: string, keep: (row: number) => boolean) {
  const c = block.categories[category];
  const out: { chain: string; from: number; to: number }[] = [];
  for (let i = 0; i < (c?.rowCount ?? 0); i++) {
    if (!keep(i)) continue;
    out.push({
      chain: c.getField('beg_label_asym_id')!.str(i),
      from: c.getField('beg_label_seq_id')!.int(i),
      to: c.getField('end_label_seq_id')!.int(i),
    });
  }
  return (chain: string, seq: number) => out.some((r) => r.chain === chain && seq >= r.from && seq <= r.to);
}

function rowsOf(block: CifBlock): Row[] {
  const site = block.categories.atom_site;
  const field = (name: string) => site.getField(name)!;
  const type = (i: number) => block.categories.struct_conf.getField('conf_type_id')!.str(i);
  // the helix class of the PDB format (1: right-handed alpha), where the file gives one
  const helixClass = (i: number) =>
    block.categories.struct_conf.getField('pdbx_PDB_helix_class')?.str(i) || (/_AL_/.test(type(i)) ? '1' : '');
  const helix = rangesOf(block, 'struct_conf', (i) => type(i).startsWith('HELX'));
  const alpha = rangesOf(block, 'struct_conf', (i) => type(i).startsWith('HELX') && helixClass(i) === '1');
  const ten = rangesOf(block, 'struct_conf', (i) => helixClass(i) === '5' || /_3T_/.test(type(i)));
  const turn = rangesOf(block, 'struct_conf', (i) => type(i).startsWith('TURN'));
  const sheet = rangesOf(block, 'struct_sheet_range', () => true);

  const draft: Row[] = [];
  const atoms = new Map<string, Set<string>>();
  for (let i = 0; i < site.rowCount; i++) {
    const label = field('label_asym_id').str(i);
    const seq = field('label_seq_id').int(i);
    const polymer = !!field('label_seq_id').str(i);
    const resid = field('auth_seq_id').int(i);
    const insertion = field('pdbx_PDB_ins_code').str(i);
    const residue = `${label}|${resid}|${insertion}|${seq}`;
    const name = field('label_atom_id').str(i);
    if (!atoms.has(residue)) atoms.set(residue, new Set());
    atoms.get(residue)!.add(name);
    const resname = field('auth_comp_id').str(i);
    draft.push({
      index: i,
      serial: field('id').int(i),
      name,
      element: field('type_symbol').str(i).toUpperCase(),
      resname,
      chain: field('auth_asym_id').str(i),
      resid,
      insertion,
      beta: field('B_iso_or_equiv').float(i),
      at: [field('Cartn_x').float(i), field('Cartn_y').float(i), field('Cartn_z').float(i)],
      residue,
      protein: false,
      water: resname === 'HOH',
      ss: {
        helix: polymer && helix(label, seq),
        alpha: polymer && alpha(label, seq),
        ten: polymer && ten(label, seq),
        turn: polymer && turn(label, seq),
        sheet: polymer && sheet(label, seq),
      },
    });
  }
  return draft.map((r) => ({
    ...r,
    protein: ['C', 'N', 'CA', 'O'].every((n) => atoms.get(r.residue)!.has(n)),
  }));
}

/** An example file: its rows, and the structure the selections are run on, its secondary structure attached. */
export async function countedFile(name: string): Promise<CountedFile> {
  const data = readFileSync(new URL(name, examples));
  return counted(name.endsWith('.bcif') ? data : data.toString('utf8'));
}

/** The same of a file's content: mmCIF text, or BinaryCIF. */
export async function counted(data: string | Uint8Array): Promise<CountedFile> {
  const parsed = await (typeof data === 'string'
    ? CIF.parseText(data)
    : CIF.parseBinary(data as Uint8Array<ArrayBuffer>)
  ).run();
  if (parsed.isError) throw new Error(parsed.message);
  const block = parsed.result.blocks[0];
  const trajectory = await trajectoryFromMmCIF(block).run();
  const structure = Structure.ofModel(trajectory.representative);
  await SecondaryStructureProvider.attach({ runtime: SyncRuntimeContext, assetManager: undefined as never }, structure);
  return { rows: rowsOf(block), structure };
}

export type Counts = [atoms: number, residues: number];

/** How many rows, and in how many residues. */
export function countRows(file: CountedFile, test: (row: Row) => boolean): Counts {
  const rows = file.rows.filter(test);
  return [rows.length, new Set(rows.map((r) => r.residue)).size];
}

export const near = (a: Row, others: readonly Row[], distance: number) =>
  others.some(({ at }) => (at[0] - a.at[0]) ** 2 + (at[1] - a.at[1]) ** 2 + (at[2] - a.at[2]) ** 2 <= distance ** 2);

/** What a text selects, as the languages read it. */
export function countText(
  file: CountedFile,
  language: ScriptLanguage['language'] | 'chimerax',
  text: string,
  options?: TranspileOptions,
): Counts {
  const selection = Script.getStructureSelection(compileScript(language, text, options), file.structure);
  const s = StructureSelection.unionStructure(selection);
  return [s.elementCount, s.atomicResidueCount];
}

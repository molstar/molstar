/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

// Makes app/1bna.bcif, the page's structure, of the repository's copy of PDB 1BNA: only the tables a picture is drawn
// from, as BinaryCIF. A page that has to be quick reads no more than it shows.
// node scripts/helix.mjs

import { readFile, writeFile } from 'node:fs/promises';
import { gzipSync } from 'node:zlib';
import { CIF, getCifFieldType } from '@molstar/io/reader/cif';
import { CifWriter } from '@molstar/io/writer/cif';

const Source = new URL('../../../data/examples/1bna_confal_pyramids.cif', import.meta.url);
const Out = new URL('../app/1bna.bcif', import.meta.url);
/** What it is, its chains and their letters, its atoms. */
const Tables = [
  'entry',
  'struct',
  'entity',
  'entity_poly',
  'entity_poly_seq',
  'struct_asym',
  'chem_comp',
  'cell',
  'symmetry',
  'pdbx_struct_assembly',
  'pdbx_struct_assembly_gen',
  'pdbx_struct_oper_list',
  'atom_site',
];

const parsed = await CIF.parseText(await readFile(Source, 'utf8')).run();
if (parsed.isError) throw new Error(parsed.toString());
const block = parsed.result.blocks[0];

const { Str, Int, Float } = CifWriter.Field.Type;
function fieldOf(name, field) {
  const { valueKind } = field;
  const type = getCifFieldType(field)['@type'];
  if (type === 'str') return { name, type: Str, value: field.str, valueKind };
  if (type === 'int') return { name, type: Int, value: field.int, valueKind };
  return { name, type: Float, value: field.float, valueKind };
}

const encoder = CifWriter.createEncoder({ binary: true, encoderName: 'mol*' });
encoder.startDataBlock('1BNA');
for (const name of Tables) {
  const table = block.categories[name];
  if (!table) throw new Error(`${Source}: no ${name}`);
  const fields = table.fieldNames.map((f) => fieldOf(f, table.getField(f)));
  encoder.writeCategory({
    name,
    instance: () => CifWriter.categoryInstance(fields, { data: table, rowCount: table.rowCount }),
  });
}
encoder.encode();
const bytes = encoder.getData();
await writeFile(Out, bytes);
console.log(`1bna.bcif: ${bytes.length} bytes, ${gzipSync(bytes).length} gzipped`);

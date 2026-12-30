/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

// Makes `app/variants.json`: the single amino acid changes that UniProt lists for p53, by position, and how far each
// position is from the DNA in PDB 1TUP (chain B, the nearest two atoms; hydrogens are not in the file).
// node scripts/variants.mjs

import { writeFile } from 'node:fs/promises';

const Structure = '1TUP';
const Chain = 'B';
const get = async (url) => {
  const r = await fetch(url);
  if (!r.ok) throw new Error(`${url} answered ${r.status}`);
  return r;
};

const entry = await (await get('https://rest.uniprot.org/uniprotkb/P04637.json')).json();
const cif = await (await get(`https://files.rcsb.org/download/${Structure}.cif`)).text();

const columns = [];
const atoms = [];
for (const line of cif.split('\n')) {
  if (line.startsWith('_atom_site.')) columns.push(line.trim().split('.')[1]);
  else if (line.startsWith('ATOM')) {
    const cells = line.trim().split(/\s+/);
    atoms.push(Object.fromEntries(columns.map((c, i) => [c, cells[i]])));
  }
}
const at = (a) => [a.Cartn_x, a.Cartn_y, a.Cartn_z].map(Number);
const dna = atoms.filter((a) => /^D[ACGT]$/.test(a.auth_comp_id)).map(at);

const positions = new Map();
for (const a of atoms) {
  if (a.auth_asym_id !== Chain) continue;
  const n = Number(a.auth_seq_id);
  const p = positions.get(n) ?? { n, name: a.auth_comp_id, dna: Infinity, seen: new Set(), families: new Set() };
  positions.set(n, p);
  const here = at(a);
  for (const there of dna) p.dna = Math.min(p.dna, Math.hypot(...here.map((x, i) => x - there[i])));
}

for (const f of entry.features) {
  const { start, end } = f.location;
  const { originalSequence: from, alternativeSequences: to } = f.alternativeSequence ?? {};
  if (f.type !== 'Natural variant' || start.value !== end.value || from?.length !== 1) continue;
  if (to?.length !== 1 || to[0].length !== 1) continue;
  const p = positions.get(start.value);
  p?.seen.add(to[0]);
  // "in LFS; germline mutation": seen in families with Li-Fraumeni syndrome
  if (/\bin LFS\b/.test(f.description)) p?.families.add(to[0]);
}

const letters = (set) => [...set].sort().join('');
const rows = [...positions.values()]
  .sort((a, b) => a.n - b.n)
  .map((p) => ({ ...p, dna: Number(p.dna.toFixed(1)), seen: letters(p.seen), families: letters(p.families) }));
const zinc = entry.features
  .filter((f) => f.type === 'Binding site' && f.ligand?.name === 'Zn(2+)')
  .map((f) => f.location.start.value);

await writeFile(
  new URL('../app/variants.json', import.meta.url),
  `{
  "uniprot": ${JSON.stringify({ entry: 'P04637', version: entry.entryAudit.entryVersion })},
  "zinc": ${JSON.stringify(zinc)},
  "positions": [
    ${rows.map((r) => JSON.stringify(r)).join(',\n    ')}
  ]
}
`,
);
console.log(`${rows.length} positions, ${rows.reduce((n, r) => n + r.seen.length, 0)} changes`);

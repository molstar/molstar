/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

import { readFileSync } from 'node:fs';
import { describe, expect, it } from 'vitest';
import { CIF } from '@molstar/io/reader/cif';
import { parsePDB } from '@molstar/io/reader/pdb/parser';
import { trajectoryFromMmCIF } from '@molstar/model/formats/structure/mmcif';
import { trajectoryFromPDB } from '@molstar/model/formats/structure/pdb';
import { Structure } from '@molstar/model/model/structure';
import { to_pdb } from '../pdb.js';

// `to_pdb` (src/pdb.ts) on structures read from files, no viewer: 1CBS (a protein and its retinoic acid, REA) and a
// small chain with a modified residue (MSE). The records, their columns, TER and what the columns cannot hold.

async function fromCif(text: string) {
  const parsed = await CIF.parse(text).run();
  if (parsed.isError) throw new Error(parsed.message);
  const trajectory = await trajectoryFromMmCIF(parsed.result.blocks[0], parsed.result).run();
  return Structure.ofModel(trajectory.representative);
}

async function fromPdb(text: string) {
  const parsed = await parsePDB(text, 'test').run();
  if (parsed.isError) throw new Error(parsed.message);
  return Structure.ofModel((await trajectoryFromPDB(parsed.result).run()).representative);
}

const cbs = () => readFileSync(new URL('../../../../../data/examples/1cbs_updated.cif', import.meta.url), 'utf8');

const atom = (rec: string, i: number, name: string, res: string, seq: number, x: number, el: string) =>
  `${rec.padEnd(6)}${String(i).padStart(5)}  ${name.padEnd(3)} ${res} A${String(seq).padStart(4)}    ${x.toFixed(3).padStart(8)}${'0.000'.padStart(8)}${'0.000'.padStart(8)}  1.00 10.00           ${el}`;

/** Five residues of chain A, the third a modified one (MSE, a HETATM); `x0` the first atom's x. */
function chainWithMse(x0?: number) {
  const residues = [
    ['ATOM', 'ALA'],
    ['ATOM', 'ALA'],
    ['HETATM', 'MSE'],
    ['ATOM', 'ALA'],
    ['ATOM', 'ALA'],
  ];
  const lines: string[] = [];
  residues.forEach(([rec, res], r) => {
    for (const [k, [name, el]] of [
      ['N', 'N'],
      ['CA', 'C'],
      ['C', 'C'],
    ].entries()) {
      const x = r === 0 && k === 0 && x0 !== undefined ? x0 : r * 3.8 + k * 1.3;
      lines.push(atom(rec, r * 3 + k + 1, name, res, r + 1, x, el));
    }
  });
  return [...lines, 'END', ''].join('\n');
}

describe('to_pdb', () => {
  it('writes records in their columns, ligands after a TER, and reads back with every atom', async () => {
    const s = await fromCif(cbs());
    const { text, warnings } = to_pdb(s);
    const lines = text.split('\n');
    const first = lines[0];
    expect(first.startsWith('ATOM      1  N   PRO A   1')).toBe(true);
    expect(first.length).toBe(80);
    expect(first.slice(76, 78)).toBe(' N');
    const ter = lines.findIndex((l) => l.startsWith('TER'));
    expect(lines[ter - 1].startsWith('ATOM')).toBe(true);
    expect(lines.slice(ter + 1).some((l) => l.startsWith('HETATM') && l.slice(17, 20) === 'REA')).toBe(true);
    expect(lines.at(-2)).toBe('END');
    expect(warnings).toEqual([]);

    const back = await fromPdb(text);
    expect(back.elementCount).toBe(s.elementCount);
  });

  it('keeps a modified residue (a HETATM) inside its chain: one TER, after the last residue', async () => {
    const { text, warnings } = to_pdb(await fromPdb(chainWithMse()));
    const out = text.split('\n');
    expect(out.filter((l) => l.startsWith('TER'))).toHaveLength(1);
    expect(out.findIndex((l) => l.startsWith('TER'))).toBe(out.findIndex((l) => l === 'END') - 1);
    expect(out.some((l) => l.startsWith('HETATM') && l.slice(17, 20) === 'MSE')).toBe(true);
    expect(warnings).toEqual([]);
  });

  it('says a coordinate the columns cannot hold', async () => {
    const { warnings } = to_pdb(await fromPdb(chainWithMse(-1234.567)));
    expect(warnings.join(' ')).toMatch(/did not fit.*mmCIF/);
  });
});

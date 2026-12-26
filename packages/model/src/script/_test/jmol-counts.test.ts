/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

import { beforeAll, describe, expect, it } from 'vitest';
import { compileScript } from '@molstar/struct-query-language/compile';
import { Keywords as jmol } from '@molstar/struct-query-language/transpilers/jmol/symbols';
import { Keywords as pymol } from '@molstar/struct-query-language/transpilers/pymol/symbols';
import { Keywords as vmd } from '@molstar/struct-query-language/transpilers/vmd/symbols';
import { type CountedFile, countedFile, countRows, countText, near, type Row } from './count.js';

// Jmol's selections against a count over the file's rows (count.ts).

let cbs: CountedFile;
let tup: CountedFile;
beforeAll(async () => {
  cbs = await countedFile('1cbs_updated.cif');
  tup = await countedFile('1tup.bcif');
});

type Test = (r: Row, rows: readonly Row[]) => boolean;

const waters = (r: Row) => r.water || ['REA', 'ZN'].includes(r.resname);
const none: Test = (r) => !waters(r) && !r.ss.helix && !r.ss.sheet && !r.ss.turn;

describe('what a Jmol selection selects', () => {
  it.each<[text: string, test: Test]>([
    ['helix', (r) => r.ss.helix],
    ['sheet', (r) => r.ss.sheet],
    ['turn', (r) => r.ss.turn],
    ['helixalpha', (r) => r.ss.alpha],
    ['helix310', (r) => r.ss.ten],
    ['helixpi', () => false],
    ['structure = 3', (r) => r.ss.helix],
    ['structure = "helix"', (r) => r.ss.helix],
    ["structure = 'sheet'", (r) => r.ss.sheet],
    ['structure != 3', (r) => !r.ss.helix],
    ['structure = 0', none],
    ['structure = "none"', none],
    ['substructure = 7', (r) => r.ss.ten],
    [
      'within(5,[REA])',
      (r, rows) =>
        near(
          r,
          rows.filter((x) => x.resname === 'REA'),
          5,
        ),
    ],
    [
      'within(4.5, [REA])',
      (r, rows) =>
        near(
          r,
          rows.filter((x) => x.resname === 'REA'),
          4.5,
        ),
    ],
    ['not(protein)', (r) => !r.protein],
    ['resno > 10 and resno < 20', (r) => r.resid > 10 && r.resid < 20],
    // 0 is a residue's number, not none given
    ['0', (r) => r.resid === 0],
    ['0:A', (r) => r.resid === 0 && r.chain === 'A'],
    ['45', (r) => r.resid === 45],
    // text in quotes: any case, `*` and `?` for letters left open; LIKE minds the case
    ['chain = "A"', (r) => r.chain === 'A'],
    ["chain = 'A' and group = 'LYS'", (r) => r.chain === 'A' && r.resname === 'LYS'],
    ['group = "lys"', (r) => r.resname === 'LYS'],
    ['group != "LYS"', (r) => r.resname !== 'LYS'],
    ['atomname = "C*"', (r) => r.name.startsWith('C')],
    ['atomname = "?A"', (r) => /^.?A$/.test(r.name)],
    ['atomname LIKE "C*"', (r) => r.name.startsWith('C')],
    ['atomname LIKE "c*"', () => false],
    ['element = "C"', (r) => r.element === 'C'],
    ['resno = "45"', (r) => r.resid === 45],
    ['nucleic', (r) => ['DA', 'DC', 'DG', 'DT'].includes(r.resname)],
    ['dna', (r) => ['DA', 'DC', 'DG', 'DT'].includes(r.resname)],
    ['purine', (r) => ['DA', 'DG'].includes(r.resname)],
  ])('%s', (text, test) => {
    const right = [cbs, tup].map((f) => countRows(f, (r) => test(r, f.rows)));
    expect([text, ...[cbs, tup].map((f) => countText(f, 'jmol', text))]).toEqual([text, ...right]);
  });

  it('connected is what has a bond', () => {
    expect(countText(cbs, 'jmol', 'connected')).toEqual([1113, 138]);
  });

  it('every word of the three languages runs on both files', () => {
    const failed: string[] = [];
    for (const [language, words] of [
      ['jmol', jmol],
      ['pymol', pymol],
      ['vmd', vmd],
    ] as const) {
      for (const word of words) {
        for (const f of [cbs, tup]) {
          try {
            countText(f, language, word);
          } catch (e) {
            if (!/not (yet )?supported|is not read/.test(`${e}`)) failed.push(`${language} ${word}: ${e}`);
          }
        }
      }
    }
    expect(failed).toEqual([]);
  });

  it.each<[text: string, says: RegExp]>([
    ['chain foo', /write chain = foo$/],
    ['ALA and altloc foo', /write altloc = foo$/],
    ['atomName 5', /write atomName = 5$/],
    ['(atomno', /'atomno' is not supported/],
    ['(resno', /'resno' needs a comparison: write resno = 100/],
    ['resno >', /'resno' needs a value after '>'/],
    ['not', /'not' needs a selection after it: write not GLY/],
    ['ALA and not', /'not' needs a selection after it/],
    ['or', /'or' needs a selection before it/],
    ['(ALA', /a '\)' is missing at its end/],
    ['ALA)', /at line 1 column 4: there is a '\)' without its '\('/],
    ['protein GLY', /join conditions with 'and' or 'or'/],
    ['within(5', /write within\(5, \[HEM\]\)/],
    ['within(chain, [REA])', /write within\(5, \[HEM\]\)/],
    ['protien', /Did you mean 'protein'\?/],
    ['not water', /write HOH/],
  ])('%s says what to write', (text, says) => {
    expect(() => compileScript('jmol', text)).toThrow(says);
    expect(() => compileScript('jmol', text)).not.toThrow(/\[object|\(\?|expected/);
  });

  it('a residue named as a word that joins goes in brackets', () => {
    expect(countText(cbs, 'jmol', '[AND]')).toEqual([0, 0]);
  });

  it('a comparison that has no meaning is an error', () => {
    expect(() => compileScript('jmol', 'structure LIKE "h*"')).toThrow(/compared with = or !=/);
    expect(() => compileScript('jmol', 'chain > "A"')).toThrow(/compared with =, != or LIKE/);
    expect(() => compileScript('jmol', '60-45')).toThrow(/write 45-60/);
  });

  it('a structure that is none is an error', () => {
    expect(() => compileScript('jmol', 'structure = 42')).toThrow(/'42' is not a structure/);
    expect(() => compileScript('jmol', 'structure = "dna"')).toThrow(/not yet supported/);
  });
});

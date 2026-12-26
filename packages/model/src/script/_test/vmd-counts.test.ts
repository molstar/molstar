/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

import { beforeAll, describe, expect, it } from 'vitest';
import { compileScript } from '@molstar/struct-query-language/compile';
import { type CountedFile, countedFile, countRows, countText, near, type Row } from './count.js';

// VMD's selections against a count over the file's rows (count.ts). 1CBS: a protein chain, REA, waters; 1TUP: three
// protein chains on DNA, with zincs.

let cbs: CountedFile;
let tup: CountedFile;
beforeAll(async () => {
  cbs = await countedFile('1cbs_updated.cif');
  tup = await countedFile('1tup.bcif');
});

type Test = (r: Row, rows: readonly Row[]) => boolean;
type Entry = [text: string, test: Test];

const residuesOf = (rows: readonly Row[], test: (r: Row) => boolean) =>
  new Set(rows.filter(test).map((r) => r.residue));
const { helix, sheet, coil }: Record<string, Test> = {
  helix: (r) => r.ss.helix,
  sheet: (r) => r.ss.sheet,
  coil: (r) => r.protein && !r.ss.helix && !r.ss.sheet && !r.ss.turn,
};

const nothing: Test = () => false;
const nearCA: Test = (r, rows) =>
  r.water &&
  near(
    r,
    rows.filter((x) => x.protein && x.name === 'CA'),
    5,
  );

const table: Entry[] = [
  // names, listed: atoms and residues named as VMD's words (`cg`, `all`) are values there
  ['name CA', (r) => r.name === 'CA'],
  ['name CB CG', (r) => r.name === 'CB' || r.name === 'CG'],
  ['name CG', (r) => r.name === 'CG'],
  ["name 'CG' 'CB'", (r) => r.name === 'CB' || r.name === 'CG'],
  ['name CG and resname LYS', (r) => r.name === 'CG' && r.resname === 'LYS'],
  ['name CG AND resname LYS', (r) => r.name === 'CG' && r.resname === 'LYS'],
  ['name CG OR resname LYS', (r) => r.name === 'CG' || r.resname === 'LYS'],
  ['name CG resname LYS', (r) => r.name === 'CG' && r.resname === 'LYS'],
  ['resname GLU ALL', (r) => r.resname === 'GLU'],
  ['resname ZN', (r) => r.resname === 'ZN'],
  ['element ZN', (r) => r.element === 'ZN'],
  ['chain X', nothing],
  ["name O5'", (r) => r.name === "O5'"],
  ["name O5' and chain E", (r) => r.name === "O5'" && r.chain === 'E'],
  // the property says what a value is: a chain's is text, a number's a number
  ['chain E 1', (r) => r.chain === 'E'],
  ['resname 017 2AN', nothing],
  ['name 1HB', nothing],
  ['resid "45"', (r) => r.resid === 45],
  ["resid '45' 46", (r) => r.resid === 45 || r.resid === 46],
  ['resid 45 to 47 50', (r) => (r.resid >= 45 && r.resid <= 47) || r.resid === 50],
  ['resname ALA to CYS TYR', (r) => (r.resname >= 'ALA' && r.resname <= 'CYS') || r.resname === 'TYR'],
  ['chain A and resid 45 to 60', (r) => r.chain === 'A' && r.resid >= 45 && r.resid <= 60],
  // double quotes are a pattern over the whole value
  ['name "C.*"', (r) => /^C.*$/.test(r.name)],
  ['name =~ "C.*"', (r) => /^C.*$/.test(r.name)],
  ['name = "C.*"', (r) => /^C.*$/.test(r.name)],
  ['name != "C.*"', (r) => !/^C.*$/.test(r.name)],
  ['resname "A.*"', (r) => /^A.*$/.test(r.resname)],
  ['resname "ALA|GLY" LYS', (r) => ['ALA', 'GLY', 'LYS'].includes(r.resname)],
  ['name "C[AB]"', (r) => r.name === 'CA' || r.name === 'CB'],
  ['not hydrogen and name "[^C].*"', (r) => !/^C/.test(r.name)],
  // an index is from 0, a serial from 1
  ['index 0', (r) => r.index === 0],
  ['index 5', (r) => r.index === 5],
  ['index 0 to 9', (r) => r.index < 10],
  ['index < 10', (r) => r.index < 10],
  ['serial 1 to 10', (r) => r.serial <= 10],
  // the same residue is that residue, the same resid its number in any chain
  [
    'same residue as (chain B and resid 100)',
    (r, rows) => residuesOf(rows, (x) => x.chain === 'B' && x.resid === 100).has(r.residue),
  ],
  ['SAME RESID AS (chain B and resid 100)', (r, rows) => r.resid === 100 && rows.some((x) => x.chain === 'B')],
  [
    'same residue as within 5 of resname REA',
    (r, rows) => {
      const rea = rows.filter((x) => x.resname === 'REA');
      return rows.some((x) => x.residue === r.residue && near(x, rea, 5));
    },
  ],
  [
    'same residue as within 4 of resname "ZN"',
    (r, rows) => {
      const zn = rows.filter((x) => x.resname === 'ZN');
      return rows.some((x) => x.residue === r.residue && near(x, zn, 4));
    },
  ],
  [
    'not within 5 of resname REA',
    (r, rows) =>
      !near(
        r,
        rows.filter((x) => x.resname === 'REA'),
        5,
      ),
  ],
  // `within … of` and `same … as` take all to their right, and so does a word right before a selection (AtomParser.y)
  ['water within 5 of protein and name CA', nearCA],
  ['water within 5 of (protein and name CA)', nearCA],
  ['water and within 5 of protein and name CA', nearCA],
  [
    '(water within 5 of protein) and name O',
    (r, rows) =>
      r.water &&
      near(
        r,
        rows.filter((x) => x.protein),
        5,
      ),
  ],
  [
    'not within 5 of protein and name CA',
    (r, rows) =>
      !near(
        r,
        rows.filter((x) => x.protein && x.name === 'CA'),
        5,
      ),
  ],
  [
    'protein within 5 of resname REA or water',
    (r, rows) =>
      r.protein &&
      near(
        r,
        rows.filter((x) => x.resname === 'REA' || x.water),
        5,
      ),
  ],
  [
    'same residue as name CA and resid 45',
    (r, rows) => residuesOf(rows, (x) => x.name === 'CA' && x.resid === 45).has(r.residue),
  ],
  ['protein name CA or water', (r) => r.protein && r.name === 'CA'],
  ['not protein and resname REA', (r) => !r.protein && r.resname === 'REA'],
  ['name CA or name CB and resname LYS', (r) => r.name === 'CA' || (r.name === 'CB' && r.resname === 'LYS')],
  // arithmetic: a power, a remainder, a sign (the tightest)
  ['x^2 < 100', (r) => r.at[0] ** 2 < 100],
  ['x**2 < 100', (r) => r.at[0] ** 2 < 100],
  ['-x^2 < 100', (r) => r.at[0] ** 2 < 100],
  ['resid % 2 = 0', (r) => r.resid % 2 === 0],
  ['-x < 5', (r) => -r.at[0] < 5],
  // secondary structure, by VMD's letters
  ['helix', helix],
  ['sheet', sheet],
  ['coil', coil],
  ['structure C', coil],
  ['structure H', (r) => r.ss.alpha],
  ['structure = "H"', (r) => r.ss.alpha],
  ["structure 'H'", (r) => r.ss.alpha],
  ['structure "[HE]"', (r) => r.ss.alpha || r.ss.sheet],
  ['structure E', sheet],
  ['structure H E', (r) => r.ss.alpha || r.ss.sheet],
  ['structure H C', (r) => r.ss.alpha || coil(r, [])],
  ['structure G', (r) => r.ss.ten],
  ['helix_3_10', (r) => r.ss.ten],
  ['structure I', nothing],
  ['structure B', nothing],
  ['structure T', (r) => r.ss.turn],
  // the rest, as read before
  ['protein', (r) => r.protein],
  ['water', (r) => r.water],
  ['noh', () => true],
  ['protein and noh', (r) => r.protein],
  ['not(protein)', (r) => !r.protein],
  ['beta > 30', (r) => r.beta > 30],
  ['X < 10 and x > 0', (r) => r.at[0] < 10 && r.at[0] > 0],
  ['(x - 5) * 2 < 10', (r) => (r.at[0] - 5) * 2 < 10],
];

describe('what a VMD selection selects', () => {
  it.each(table)('%s', (text, test) => {
    const right = [cbs, tup].map((f) => countRows(f, (r) => test(r, f.rows)));
    // a row that selects nothing says so
    if (test !== nothing) expect(right[0][0] + right[1][0]).toBeGreaterThan(0);
    expect([text, ...[cbs, tup].map((f) => countText(f, 'vmd', text))]).toEqual([text, ...right]);
  });

  it('the count itself: what the files are known to hold', () => {
    const counts = (test: Test) => [cbs, tup].map((f) => countRows(f, (r) => test(r, f.rows)));
    expect(counts(() => true)).toEqual([
      [1213, 238],
      [5828, 1014],
    ]);
    expect(counts((r) => r.protein)).toEqual([
      [1091, 137],
      [4586, 585],
    ]);
    expect(counts(helix)).toEqual([
      [169, 22],
      [575, 69],
    ]);
    expect(counts(sheet)).toEqual([
      [624, 75],
      [1671, 200],
    ]);
  });

  it('a chain is text: one named 1 is found', () => {
    expect(JSON.stringify(compileScript('vmd', 'chain 1'))).toContain('"1"');
    expect(countText(cbs, 'vmd', 'chain 1')).toEqual([0, 0]);
  });

  it('counts bonds: bonded is what has one', () => {
    const [atoms] = countText(cbs, 'vmd', 'bonded');
    expect(atoms).toBe(1113);
    expect(countText(cbs, 'vmd', 'numbonds > 0')[0]).toBe(atoms);
    expect(countText(cbs, 'vmd', 'numbonds 1')[0] + countText(cbs, 'vmd', 'numbonds > 1')[0]).toBe(atoms);
  });

  it('an insertion code is a value of its own', async () => {
    const ins = await countedFile('ins1.cif');
    for (const code of ['A', 'B']) {
      expect(countText(ins, 'vmd', `resid 52 and insertion ${code}`)).toEqual(
        countRows(ins, (r) => r.resid === 52 && r.insertion === code),
      );
    }
    expect(countRows(ins, (r) => r.resid === 52)).toEqual(countText(ins, 'vmd', 'resid 52'));
  });
});

describe('a VMD selection that is not read says what to write', () => {
  const refused = (text: string) => {
    try {
      compileScript('vmd', text);
    } catch (e) {
      return (e as Error).message;
    }
    return 'read';
  };

  it.each<[text: string, says: RegExp]>([
    ['chian A', /'chian' is not a word of VMD\. Did you mean 'chain'\?/],
    ['not chian A', /'chian' is not a word of VMD/],
    ['protein and chian A', /'chian' is not a word of VMD/],
    ['chian = A', /'chian' is not a word of VMD/],
    ['resnam ALA', /Did you mean 'resname'\?/],
    ['foo 5', /'foo' is not a word of VMD/],
    ['chainA', /'chainA' is not a word of VMD/],
    ['residue 5', /`residue`.*write resid 5/i],
    ['residue < 5', /`residue`.*write resid/i],
    ['ion', /write resname ZN MG/],
    ['ligand', /write not \(protein or nucleic or water\)/],
    ['resi 45', /write resid 45/],
    ['resn ALA', /write resname/],
    ['chain x', /write chain 'x'/],
    ['chain = x', /write chain 'x'/],
    ['structure helix', /write helix/],
    ['name all', /write name 'all'/],
    ['resid ABC', /`resid` takes a number, not 'ABC'/],
    ['resid 52A', /write resid 52 and insertion A/],
    ['name', /`name` needs a value/],
    ['structure Q', /'Q' is not a secondary structure.*H/],
    ['name "C["', /'C\[' is not a pattern/],
    ['same fragment as name CA', /`same fragment as` is not read/],
    ['name CA and', /ends too early/],
    ['protein protein)', /cannot read '\)'/],
    ['34', /34.*compare/],
    ['5 < 6', /5 is compared with nothing an atom has/],
    ['resid 45 - 60', /a range is written resid 45 to 60/],
    ['resid 60 to 45', /60 to 45 ends before it begins: write 45 to 60/],
    ['resname LYS+ARG', /write|spaces: resname LYS ARG/],
    ['chain A:45', /write chain A and resid 45$/],
    ['chain A:45-60', /write chain A and resid 45 to 60$/],
    ['within 5 protein', /write within 5 of protein$/],
    ['same residue protein', /write same residue as protein$/],
    ['within protein', /'within' needs a distance: within 5 of protein/],
    ['within 5 of', /'of' needs a selection after it/],
    ['resid 1 to', /a range has both ends: resid 1 to 11/],
    ['protein)', /there is no '\(' for it/],
    ['(protein', /a '\)' is missing at its end/],
    ['name CA or CB', /'CB' has no word before it: write name CB/],
    ['chain A or B', /write chain B/],
    ['ALA', /write resname ALA$/],
    ['protein and LYS', /write resname LYS$/],
    ['chain A or protien', /Did you mean 'protein'\?/],
  ])('%s', (text, says) => {
    expect(refused(text)).toMatch(says);
  });
});

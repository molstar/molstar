/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

import { beforeAll, describe, expect, it } from 'vitest';
import { compileScript } from '@molstar/struct-query-language/compile';
import type { SceneModels } from '@molstar/struct-query-language/transpilers/transpiler';
import { type CountedFile, counted, countedFile, countRows, countText, near, type Row } from './count.js';

// ChimeraX's selections against a count over the file's rows (count.ts), by its documentation. 1CBS: a protein chain,
// REA, waters; 1TUP: three protein chains on DNA, with zincs.

let cbs: CountedFile;
let tup: CountedFile;
beforeAll(async () => {
  cbs = await countedFile('1cbs_updated.cif');
  tup = await countedFile('1tup.bcif');
});

/** Chains `A` and `a`, one named `1`, a residue named with digits, an atom whose name starts with one. */
const ChainCases = `data_CASES
loop_
_entity.id
_entity.type
1 polymer
2 non-polymer
loop_
_entity_poly.entity_id
_entity_poly.type
1 'polypeptide(L)'
loop_
_atom_site.group_PDB
_atom_site.id
_atom_site.type_symbol
_atom_site.label_atom_id
_atom_site.label_alt_id
_atom_site.label_comp_id
_atom_site.label_asym_id
_atom_site.label_entity_id
_atom_site.label_seq_id
_atom_site.pdbx_PDB_ins_code
_atom_site.Cartn_x
_atom_site.Cartn_y
_atom_site.Cartn_z
_atom_site.occupancy
_atom_site.B_iso_or_equiv
_atom_site.auth_seq_id
_atom_site.auth_comp_id
_atom_site.auth_asym_id
_atom_site.pdbx_PDB_model_num
ATOM 1 N N . ALA A 1 1 ? 0 0 0 1 10 17 ALA A 1
ATOM 2 C CA . ALA A 1 1 ? 1.5 0 0 1 10 17 ALA A 1
ATOM 3 H 1HB . ALA A 1 1 ? 2 1 0 1 10 17 ALA A 1
ATOM 4 N N . GLY B 1 1 ? 0 9 0 1 10 18 GLY a 1
ATOM 5 C CA . GLY B 1 1 ? 1.5 9 0 1 10 18 GLY a 1
ATOM 6 N N . GLY C 1 1 ? 0 18 0 1 10 19 GLY 1 1
HETATM 7 C C1 . 017 D 2 . ? 0 27 0 1 10 200 017 A 1
HETATM 8 O O1 . 017 D 2 . ? 1.4 27 0 1 10 200 017 A 1
`;

type Test = (r: Row, rows: readonly Row[]) => boolean;
type Entry = [text: string, test: Test];

const Peptide = new Set(['N', 'CA', 'C', 'O', 'OXT']);
const Sugar = /^[CO][1-5]'$/;
const dna: Test = (r) => /^D[ACGT]$/.test(r.resname);
const main: Test = (r, rows) => r.protein || dna(r, rows);
const backbone: Test = (r, rows) =>
  (r.protein && Peptide.has(r.name)) || (dna(r, rows) && (Sugar.test(r.name) || /^(P|OP[123])$/.test(r.name)));
const ligand: Test = (r) => r.resname === 'REA';
const ion: Test = (r) => r.resname === 'ZN';
const nearTo =
  (test: Test, distance: number): Test =>
  (r, rows) =>
    near(
      r,
      rows.filter((x) => test(x, rows)),
      distance,
    );
/** Every atom of a group (a residue, a chain) that has one within a distance. */
const groupNear = (test: Test, distance: number, group: (r: Row) => string): Test => {
  let of: readonly Row[] | undefined;
  let found = new Set<string>();
  return (r, rows) => {
    if (of !== rows) {
      const to = rows.filter((x) => test(x, rows));
      found = new Set(rows.filter((x) => near(x, to, distance)).map(group));
      of = rows;
    }
    return found.has(group(r));
  };
};
const residueNear = (test: Test, distance: number) => groupNear(test, distance, (r) => r.residue);
const either: Test = (r, rows) => ligand(r, rows) || ion(r, rows);

const table: Entry[] = [
  ['all', () => true],
  // the levels, in any case
  ['/A', (r) => r.chain === 'A'],
  ['/a', (r) => r.chain === 'A'],
  ['/A,B', (r) => 'AB'.includes(r.chain)],
  ['/B-D,F', (r) => 'BCDF'.includes(r.chain)],
  ['/*', () => true],
  [':45', (r) => r.resid === 45],
  [':45-60', (r) => r.resid >= 45 && r.resid <= 60],
  [':12,45-60', (r) => r.resid === 12 || (r.resid >= 45 && r.resid <= 60)],
  [':start-20', (r) => r.resid <= 20],
  [':*-20', (r) => r.resid <= 20],
  [':100-end', (r) => r.resid >= 100],
  [':-1--1', (r) => r.resid === -1],
  [':HIS,LYS', (r) => r.resname === 'HIS' || r.resname === 'LYS'],
  [':his, lys', (r) => r.resname === 'HIS' || r.resname === 'LYS'],
  [':H*', (r) => r.resname.startsWith('H')],
  [':G??', (r) => /^G..$/.test(r.resname)],
  [':45,LYS', (r) => r.resid === 45 || r.resname === 'LYS'],
  ['@CA', (r) => r.name === 'CA'],
  ['@ca,cb', (r) => r.name === 'CA' || r.name === 'CB'],
  ['@C*', (r) => r.name.startsWith('C')],
  ['@c[ab]', (r) => r.name === 'CA' || r.name === 'CB'],
  ["@O5'", (r) => r.name === "O5'"],
  // each level narrows what is before it; the same or a higher one starts another group
  ['/A:45@CA', (r) => r.chain === 'A' && r.resid === 45 && r.name === 'CA'],
  ['/A :45 @CA', (r) => r.chain === 'A' && r.resid === 45 && r.name === 'CA'],
  [':12,14@CA', (r) => (r.resid === 12 || r.resid === 14) && r.name === 'CA'],
  [':112:114@CA', (r) => r.resid === 112 || (r.resid === 114 && r.name === 'CA')],
  [
    '/A/B:112-120@CA:114@N',
    (r) =>
      r.chain === 'A' ||
      (r.chain === 'B' &&
        ((r.resid >= 112 && r.resid <= 120 && r.name === 'CA') || (r.resid === 114 && r.name === 'N'))),
  ],
  [
    '/B:112-120@CA:114@N/A',
    (r) =>
      r.chain === 'A' ||
      (r.chain === 'B' &&
        ((r.resid >= 112 && r.resid <= 120 && r.name === 'CA') || (r.resid === 114 && r.name === 'N'))),
  ],
  [
    '/A:10-20/B:112 & @n,ca,c,o',
    (r) =>
      ['N', 'CA', 'C', 'O'].includes(r.name) &&
      ((r.chain === 'A' && r.resid >= 10 && r.resid <= 20) || (r.chain === 'B' && r.resid === 112)),
  ],
  // what a molecule is
  ['protein', (r) => r.protein],
  ['nucleic', dna],
  ['solvent', (r) => r.water],
  ['ions', ion],
  ['ligand', ligand],
  ['main', main],
  ['backbone', backbone],
  ['mainchain', backbone],
  ['sideonly', (r, rows) => main(r, rows) && !backbone(r, rows)],
  [
    'sidechain',
    (r, rows) => main(r, rows) && (!backbone(r, rows) || (r.protein ? r.name === 'CA' : Sugar.test(r.name))),
  ],
  ['ribose', (r, rows) => dna(r, rows) && Sugar.test(r.name)],
  ['helix', (r) => r.ss.helix],
  ['strand', (r) => r.ss.sheet],
  ['coil', (r) => r.protein && !r.ss.helix && !r.ss.sheet],
  ['C', (r) => r.element === 'C'],
  ['Zn', (r) => r.element === 'ZN'],
  // values
  ['@@bfactor>30', (r) => r.beta > 30],
  ['@@bfactor >= 20 & @@bfactor <= 40', (r) => r.beta >= 20 && r.beta <= 40],
  ['@@serial_number<=10', (r) => r.serial <= 10],
  ['@@name=ca', (r) => r.name === 'CA'],
  ['@@name==ca', () => false],
  ['@@name=="CA"', (r) => r.name === 'CA'],
  ['@@name=C*', (r) => r.name.startsWith('C')],
  ['::name="lys"', (r) => r.resname === 'LYS'],
  ['::name!=LYS', (r) => r.resname !== 'LYS'],
  ['::number>100', (r) => r.resid > 100],
  ['::is_helix', (r) => r.ss.helix],
  ['~::is_helix', (r) => !r.ss.helix],
  ['::is_strand=true', (r) => r.ss.sheet],
  ['::num_atoms>=10', (r, rows) => sizes(rows).get(r.residue)! >= 10],
  ['/A::num_atoms>=10@CA', (r, rows) => r.chain === 'A' && r.name === 'CA' && sizes(rows).get(r.residue)! >= 10],
  ['//chain_id=A', (r) => r.chain === 'A'],
  ['##name="1cbs"', (_, rows) => rows === cbs.rows],
  // zones: atoms, whole residues, whole chains, and what is beyond
  ['ligand @<4', nearTo(ligand, 4)],
  ['ligand :<5', residueNear(ligand, 5)],
  [':rea  :<  4.5', residueNear(ligand, 4.5)],
  ['ions /<5', groupNear(ion, 5, (r) => (r.water || ion(r, []) ? `${r.chain} ${r.resname}` : r.chain))],
  ['ligand :>5', (r, rows) => !residueNear(ligand, 5)(r, rows)],
  ['(ligand | ions) @< 4.8', nearTo(either, 4.8)],
  ['ligand | (ions @< 4.8)', (r, rows) => ligand(r, rows) || nearTo(ion, 4.8)(r, rows)],
  ['(ions @< 4) & ~ions', (r, rows) => !ion(r, rows) && nearTo(ion, 4)(r, rows)],
  // a zone, then ~, then &, then |
  ['~ligand :<5', (r, rows) => !residueNear(ligand, 5)(r, rows)],
  ['protein & ligand :<4', (r, rows) => r.protein && residueNear(ligand, 4)(r, rows)],
  ['/A & protein | solvent', (r) => (r.chain === 'A' && r.protein) || r.water],
  ['solvent | /A & protein', (r) => (r.chain === 'A' && r.protein) || r.water],
  ['/A & ~ :lys', (r) => r.chain === 'A' && r.resname !== 'LYS'],
  ['~(protein | solvent)', (r) => !r.protein && !r.water],
  [':cys@sg', (r) => r.resname === 'CYS' && r.name === 'SG'],
  [':cys & S', (r) => r.resname === 'CYS' && r.element === 'S'],
];
let sized: readonly Row[] | undefined;
let sizeOf = new Map<string, number>();
function sizes(rows: readonly Row[]) {
  if (sized !== rows) {
    sizeOf = new Map();
    for (const r of rows) sizeOf.set(r.residue, (sizeOf.get(r.residue) ?? 0) + 1);
    sized = rows;
  }
  return sizeOf;
}

describe('what a ChimeraX selection selects', () => {
  it.each(table)('%s', (text, test) => {
    const right = [cbs, tup].map((f) => countRows(f, (r) => test(r, f.rows)));
    if (text !== '@@name==ca' && text !== ':-1--1') expect(right[0][0] + right[1][0]).toBeGreaterThan(0);
    expect([text, ...[cbs, tup].map((f) => countText(f, 'chimerax', text))]).toEqual([text, ...right]);
  });

  it('solvent, ions, ligand and main share out the atoms', () => {
    for (const f of [cbs, tup]) {
      const parts = ['solvent', 'ions', 'ligand', 'main'].map((t) => countText(f, 'chimerax', t)[0]);
      expect(parts.reduce((a, b) => a + b)).toBe(f.rows.length);
    }
  });

  it('an insertion code, and a residue of that name', async () => {
    const ins = await countedFile('ins1.cif');
    for (const code of ['A', 'B'])
      expect(countText(ins, 'chimerax', `:52${code.toLowerCase()}`)).toEqual(
        countRows(ins, (r) => r.resid === 52 && r.insertion === code),
      );
    expect(countText(ins, 'chimerax', ':52')).toEqual(countRows(ins, (r) => r.resid === 52));
  });

  it('chains in both cases: as typed; digits are names', async () => {
    const both = await counted(ChainCases);
    expect(countText(both, 'chimerax', '/a')).toEqual(countRows(both, (r) => r.chain === 'a'));
    expect(countText(both, 'chimerax', '/A')).toEqual(countRows(both, (r) => r.chain === 'A'));
    expect(countText(both, 'chimerax', '/B')).toEqual([0, 0]);
    expect(countText(both, 'chimerax', '/1')).toEqual(countRows(both, (r) => r.chain === '1'));
    expect(countText(both, 'chimerax', ':017')).toEqual(countRows(both, (r) => r.resid === 17));
    expect(countText(both, 'chimerax', '::name="017"')).toEqual(countRows(both, (r) => r.resname === '017'));
    expect(countText(both, 'chimerax', '@1hb')).toEqual(countRows(both, (r) => r.name === '1HB'));
    expect(countRows(both, (r) => r.resname === '017')[0]).toBeGreaterThan(0);
  });

  it('models by their numbers: this one, or another', () => {
    const list = [
      { number: 1, name: '1CBS', submodels: new Set([1]) },
      { number: 3, name: '1TUP', submodels: new Set([1, 2, 3, 4]) },
    ];
    const count = (text: string, current: number) =>
      countText(tup, 'chimerax', text, { models: { list, current } satisfies SceneModels });
    const all = [5828, 1014];
    const none = [0, 0];
    const a = countRows(tup, (r) => r.chain === 'A');
    expect([count('#3', 3), count('#1', 3), count('#1-3', 3), count('#*', 3)]).toEqual([all, none, all, all]);
    expect([count('#3/A', 3), count('#1/A', 3), count('#1/A#3', 3)]).toEqual([a, none, all]);
    expect([count('~#1', 3), count('~#3', 3)]).toEqual([all, none]);
    expect(count('ligand | #1/A', 1)).toEqual(a);
    expect([count('#3.1', 3), count('#3.2-end', 3), count('#1,3.1', 3)]).toEqual([all, none, all]);
    // around another structure's atoms there is nothing here; beyond them, everything
    expect([count('#1:LYS :<5', 3), count('#1:LYS :>5', 3)]).toEqual([none, all]);
    const refused = (text: string) => () => count(text, 3);
    expect(refused('#2')).toThrow('there is no model #2: there is #1 1CBS, #3 1TUP');
    expect(refused('#1.2')).toThrow('#1 has no models in it');
    expect(refused('#!1')).toThrow('write #1');
    expect(refused('#1 & (#3 :<5)')).toThrow('a distance between two structures is not measured here');
    expect(refused('#3 & (#3:GTP :<5)')).not.toThrow();
    expect(() => compileScript('chimerax', '#1')).toThrow('there is none here');
  });
});

describe('a ChimeraX selection that is not read says what to write', () => {
  it.each<[text: string, says: RegExp]>([
    ['A:45', /a chain is written with \/: \/A:45 \(line 1 column 1\)/],
    ['chain A', /write \/A/],
    ['resi 45', /write :45/],
    ['protein and /A', /'and' is written & in ChimeraX \(line 1 column 9\)/],
    ['protien', /Did you mean 'protein'\?/],
    ['ligand :45', /join the two with & or \|/],
    ['c', /an element is spelled C; a chain is \/c, an atom @c/],
    ['45', /written :45/],
    ['HIS', /written :HIS/],
    ['Car', /atom type/],
    ['C3', /atom type/],
    ['N3+', /atom type/],
    ['aromatic-ring', /Functional groups/],
    ['hbonds', /not read here/],
    ['last-opened', /#2/],
    ['=/A', /leave out the =/],
    ['sel', /there is none here/],
    [':asn::num_atoms>5', /write a value apart from what it narrows: :asn & ::num_atoms>5/],
    ['@ca@@bfactor>40', /@ca & @@bfactor>40/],
    ['@@display', /`@@display` is not read here; these are: @@name, @@bfactor/],
    ['::^chi3', /not read here/],
    ['@@bfactor', /compare it: @@bfactor>30/],
    ['@@bfactor>high', /is a number, not 'high'/],
    ['::name>5', /is text/],
    ['conservation>0.8', /written ::conservation, and nothing has it/],
    ['::conservation>0.8', /not read here/],
    [':60-45', /ends before it begins: write 45-60/],
    ['/AA-AC', /single letters/],
    ['@CA+CB', /listed with commas: @CA,…/],
    [':45A-50', /a range is of numbers/],
    ['ligand :<', /needs a distance in Å: ligand :<5/],
    ['ligand #<5', /whole models/],
    ['(protein', /a '\)' is missing \(line 1 column 1\)/],
    ['protein)', /no '\('/],
    ['protein &', /ends too early/],
    ['/', /needs a chain: \/A,B/],
    ['@', /needs an atom/],
    ['{', /cannot read '\{'/],
  ])('%s', (text, says) => {
    expect(() => compileScript('chimerax', text)).toThrow(says);
  });

  it('ends at once whatever the text: 200 open parentheses', () => {
    expect(() => compileScript('chimerax', '('.repeat(200))).toThrow(/too early/);
    expect(() => compileScript('chimerax', `${'('.repeat(200)}/A${')'.repeat(200)}`)).not.toThrow();
  });
});

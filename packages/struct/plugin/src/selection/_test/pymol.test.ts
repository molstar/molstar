/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

import { readFileSync } from 'node:fs';
import { afterAll, beforeAll, describe, expect, it } from 'vitest';
import { load1cbs, type SceneTestPlugin, sceneFeatures, sceneTestPlugin } from '../../models/_test/scene-fixture.js';
import { cif1cbs } from '../../engine/_test/fixture.js';
import { Selection } from '../../features/selection/index.js';
import { QueryLanguages } from '../languages.js';

// PyMOL's selections as a person or an agent writes them (plugin › Targets › Resolution): what each selects in 1CBS
// (1,213 atoms: a chain of 137 residues, REA, 100 waters), and what one that is not read says to write.

let p: SceneTestPlugin;
beforeAll(async () => {
  p = await sceneTestPlugin({ features: [...sceneFeatures(), QueryLanguages, Selection] });
  await load1cbs(p.engine);
  await p.settle();
});
afterAll(() => p.dispose());

const count = (target: string) => {
  const c = p.plugin.targets.resolve(target).count;
  return [c.atoms, c.residues];
};
const refused = (target: unknown): string => {
  try {
    p.plugin.targets.resolve(target as string);
  } catch (e) {
    return (e as Error).message;
  }
  return 'read';
};

describe('what a selection selects', () => {
  it.each<[text: string, atoms: number, residues: number]>([
    // a chain and its residues
    ['chain A and resi 45-60', 129, 16],
    ['c. A and i. 45-60', 129, 16],
    ['chain A & resi 45', 9, 1],
    ['CHAIN A AND RESI 45', 9, 1],
    ['resi 45+46+50-52', 49, 5],
    ['resi 45:60', 129, 16],
    ['resi 45,46', 18, 2],
    ['resi 45, 46', 18, 2],
    ['A/45/CA', 1, 1],
    ['///A/45-60/', 129, 16],
    ['(chain A and resi 45) or (resn REA)', 31, 2],
    ['(chain A)', 1213, 238],
    ['chain A and not resi 45-60', 1084, 222],
    // names, in any case, listed, with a wildcard
    ['resn LYS', 117, 13],
    ['resn lys', 117, 13],
    ['resn LYS+ARG', 194, 20],
    ['resn LYS,ARG', 194, 20],
    ['name CA', 137, 137],
    ['name "CA"', 137, 137],
    ['name CA+CB', 266, 137],
    ['elem C', 707, 138],
    ['e. C', 707, 138],
    // what it is
    ['polymer', 1091, 137],
    ['organic', 22, 1],
    ['solvent', 100, 100],
    ['hetatm', 122, 101],
    ['backbone', 549, 137],
    ['b > 30', 133, 73],
    // around something: from center to center
    ['organic around 5', 76, 28],
    ['organic expand 5', 98, 29],
    ['all within 5 of organic', 98, 29],
    ['polymer within 5 of organic', 68, 20],
    // spaces in parentheses
    ['( chain A )', 1213, 238],
    ['chain A and ( resi 45 or resi 46 )', 18, 2],
    ['byres ( polymer within 5 of organic )', 161, 20],
    // which operator takes what, as PyMOL orders them (Selector.cpp): what is near, then the condition after it
    ['organic around 5 and polymer', 68, 20],
    ['(organic around 5) and polymer', 68, 20],
    ['organic around 5 or resi 45', 85, 29],
    ['organic expand 5 and not organic', 76, 28],
    ['organic extend 2 and elem C', 20, 1],
    ['chain A and organic around 5', 76, 28],
    ['byres organic around 5 and polymer', 161, 20],
    ['polymer within 5 of organic and elem O', 19, 7],
    ['polymer within 5 of (organic and elem O)', 19, 7],
    ['name CA in chain A or solvent', 237, 237],
    ['(name CA in chain A) or solvent', 237, 237],
    ['bound_to name CA or solvent', 640, 237],
    ['(bound_to name CA) or solvent', 640, 237],
    ['not organic gap 2', 110, 30],
    ['not (organic gap 2)', 110, 30],
    // the scene's own names
    ['1cbs and chain A', 1213, 238],
    ['model 1CBS and resi 45', 9, 1],
    ['/1cbs//A/45/CA', 1, 1],
    // a macro is read from the left after a slash, else from the right (Selector.cpp): `1cbs//A` is a chain named 1cbs
    ['/1cbs//A', 1213, 238],
    ['/1CBS//A/45/', 9, 1],
    ['/1cbs', 1213, 238],
    ['1cbs//A', 0, 0],
    ['1cbs//A/45', 0, 0],
    ['1cbs//A/45/CA', 1, 1],
    ['A//', 1213, 238],
    ['45/', 9, 1],
    ['/1cbs/*/A/*/CA', 137, 137],
    // a residue by its name, and as a picked atom is written
    ['A/LYS/CA', 13, 13],
    ['/1cbs//A/REA', 22, 1],
    ['/1cbs//A/PRO`1/CA', 1, 1],
    ['/1cbs//A/LYS`1/CA', 0, 0],
    ['chain A and (/1cbs//A/45+46/CA or 47/CA)', 3, 3],
    ['protein and chain A', 1091, 137],
    ['not water', 1113, 138],
    ['not(resn HOH)', 1113, 138],
    ['bonded', 1113, 138],
    ['not bonded', 100, 100],
    // a residue is the same one by the authors' number, a water's too
    ['solvent like (solvent and resi 300)', 1, 1],
    ['solvent in (solvent and resi 300)', 1, 1],
  ])('%s', (text, atoms, residues) => {
    expect(count(text)).toEqual([atoms, residues]);
  });

  it('lists elements, reads wildcards and whole chains', () => {
    const atoms = (t: string) => count(t)[0];
    expect(atoms('elem C+N')).toBe(atoms('elem C') + atoms('elem N'));
    expect(atoms('symbol C+N')).toBe(atoms('elem C+N'));
    expect(atoms('name C*')).toBe(atoms('elem C'));
    expect(atoms('resn L*')).toBe(atoms('resn LYS+LEU'));
    expect(atoms('resn L*+ARG')).toBe(atoms('resn LYS+LEU+ARG'));
    expect(atoms('bychain organic')).toBe(1213);
    expect(atoms('byres (polymer within 5 of organic)')).toBeGreaterThan(atoms('polymer within 5 of organic'));
  });

  it('quoted secondary structure, an escaped minus', () => {
    expect(count("ss 'H'")).toEqual(count('ss H'));
    expect(count("ss H+'S'")).toEqual(count('ss H+S'));
    expect(count('ss H')[0]).toBeGreaterThan(0);
    // each residue of the chain is one of the three, nothing else is any
    const [h, s, l] = ['ss H', 'ss S', 'ss L'].map((t) => count(t)[1]);
    expect([h, s, l]).toEqual([22, 75, 40]);
    expect(h + s + l).toBe(137);
    expect(count('ss H and ss L')).toEqual([0, 0]);
    expect(count("ss L+''")[1]).toBe(l + 101);
    expect(count('resi \\-5-10')).toEqual(count('resi -5-10'));
  });

  it('a list of numbers is never written out: a range of any size reads at once', () => {
    expect(count('resi 1-999999999')).toEqual([1213, 238]);
  });
});

describe('what is not read says what to write', () => {
  it.each<[text: string, says: RegExp]>([
    ['chain A resi 45', /at 9: cannot read 'resi 45'.*join conditions with 'and'/],
    ['chain A, resi 45', /conditions with 'and'/],
    ['resi > 45', /resi 46-9999/],
    ['resi >= 45', /resi 45-9999/],
    ['resi < 45', /resi 1-44/],
    ['resi = 45', /\(resi 45\)/],
    ['resi 45-', /a range has both ends/],
    ['resi 60-45', /60-45 ends before it begins: write 45-60/],
    ['index 9-2', /9-2 ends before it begins: write 2-9/],
    // the text ends too early: what is missing
    ['chain', /'chain' needs a value: chain A/],
    ['chain A and resi', /'resi' needs a value/],
    ['chain and resi 45', /'chain' needs a value before 'and'/],
    ['byres', /'byres' needs a selection after it/],
    ['not', /'not' needs a selection after it/],
    ['chain A and not', /'not' needs a selection after it/],
    ['chain A and byres and resi 5', /'byres' needs a selection after it/],
    ['chain A and or resi 5', /'and' needs a selection after it/],
    ['and chain A', /'and' needs a selection before it/],
    ['organic around', /'around' needs a distance: organic around 5/],
    ['organic within 5 of', /'within … of' needs a selection after it/],
    ['first', /'first' is not supported: write the residue by its number \(resi 1\)/],
    ['bf.', /'byfragment' is not supported: write byres organic/],
    ['solvent and within 5 of organic', /leave out the 'and': solvent within 5 of organic$/],
    ['(chain A', /a '\)' is missing at its end/],
    ['chain A)', /there is no '\(' for it/],

    ['helix and chain A', /no object or selection named 'helix': write ss H/],
    ['first name CA', /'first' not supported: write the residue by its number/],
    ['bymol organic', /write bychain organic/],
    ['donors', /write elem N\+O/],
    ['pepseq GTW', /write the residues by their numbers/],
    ['chain A and', /ends too early|cannot read/],
    ['2abc and chain A', /no object or selection named '2abc'/],
    // a word that starts with one of the language's is a word of its own, never that one and the rest
    ['chainbreak', /named 'chainbreak'/],
    ['nameplate', /named 'nameplate'/],
    ['ssbond', /named 'ssbond'/],
    ['elementary', /named 'elementary'/],
    ['allosteric', /named 'allosteric'/],
    ['bychainlength', /named 'bychainlength'/],
    ['polymer inorganic', /cannot read 'inorganic'.*join conditions/],
    ['polymer organic', /cannot read 'organic'.*join conditions/],
    ['ss X', /H \(helix\), S \(sheet\) or L \(loop\)/],
    // MolScript stays MolScript, its own errors too
    ['(sel.atom.atm-groups)', /^MolScript query/],
  ])('%s', (text, says) => {
    expect(refused(text)).toMatch(says);
  });

  it('no error advises to join conditions where the text stops at the word that does, nor prints a grammar', () => {
    for (const t of [
      'chain A and',
      'chain A or',
      'chain A and resi',
      'chain A and byres',
      'or',
      'chain',
      'byres',
      'not',
    ]) {
      expect([t, refused(t)]).toEqual([t, expect.not.stringMatching(/join conditions|\(\?|\[a-z|expected one of/)]);
    }
  });

  it('an entry is named by either form of its PDB id, whichever its file has', async () => {
    expect(count('pdb_00001cbs and resi 45')).toEqual([9, 1]);
    const cif = cif1cbs().replace(/_entry\.id( +)1CBS/, '_entry.id$1pdb_00001abc');
    const { structure } = await load1cbs(p.engine, 'extended', cif);
    try {
      for (const id of ['1abc', 'pdb_00001abc']) expect([id, ...count(`${id} and resi 45`)]).toEqual([id, 9, 1]);
    } finally {
      await p.run('structure.remove', { structure });
    }
  });

  it('an object that is no target says what one is', () => {
    expect(refused({ chain: 'A', resi: 45 })).toMatch(/^Not a place: it has no 'resi'; it has chain, residue, /);
    expect(refused({ select: 'resi 45' })).toBe("Not a target: a text is a target as it is: write 'resi 45'");
    expect(refused({ select: { chain: 'A' } })).toMatch(/a place is a target as it is: \{ chain: 'A', residue: 45 \}$/);
    expect(refused(null)).toBe("Not a target: null is none: write a text, 'ligand'");
    // no language: the default one
    expect(p.plugin.targets.resolve({ select: { query: 'resi 45' } } as never).count.atoms).toBe(9);
  });
});

describe('the documentation page', () => {
  const page = readFileSync(
    new URL('../../../../../../apps/docs/src/content/docs/v6/selections/pymol.md', import.meta.url),
    'utf8',
  );

  it('its counts are what the selections give', () => {
    const rows = [...page.matchAll(/^\| `([^`]+)` +\|[^|]+\| +(\d+) +\| +(\d+) +\|$/gm)];
    expect(rows.length).toBeGreaterThan(15);
    for (const [, text, atoms, residues] of rows) {
      expect([text, ...count(text)]).toEqual([text, +atoms, +residues]);
    }
  });

  it('what it says is not read is not, and what to write instead is', () => {
    const rows = [...page.matchAll(/^\| `([^`]+)` +\| ([^|]+?) +\|$/gm)];
    expect(rows.length).toBe(7);
    for (const [, wrong, instead] of rows) {
      expect(refused(wrong)).not.toBe('read');
      const code = /^`([^`]+)`$/.exec(instead)?.[1];
      if (code) expect([code, refused(code)]).toEqual([code, 'read']);
    }
  });

  it('its other language is read', () => {
    const [, query, language] = /query: '([^']+)', language: '(\w+)'/.exec(page)!;
    expect(p.plugin.targets.resolve({ select: { query, language } } as never).count.residues).toBe(16);
  });
});

it.each(['water', 'solvent', 'ligand', 'polymer'])(
  'near something, a word (%s) is its atoms, each by itself',
  (word) => {
    const near = (radius: number) => count(`${word} and (all within ${radius} of resi 111)`);
    expect(count(`${word} within 4 of resi 111`)).toEqual(near(4));
    expect(near(4)).not.toEqual(count(word));
    const [all] = count(word);
    // (`beyond` and `near_to` leave the target itself out)
    const [own] = count(`${word} and resi 111`);
    expect(count(`${word} near_to 4 of resi 111`)[0]).toBe(near(4)[0] - own);
    expect(count(`${word} beyond 4 of resi 111`)[0]).toBe(all - near(4)[0]);
  },
);

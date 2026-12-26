/**
 * Copyright (c) 2026 Mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

import { spawnSync } from 'node:child_process';
import { describe, expect, it } from 'vitest';
import { itWithin } from '@molstar/test-harness/timing';
import { parseMolScript } from '../parser.js';
import { MaxQueryText } from '../bounds.js';
import { transpiler as chimerax } from '../../transpilers/chimerax/parser.js';
import { transpiler as jmol } from '../../transpilers/jmol/parser.js';
import { transpiler as pymol } from '../../transpilers/pymol/parser.js';
import { transpiler as vmd } from '../../transpilers/vmd/parser.js';

const Read = { pymol, vmd, jmol, chimerax, 'mol-script': parseMolScript } as const;
type Language = keyof typeof Read;
const said = (language: Language, text: string): string => {
  try {
    Read[language](text);
    return '';
  } catch (e) {
    return (e as Error).message;
  }
};
const many = (unit: string, letters: number) => unit.repeat(Math.floor(letters / unit.length));

/** How deep an expression goes. */
function depthOf(expression: unknown): number {
  let most = 0;
  const left: [unknown, number][] = [[expression, 1]];
  for (let at = left.pop(); at; at = left.pop()) {
    const [of, depth] = at;
    if (typeof of !== 'object' || of === null) continue;
    most = Math.max(most, depth);
    for (const x of Object.values(of)) left.push([x, depth + 1]);
  }
  return most;
}

/** What took seconds, or minutes. */
const Slow: readonly (readonly [Language, (letters: number) => string])[] = [
  ...(['pymol', 'vmd', 'jmol', 'chimerax', 'mol-script'] as const).flatMap((l) =>
    ['(', 'not (', '(not ', '(('].map((u) => [l, () => u.repeat(190 / u.split('(').length)] as const),
  ),
  ['pymol', (n) => `name ${many('CA+', n)}!`],
  ['pymol', (n) => `resi ${many('1', n)}!`],
  ['pymol', (n) => `* around${many('//', n)} *name rep`],
  ['pymol', (n) => `${many('or>', n)}`],
  ['pymol', (n) => `${many('-', n)}rep&`],
  ['pymol', (n) => many('_', n)],
  ['pymol', (n) => `${many('chain A or ', n)}!`],
  ['vmd', (n) => `within \n${many('45', n)} a% /`],
  ['vmd', (n) => `${many('name CA and ', n)}!`],
  ['jmol', (n) => `ALA ${many('^A or', n)} ^A`],
  ['jmol', (n) => `? ${many('{ x ', n)}or 1e5`],
  ['jmol', (n) => `helix ${many('ALA x( ', n / 10)}`],
  ['chimerax', (n) => `:${many('1,', n)}!`],
  ['mol-script', (n) => `(${many(';', n)}x`],
]; // prettier-ignore

describe('a text of any kind', () => {
  itWithin('is read, or not, soon', (within) => {
    for (const [language, text] of Slow) {
      within(400, () => said(language, text(5000)));
    }
  });

  it('is of some length, and of some depth', () => {
    for (const language of Object.keys(Read) as Language[]) {
      expect(said(language, ' '.repeat(MaxQueryText + 1)), language).toMatch(
        /too long: 600001 letters, 600000 at most/,
      );
      expect(said(language, '('.repeat(5000)), language).toMatch(/more than 200 parts in one another/);
    }
    expect(said('vmd', many('not ', 90_000))).toMatch(/more than 200 parts in one another/);
    // what is there by the hundred, a list, is read
    const numbers = Array.from({ length: 10_000 }, (_, i) => 2 * i + 1);
    expect(said('pymol', `resi ${numbers.join('+')}`)).toBe('');
    expect(said('vmd', `resid ${numbers.slice(0, 3000).join(' ')}`)).toBe('');
    expect(said('jmol', `${'('.repeat(100)}ALA${')'.repeat(100)}`)).toBe('');
  });

  // a list has thousands of terms: what is made of it is read by going down into it, so it is flat, or as deep as there
  // are halves of it
  const Lists: readonly (readonly [Language, (i: number) => string, string])[] = [
    ['pymol', (i) => `chain A and resi ${i}`, ' or '],
    ['pymol', (i) => `not resi ${i}`, ' and '],
    ['pymol', (i) => `resi ${i} and name CA`, ' or '],
    ['vmd', (i) => `chain A and resid ${i}`, ' or '],
    ['vmd', (i) => `not resid ${i}`, ' and '],
    ['jmol', (i) => `resno = ${i}`, ' or '],
    ['jmol', (i) => `${i}:A`, ', '],
    ['jmol', (i) => `resno != ${i}`, ' and '],
    ['chimerax', (i) => `/A:${i}`, ' | '],
    ['chimerax', (i) => `~:${i}`, ' & '],
  ];
  it.each(Lists)('a list of thousands is read flat, %s %o', (language, term, by) => {
    const list = (count: number) => Array.from({ length: count }, (_, i) => term(i + 1)).join(by);
    const expression = Read[language](list(4000));
    expect(depthOf(expression)).toBeLessThan(60);
  });
  it.each(Lists)('one of twenty thousand is read, %s %o', { tags: ['medium'] }, (language, term, by) => {
    const text = Array.from({ length: 20_000 }, (_, i) => term(i + 1)).join(by);
    expect(depthOf(Read[language](text))).toBeLessThan(60);
  });

  it('a long one says where it was not read', () => {
    expect(said('pymol', `${many('chain A or ', 4000)}!`)).toMatch(/^cannot read 'or !' at line 1 column \d+$/);
    expect(said('vmd', `${many('chain A or ', 4000)}!`)).toMatch(/^cannot read 'or !' at line 1 column \d+$/);
    expect(said('vmd', 'x'.repeat(50_000)).length).toBeLessThan(600);
  });

  // (built, and in a process of its own that can be ended: `npx tsc -b` first)
  it.each(Object.keys(Read) as Language[])('made at random, %s', { tags: ['heavy'], timeout: 60_000 }, (language) => {
    const r = spawnSync(process.execPath, ['--input-type=module', '-e', Fuzz, language, '20000', '150'], {
      cwd: import.meta.dirname,
      timeout: 40_000,
      killSignal: 'SIGKILL',
      encoding: 'utf8',
    });
    expect(r.stderr).toBe('');
    const lines = r.stdout.trim().split('\n');
    expect(lines.at(-1), 'the last one did not end').toBe('done');
    expect(lines.slice(0, -1).filter((l) => !l.startsWith('at '))).toEqual([]);
  });
});

/** Says each text before it is read, and those that took over a second. */
const Fuzz = String.raw`
import { writeSync } from 'node:fs';
const [language, letters, count] = process.argv.slice(1);
const of = '@molstar/struct-query-language/';
const read = language === 'mol-script'
  ? (await import(of + 'language/parser')).parseMolScript
  : (await import(of + 'transpilers/' + language + '/parser')).transpiler;
const Tokens = {
  pymol: 'chain A resi 45 - + , CA name ( ) and or not & | ! byres within 5 of around / // \u0060 * % 1cbs " \' \\ . model foo > = b ss H polymer _ elem c. i. : all',
  vmd: 'chain A resid 45 to name CA ( ) and or not within 5 of same residue as protein water = =~ < + - * / ^ ** "C.*" " \' \\ sqr abs x . foo structure H index eq _ % 1e5',
  jmol: 'ALA [ALA] :A .CA 45 - ^A %A /1 ( ) and or not & | ! , within = LIKE < chain resno "A*" \' " \\ * _C protein helix x foo atomno . 1e5 { } temperature ?',
  chimerax: '/ A : 45 - @ CA , # 1 . & | ~ ( ) < 5 > :: bfactor @@ = " \' * [ ? ] protein ligand H foo x end start ! ^ _ + == name num_atoms',
  'mol-script': '( ) [ ] { } \u0060 a sel.atom.atoms = :x 1 ; . .CA _C - , 1e \' " true',
}[language].split(' ').concat('\n');
let seed = 5;
const below = (n) => { seed = (Math.imul(seed, 1103515245) + 12345) & 0x7fffffff; return (seed >> 8) % n; };
const some = (least, most) => Array.from({ length: least + below(most - least + 1) }, () => Tokens[below(Tokens.length)]).join(below(2) ? ' ' : '');
for (let i = 0; i < +count; i++) {
  const [before, unit, after] = [some(0, 3), some(1, 3) + ' '.repeat(below(2)), some(0, 3)];
  writeSync(1, 'at ' + JSON.stringify([before, unit, after]) + '\n');
  const start = performance.now();
  try { read(before + ' ' + unit.repeat(+letters / unit.length) + ' ' + after); } catch {}
  const ms = performance.now() - start;
  if (ms > 1000) writeSync(1, Math.round(ms) + ' ms: ' + JSON.stringify([before, unit, after]) + '\n');
}
writeSync(1, 'done\n');
`;

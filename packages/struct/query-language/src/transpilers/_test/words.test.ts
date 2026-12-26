/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

import { describe, expect, it } from 'vitest';
import { compileScript } from '../../compile.js';
import { MolScriptBuilder as B } from '../../language/builder.js';
import type { Expression } from '../../language/expression.js';
import { type LanguageWord, UnknownWordError } from '../words.js';

// Words a caller adds (`TranspileOptions.words`): where each language reads one, and what an unknown one says.

const mark = (text: string): Expression =>
  B.struct.generator.atomGroups({ 'atom-test': B.core.rel.eq([B.acp('operatorName'), `mark:${text}`]) });
const Added: Record<string, LanguageWord> = {
  pocket: { select: () => mark('pocket') },
  conservation: { compare: (op, values) => mark(`${op} ${values.join('|')}`) },
  active: { select: () => mark('active'), compare: (op, values) => mark(`active ${op} ${values.join('|')}`) },
  bymolecule: { of: (x) => B.struct.modifier.wholeResidues({ 0: x }) },
  // unsupported ones of the languages
  rank: { select: () => mark('rank') },
  fragment: { select: () => mark('fragment') },
  // one they have
  chain: { select: () => mark('chain') },
  water: { select: () => mark('water') },
};
const words = {
  get: (name: string) => (Object.hasOwn(Added, name.toLowerCase()) ? Added[name.toLowerCase()] : undefined),
  names: Object.keys(Added),
};
type Language = 'pymol' | 'vmd' | 'jmol';
const read = (language: Language, text: string) =>
  compileScript(language, text, { words, resolveName: () => undefined });
/** The marks in what the text compiles to, in their order. */
const holds = (language: Language, text: string) => [
  ...new Set([...JSON.stringify(read(language, text)).matchAll(/"mark:([^"]*)"/g)].map((m) => m[1])),
];
const failed = (language: Language, text: string) => {
  try {
    read(language, text);
  } catch (e) {
    return e as Error;
  }
  return new Error('read');
};

describe('a word added', () => {
  it.each<[Language, string, string[]]>([
    ['pymol', 'pocket', ['pocket']],
    ['pymol', 'POCKET and name CA', ['pocket']],
    ['pymol', 'byres (all within 5 of pocket)', ['pocket']],
    ['pymol', 'pocket around 5', ['pocket']],
    ['pymol', 'conservation > 0.8', ['> 0.8']],
    ['pymol', 'chain A and (conservation>=-0.8 or pocket)', ['>= -0.8', 'pocket']],
    ['pymol', 'conservation active+binding and polymer', ['= active|binding']],
    ['pymol', 'conservation = "in part"', ['= in part']],
    ['pymol', 'active', ['active']],
    ['pymol', 'active and pocket', ['active', 'pocket']],
    ['pymol', 'active false', ['active = false']],
    ['pymol', 'rank', ['rank']],
    ['vmd', 'pocket', ['pocket']],
    ['vmd', 'pocket and name CA', ['pocket']],
    ['vmd', 'within 5 of pocket', ['pocket']],
    ['vmd', 'pocket within 5 of protein', ['pocket']],
    ['vmd', 'conservation > 0.8 and pocket', ['> 0.8', 'pocket']],
    ['vmd', 'conservation gt -0.8', ['> -0.8']],
    ['vmd', 'conservation core rim and protein', ['= core|rim']],
    ['vmd', 'not (active or conservation "in part")', ['active', '= in part']],
    ['vmd', 'fragment', ['fragment']],
    ['jmol', 'pocket and ALA', ['pocket']],
    ['jmol', 'within(5, pocket)', ['pocket']],
  ])('%s reads %s', (language, text, expected) => expect(holds(language, text)).toEqual(expected));

  it('before a selection takes it, as `byres` does', () => {
    const whole = (text: string) => compileScript('pymol', text);
    expect(read('pymol', 'bymolecule resi 45 and chain A')).toEqual(
      B.struct.modifier.wholeResidues({ 0: whole('resi 45 and chain A') }),
    );
    // what follows it, all of it: PyMOL's `byres` binds the least
    expect(read('pymol', 'bymolecule resi 45 or chain A')).toEqual(
      B.struct.modifier.wholeResidues({ 0: whole('resi 45 or chain A') }),
    );
    expect(read('vmd', 'bymolecule (resid 45)')).toEqual(
      B.struct.modifier.wholeResidues({ 0: compileScript('vmd', '(resid 45)') }),
    );
  });

  it("never changes a language's own", () => {
    for (const language of ['pymol', 'vmd'] as const) {
      expect(read(language, 'chain A')).toEqual(compileScript(language, 'chain A'));
    }
    expect(read('vmd', 'water')).toEqual(compileScript('vmd', 'water'));
    // nor a value that is spelled as one
    expect(read('pymol', 'resn pocket')).toEqual(compileScript('pymol', 'resn pocket'));
    expect(read('vmd', 'resname REA pocket')).toEqual(compileScript('vmd', 'resname REA pocket'));
  });

  it('says what it needs', () => {
    for (const language of ['pymol', 'vmd'] as const) {
      expect(failed(language, 'conservation').message).toContain('compare it, as in conservation > 0.5');
      expect(failed(language, 'conservation and pocket').message).toContain('compare it');
    }
    expect(failed('jmol', 'conservation > 0.8').message).toContain('pymol: conservation');
  });
});

describe('an unknown word', () => {
  it.each<[Language, string, string, boolean]>([
    ['pymol', 'chain A and conserved', 'conserved', false],
    ['pymol', 'conserved > 0.8', 'conserved', true],
    ['vmd', 'chain A and conserved', 'conserved', false],
    ['vmd', 'conserved > 0.8', 'conserved', true],
    ['jmol', 'conserved and ALA', 'conserved', false],
  ])('%s: %s', (language, text, word, compared) => {
    const e = failed(language, text) as UnknownWordError;
    expect(e).toBeInstanceOf(UnknownWordError);
    expect([e.word, e.compared]).toEqual([word, compared]);
  });

  it.each<[Language, string, string]>([
    ['pymol', 'pockt', 'pocket'],
    ['pymol', 'chian', 'chain'],
    ['vmd', 'pockt', 'pocket'],
    ['vmd', 'chian A', 'chain'],
    ['jmol', 'pockt', 'pocket'],
  ])('%s: %s names the nearest', (language, text, near) =>
    expect(failed(language, text).message).toContain(`Did you mean '${near}'?`),
  );
});

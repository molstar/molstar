/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

// A word reads by its patterns (_spec/codecs.md "Atoms' spelling"): `readWord`, `readQuantity` and a unit read by char codes,
// and every word of up to three characters over an alphabet of the patterns' edges, numbers and quantities by their
// parts, and seeded longer ones, read as the patterns read them.

import { describe, expect, it } from 'vitest';
import { PCG } from '../../../data/util/hash-functions.js';
import { readQuantity } from '../atoms.js';
import { type Atom, type AtomsDialect, isQuantity, quantity, readWord, sym, WordPattern } from '../index.js';
import { isUnitWord, UnitPattern } from '../values.js';

const NumberWord = /^[+-]?(?:[0-9]+(?:\.[0-9]*)?|\.[0-9]+)(?:[eE][+-]?[0-9]+)?$/;
const QuantityWord = /^([+-]?(?:[0-9]+(?:\.[0-9]*)?|\.[0-9]+)(?:[eE][+-]?[0-9]+)?)(.+)$/;
const RadixWord = /^[+-]?0[xXbBoO]/;
const BigIntWord = /^-?[0-9]+n$/;
const DigitsWord = /^[+-]?[0-9]+$/;
const Named = new Map<string, Atom>([
  ['true', true],
  ['false', false],
  ['nil', null],
  ['nan', Number.NaN],
  ['+inf', Number.POSITIVE_INFINITY],
  ['-inf', Number.NEGATIVE_INFINITY],
]);

function quantityByPatterns(word: string) {
  const m = QuantityWord.exec(word);
  if (!m || !UnitPattern.test(m[2]) || RadixWord.test(word)) return undefined;
  return quantity(Number(m[1]), m[2]);
}

function wordByPatterns(word: string, atoms: AtomsDialect): Atom | undefined {
  if (Named.has(word)) return Named.get(word);
  if (NumberWord.test(word))
    return DigitsWord.test(word) && !Number.isSafeInteger(Number(word)) ? BigInt(word) : Number(word);
  if (BigIntWord.test(word)) return BigInt(word.slice(0, -1));
  if (!WordPattern.test(word)) return undefined;
  return atoms === 'typed' ? (quantityByPatterns(word) ?? sym(word)) : word;
}

/** An atom as text that tells every kind and value apart. */
function show(a: Atom | undefined): string {
  if (isQuantity(a)) return `q ${Object.is(a.value, -0) ? '-0' : a.value} ${a.unit}`;
  if (typeof a === 'object' && a !== null) return `sym ${(a as { name: string }).name}`;
  if (typeof a === 'number') return `n ${Object.is(a, -0) ? '-0' : a}`;
  return `${typeof a} ${String(a)}`;
}

const Alphabet = ['0', '1', '9', '.', '+', '-', 'e', 'E', 'n', 'x', 'B', 'u', 'M', '/', '^', 'Å', ' ', ':', '$'];
const More = [...Alphabet, 'a', 'f', 't', 'i', 'l', '*', '(', ',', '"', ' ', '\t', '\n', ' ', '\u0001', '\u007f'];

function words(): string[] {
  const out = ['', 'true', 'false', 'nil', 'nan', '+inf', '-inf', 'inf', 'nils', 'truex', '1e5', '1e', '2e5x', '0x10'];
  let level = [''];
  for (let n = 1; n <= 3; n++) {
    level = level.flatMap((w) => Alphabet.map((c) => w + c));
    out.push(...level);
  }
  // numbers and quantities by their parts: a sign, a mantissa, an exponent, a tail
  for (const sign of ['', '+', '-'])
    for (const mantissa of ['0', '1', '12', '.5', '1.', '1.5', '.', '0x', '0b', '0O'])
      for (const exponent of ['', 'e', 'E', 'e5', 'E+5', 'e-5', 'e-', 'e+'])
        for (const tail of [
          '',
          'n',
          'uM',
          'x',
          'X',
          'b',
          'o',
          'A/s',
          '/s',
          '/',
          '/1',
          '//s',
          '/Å',
          '1',
          '.',
          'e5',
          'Å',
          '\u2028',
          'u\n',
          ':',
          '$',
        ])
          out.push(sign + mantissa + exponent + tail);
  // digits about the exact range, 15 to 20 of them, alone and with what makes them a number or a quantity
  for (const sign of ['', '+', '-'])
    for (const digits of [
      '123456789012345',
      '1234567890123456',
      '9007199254740991',
      '9007199254740992',
      '9007199254740993',
      '0000000000000000001',
      '720575940623626001',
      '720575940623626002',
      '18446744073709551615',
      '18446744073709551616',
    ])
      for (const tail of ['', '.', '.0', '.5', 'e0', 'e+2', 'n', 'nm', 'x', '/2']) out.push(sign + digits + tail);
  const rng = new PCG(7);
  for (let k = 0; k < 4000; k++) {
    const n = 1 + (rng.int() % 9);
    let w = '';
    for (let i = 0; i < n; i++) w += More[rng.int() % More.length];
    out.push(w);
  }
  return out;
}

describe('repr/tree: a word reads by its patterns', () => {
  const all = words();

  it('readWord in both dialects', () => {
    for (const atoms of ['strings', 'typed'] as const) {
      for (const w of all) expect(show(readWord(w, atoms)), JSON.stringify(w)).toBe(show(wordByPatterns(w, atoms)));
    }
  });

  it('a unit', () => {
    for (const w of all) expect(isUnitWord(w), JSON.stringify(w)).toBe(UnitPattern.test(w));
  });

  it('readQuantity', () => {
    for (const w of all) expect(show(readQuantity(w)), JSON.stringify(w)).toBe(show(quantityByPatterns(w)));
  });
});

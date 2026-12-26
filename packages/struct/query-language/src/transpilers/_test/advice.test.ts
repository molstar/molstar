/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

import { describe, expect, it } from 'vitest';
import { MolScriptBuilder as B } from '../../language/builder.js';
import { getReservedWords } from '../helper.js';
import { transpiler as jmol } from '../jmol/parser.js';
import { keywords as jmolKeywords } from '../jmol/keywords.js';
import { operators as jmolOperators } from '../jmol/operators.js';
import { properties as jmolProperties } from '../jmol/properties.js';
import { transpiler as pymol } from '../pymol/parser.js';
import { keywords as pymolKeywords } from '../pymol/keywords.js';
import { operators as pymolOperators } from '../pymol/operators.js';
import { properties as pymolProperties } from '../pymol/properties.js';
import type { Transpiler } from '../transpiler.js';
import { transpiler as vmd } from '../vmd/parser.js';
import { functions as vmdFunctions } from '../vmd/functions.js';
import { keywords as vmdKeywords } from '../vmd/keywords.js';
import { operators as vmdOperators } from '../vmd/operators.js';
import { properties as vmdProperties } from '../vmd/properties.js';

// Every word of a language left unfinished, alone and after another condition: what its error tells to write reads.

// `1cbs`, an entry's name, is one a viewer knows
const resolveName = (name: string) => (name === '1cbs' ? B.struct.generator.all() : undefined);

/** What a message tells to write: after `write`, or its last colon; an example in parentheses at its end is it. */
function advice(message: string): string | undefined {
  const written = /(?::|,) write (.+)$/s.exec(message)?.[1] ?? /: ([^:]+)$/.exec(message)?.[1];
  if (
    written === undefined ||
    /is not supported$|^'[^']+' is |missing at its end$| (before|after) it$|^there is |^join conditions with 'and' or 'or'$/.test(
      written,
    )
  )
    return undefined;
  const like = /reads? like '(.+)'$/.exec(written);
  if (like) return like[1];
  // `the residue by its number (resi 1)`; `resname ZN MG (the names of the ions)`
  const [, words, inside] = /^(.*?) \((.+)\)$/.exec(written) ?? [];
  return inside === undefined
    ? written
    : /^(the|what) /.test(words)
      ? inside
      : /^the /.test(inside) || /count VMD/.test(inside)
        ? words
        : written;
}

describe('an error tells to write what reads', () => {
  it.each<[string, Transpiler, string[]]>([
    ['PyMOL', pymol, getReservedWords(pymolProperties, pymolKeywords, pymolOperators)],
    ['VMD', vmd, getReservedWords(vmdProperties, vmdKeywords, vmdOperators, vmdFunctions)],
    ['Jmol', jmol, getReservedWords(jmolProperties, jmolKeywords, jmolOperators)],
  ])('%s', (language, transpile, words) => {
    const read = (text: string) => {
      try {
        transpile(text, { resolveName });
        return undefined;
      } catch (e) {
        return (e as Error).message;
      }
    };
    const before = language === 'Jmol' ? 'ALA' : 'chain A';
    const wrong: string[] = [];
    let told = 0;
    for (const word of new Set(words)) {
      for (const text of [word, `${before} and ${word}`, `not ${word}`, `(${word}`]) {
        const message = read(text);
        if (message === undefined) continue;
        expect(message).not.toMatch(/\[object|\(\?|expected one of/);
        const write = advice(message);
        if (write === undefined) continue;
        told++;
        const again = read(write);
        if (again) wrong.push(`${text} => ${message} => ${again}`);
      }
    }
    expect(told).toBeGreaterThan(10);
    expect(wrong).toEqual([]);
  });
});

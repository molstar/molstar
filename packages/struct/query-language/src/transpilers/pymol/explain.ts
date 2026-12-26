/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

import * as h from '../helper.js';
import type { Operator, Property } from '../types.js';
import { keywords } from './keywords.js';
import { operators } from './operators.js';
import { properties } from './properties.js';
import { Keywords, Operators, Properties } from './symbols.js';
import { type LanguageWords, isCompared, nearestWord, UnknownWordError } from '../words.js';

// What a selection that cannot be read says: where, and what to write in its place. The parser alone knows only what
// it expected next (a list of every word of the language).

/** Words people write that PyMOL does not have, or this transpiler does not read: what selects it. */
const Instead: Readonly<Record<string, string>> = {
  water: 'solvent',
  waters: 'solvent',
  protein: 'polymer.protein',
  nucleic: 'polymer.nucleic',
  dna: 'polymer.nucleic',
  rna: 'polymer.nucleic',
  ligand: 'organic',
  ligands: 'organic',
  ion: 'inorganic',
  ions: 'inorganic',
  helix: 'ss H',
  sheet: 'ss S',
  strand: 'ss S',
  loop: 'ss L',
  calpha: 'name CA',
  first: 'the residue by its number (resi 1)',
  last: 'the residue by its number (resi 137)',
  rank: 'index 10',
  flag: 'the atoms by residue and name (resi 45 and name CA)',
  donors: 'elem N+O',
  acceptors: 'elem N+O',
  pepseq: 'the residues by their numbers (resi 45-60)',
  rep: 'what the representation shows (polymer or organic)',
  visible: 'what is shown (polymer or organic)',
  bymolecule: 'bychain organic',
  byfragment: 'byres organic',
  byobject: 'the entry by its name (1cbs)',
  bycell: 'what is around, by a distance (organic around 5)',
  partial_charge: 'formal_charge = 1',
  numeric_type: 'elem C',
  text_type: 'elem C',
};

const example = "a selection reads like 'chain A and resi 45-60'";
const Word = /^[a-z_][\w.]*/i;

/** Every word of the language, lower case. */
export const Reserved: ReadonlySet<string> = new Set(
  h.getReservedWords(properties, keywords, operators).map((w) => w.toLowerCase()),
);

/** PyMOL's words that are read here. One it has and this does not is free: a caller adds it. */
export const OwnWords: ReadonlySet<string> = new Set(
  [...Properties, ...Operators, ...Keywords, 'of'].map((w) => w.toLowerCase()),
);

/** The property or operator that a word is, by its name or a short one. */
const propertyOf = (word: string): Property | undefined =>
  Object.hasOwn(properties, word)
    ? properties[word]
    : Object.values(properties).find((p) => p.abbr?.some((a) => a.toLowerCase() === word));
const operatorOf = (word: string): Operator | undefined =>
  operators.find((o) => o.name === word || o.abbr?.includes(word)) ??
  { '&': operators.find((o) => o.name === 'and'), '|': operators.find((o) => o.name === 'or') }[word] ??
  (word === '!' ? operators.find((o) => o.name === 'not') : undefined);

/** A word that is known and not read, by its own name (`f.` is `flag`), and what to write. */
function unread(word: string): string | undefined {
  const property = propertyOf(word);
  const operator = property ? undefined : operatorOf(word);
  if (!(property ?? operator)?.isUnsupported) return undefined;
  const name = operator?.name ?? Object.keys(properties).find((k) => properties[k] === property)!;
  return `'${name}' is not supported${Object.hasOwn(Instead, name) ? `: write ${Instead[name]}` : ''}`;
}

/** What the last word of `before` waits for: a property's value, an operator's distance or its selection. */
function wanted(before: string): string | undefined {
  const text = before.trim();
  const of = /(\S+)\s+[-+]?[\d.]+\s+of$/i.exec(text)?.[1].toLowerCase();
  if (of && operatorOf(of)) return `'${of} … of' needs a selection after it (polymer within 5 of organic)`;
  const word = /(?:^|[\s(!&|])([a-z_]+\.?|[!&|])$/i.exec(text)?.[1].toLowerCase();
  if (!word) return undefined;
  const no = unread(word);
  if (no) return no;
  const property = propertyOf(word);
  if (property) return `'${word}' needs a value: ${property['@examples'][0]}`;
  const operator = operatorOf(word);
  if (!operator) return undefined;
  if (operator.type === h.prefix) return `'${word}' needs a selection after it: ${word} resi 45`;
  if (operator.type === h.postfix) return `'${word}' needs a distance: organic around 5`;
  if (operator.name === 'within' || operator.name === 'near_to' || operator.name === 'beyond') {
    return `'${word}' needs a distance and a selection: polymer ${word} 5 of organic`;
  }
  return `'${word}' needs a selection after it`;
}

/** What is missing in a text that did not read: at an operator followed by a word that joins, else at its end. */
function unfinished(text: string): string | undefined {
  for (const [, word] of text.matchAll(/([a-z_]+\.?|!)\s+(?:and|or)(?!\w)/gi)) {
    if (operatorOf(word.toLowerCase())?.type === h.prefix) return wanted(word);
  }
  return wanted(text);
}

/** The text ended while more was due. */
function tooEarly(text: string): string {
  const what = wanted(text);
  if (what) return what;
  const bare = text.replace(/"[^"]*"/g, '');
  if (bare.split('(').length > bare.split(')').length && !/\(\s*$/.test(bare)) return "a ')' is missing at its end";
  return `the selection ends too early: ${example}`;
}

/** What to write where the reading stopped at `rest`, after `before`. `reads`: whether a text is a selection. */
function hint(before: string, rest: string, reads: (text: string) => boolean): string {
  const compared = /(?:\bres(?:i|id|idue|ident)|\bi\.)\s*$/i.test(before) && /^([<>=]=?)\s*(-?\d+)?/.exec(rest);
  if (compared) {
    const n = +(compared[2] ?? 45);
    const range = {
      '>': `${n + 1}-9999`,
      '>=': `${n}-9999`,
      '<': n > 1 ? `1-${n - 1}` : `-999-${n - 1}`,
      '<=': n >= 1 ? `1-${n}` : `-999-${n}`,
    }[compared[1]];
    return `residue numbers are a number or a range (resi ${range ?? n})`;
  }
  if (/\b(resi|resid|id|index)\s*-?\d+$/i.test(before) && rest.startsWith('-')) {
    return 'a range has both ends (resi 45-60)';
  }
  if (/^,|^;/.test(rest) || /,\S*$/.test(before)) {
    return "values are joined with '+' (resn LYS+ARG), conditions with 'and'";
  }
  const next = Word.exec(rest.trimStart())?.[0].toLowerCase() ?? /^\s*([&|!])/.exec(rest)?.[1];
  // `chain and resi 45`: the word that joins was read as the value
  const unvalued = /(?:^|[\s(])([a-z_]+\.?)\s+(and|or|not)\s*$/i.exec(before);
  const property = unvalued && propertyOf(unvalued[1].toLowerCase());
  if (property?.isUnsupported) return unread(unvalued![1].toLowerCase())!;
  if (property) return `'${unvalued[1]}' needs a value before '${unvalued[2]}': ${property['@examples'][0]}`;
  const operator = next ? operatorOf(next) : undefined;
  if (operator && operator.type !== h.prefix) {
    if (!before.trim()) return `'${next}' needs a selection before it`;
    if (operator.name !== 'and' && operator.name !== 'or') return wanted(rest) ?? wanted(next!) ?? example;
    const after = rest.trimStart().slice(next!.length).trimStart();
    // `solvent and within 5 of organic`: within has its left side already
    const without = /^(within|near_to|beyond|w\.|nto\.|be\.)\s/i.test(after) && `${before.trimEnd()} ${after}`;
    if (without && operator.name === 'and' && reads(without)) return `leave out the 'and': ${without}`;
    const joined = Word.exec(after)?.[0].toLowerCase() ?? after[0];
    const due = !joined || joined === ')' || operatorOf(joined)?.type === h.binaryLeft;
    return wanted(before) ?? (due ? `'${next}' needs a selection after it` : (unfinished(rest) ?? example));
  }
  const joining = /^(.*?)(and|or|[&|])\s*$/is.exec(before);
  if (joining && !joining[1].trim()) return `'${joining[2]}' needs a selection before it`;
  if (joining && wanted(joining[1])) return wanted(joining[1])!;
  const waiting = wanted(before);
  if (waiting) return waiting;
  if (before.trim() && next && (Reserved.has(next) || Instead[next])) return `join conditions with 'and' or 'or'`;
  if (!rest.trim()) return example;
  if (rest.startsWith(')') && before.split('(').length <= before.split(')').length) return "there is no '(' for it";
  return example;
}

/** The parser's error with the place, in its `line L column C` (what callers read the offset from), and what to write. */
export function explain(
  text: string,
  error: unknown,
  reads: (text: string) => boolean,
  words?: LanguageWords,
): unknown {
  if (!(error instanceof Error)) return error;
  const { message } = error;
  const named = /^(?:keyword|property|operator) '([\w.]+)' not supported(?:, value '([^']*)')?|named '([^']+)'$/.exec(
    message,
  );
  // `A:30-40`: a chain and its residues, as Mol*'s own addresses are written
  const address = /(?:^|[\s(])([a-z0-9]{1,4}):(-?\d+[a-z]?(?:-\d+[a-z]?)?)(?![\w:])/i.exec(text);
  if (address) {
    const [, chain, residues] = address;
    return new Error(`cannot read '${chain}:${residues}': write chain ${chain} and resi ${residues}`);
  }
  if (named) {
    const name = (named[3] ?? (named[1] === 'object' ? named[2] : named[1]) ?? '').toLowerCase();
    if (Instead[name]) return new Error(`${message}: write ${Instead[name]}`);
    if (!(error instanceof UnknownWordError)) return error;
    const near = nearestWord(error.word, OwnWords, words);
    return new UnknownWordError(
      near ? `${message}. Did you mean '${near}'?` : message,
      error.word,
      isCompared(text, error.word),
    );
  }
  const at = /line (\d+) column (\d+)/.exec(message);
  // no place: the parser met the end of the text; else the error says it all itself
  if (!at) return /^expected/.test(message) ? new Error(tooEarly(text)) : error;
  const lines = text.split('\n');
  const line = lines[+at[1] - 1] ?? '';
  const before = line.slice(0, +at[2] - 1);
  const rest = line.slice(+at[2] - 1);
  const shown = rest.length > 24 ? `${rest.slice(0, 24)}…` : rest;
  const what = rest.trim() ? `cannot read '${shown.trimStart()}'` : 'the selection ends too early';
  return new Error(`${what} at ${at[0]}: ${hint(before, rest, reads)}`);
}

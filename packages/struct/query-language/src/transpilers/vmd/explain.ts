/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

import { nearest } from '@molstar/core/util/nearest';
import * as h from '../helper.js';
import { functions } from './functions.js';
import { keywords } from './keywords.js';
import { operators } from './operators.js';
import { properties } from './properties.js';
import { all } from './symbols.js';
import { type LanguageWords, isCompared, nearestWord, UnknownWordError } from '../words.js';

// What a selection that cannot be read says: the word, or where the reading stopped, and what to write in its place.

/** VMD's words, in lower case as VMD writes them. */
export const Words: ReadonlySet<string> = new Set([
  ...h.getReservedWords(properties, keywords, operators),
  ...Object.keys(functions),
  ...['to', 'of', 'as', 'eq', 'ne', 'lt', 'le', 'gt', 'ge'],
]);

/** The ones that are read here. One VMD has and this does not is free: a caller adds it. */
export const OwnWords: ReadonlySet<string> = new Set(
  [...all.Properties, ...all.Operators, ...all.Keywords, 'to', 'of', 'as', 'eq', 'ne', 'lt', 'le', 'gt', 'ge'].map(
    (w) => w.toLowerCase(),
  ),
);

const Joining = new Set(['and', 'or', 'to', 'of', 'as', 'eq', 'ne', 'lt', 'le', 'gt', 'ge']);

/** Words people write that VMD does not have, or that are not read here: what selects it. */
const Instead: Readonly<Record<string, string>> = {
  residue: 'resid 5 (the residue number; `residue` is the count VMD makes itself)',
  ion: 'resname ZN MG (the names of the ions)',
  ions: 'resname ZN MG (the names of the ions)',
  ligand: 'not (protein or nucleic or water)',
  ligands: 'not (protein or nucleic or water)',
  organic: 'not (protein or nucleic or water)',
  polymer: 'protein or nucleic',
  solvent: 'water',
  hetatm: 'hetero',
  hydrogens: 'hydrogen',
  dna: 'nucleic',
  rna: 'nucleic',
  strand: 'sheet',
  loop: 'coil',
  resi: 'resid 45',
  resn: 'resname LYS',
  elem: 'element C',
  symbol: 'element C',
  ss: 'structure H',
  b: 'beta > 30',
  q: 'occupancy < 1',
  id: 'serial 10',
  alt: 'altloc A',
  chainid: 'chain A',
  segid: 'segname A',
  segment: 'segname A',
  calpha: 'name CA',
  ca: 'name CA',
  fragment: 'chain A',
  pfrag: 'chain A',
  nfrag: 'chain A',
  sequence: 'the residues by their numbers (resid 45 to 60)',
};

/** An error about a word, which the text around it may say more of (`explain`). */
class WordError extends Error {
  constructor(
    message: string,
    readonly word: string,
    readonly next: string | undefined,
  ) {
    super(message);
  }
}

/** The names of residues that are likely meant where they stand alone. */
const Residue =
  /^(ALA|ARG|ASN|ASP|CYS|GLN|GLU|GLY|HIS|ILE|LEU|LYS|MET|PHE|PRO|SER|THR|TRP|TYR|VAL|MSE|HOH|D[ACGTU]|[ACGTU])$/;

/** What the text says of a word that was not read: a list or a range written as elsewhere, a value without its word. */
function inContext(text: string, { word, next }: WordError): string | undefined {
  const lower = word.toLowerCase();
  if (Object.hasOwn(properties, lower) && next !== undefined) {
    const written = new RegExp(`(?:^|[\\s(])${lower}\\s+(${h.escapeRegExp(next)}.*)$`, 'im').exec(text)?.[1] ?? '';
    const range = /^(-?[\d.]+)\s*[-:]\s*(-?[\d.]+)/.exec(written);
    if (range) return `a range is written ${lower} ${range[1]} to ${range[2]}`;
    const list = /^[\w']+(?:\s*[+,]\s*[\w']+)+/.exec(written)?.[0];
    if (list) return `values are listed with spaces: ${lower} ${list.split(/\s*[+,]\s*/).join(' ')}`;
    if (properties[lower].isNumeric && /^-?[\d.]+$/.test(next)) {
      const rest = written.slice(next.length).trim();
      return `cannot read '${rest.length > 24 ? `${rest.slice(0, 24)}…` : rest}' after \`${lower} ${next}\``;
    }
    return undefined;
  }
  // `name CA or CB`: the list before it names what it is
  if ((next !== undefined && !Joining.has(next.toLowerCase())) || !/^[A-Z0-9'*]+$/.test(word)) return undefined;
  const before = new RegExp(
    `(?:^|[\\s(])([a-z]+)\\s+[^()<>=]*?[\\w'"*]\\s+(and|or)\\s+(?:not\\s+)?${h.escapeRegExp(word)}(?![\\w'])`,
  ).exec(text);
  const listed = before && nearestProperty(text.slice(0, before.index + before[0].length));
  if (listed) return `'${word}' has no word before it: write ${listed} ${word}`;
  if (Residue.test(word)) return `'${word}' is a name, not a word of VMD: write resname ${word}`;
  if (/^[A-Z][A-Z0-9'*]{1,3}$/.test(word) && !Object.hasOwn(Instead, lower)) {
    return `'${word}' is a name, not a word of VMD: write name ${word} or resname ${word}`;
  }
  return undefined;
}

/** The property of the last list in a text. */
function nearestProperty(text: string): string | undefined {
  const words = text.match(/[a-z]+/g) ?? [];
  return words.reverse().find((w) => Object.hasOwn(properties, w) && !properties[w].isUnsupported && w !== 'structure');
}

/** A property that is known and not read. */
export function unsupported(name: string): Error {
  const write = Instead[name] ? `: write ${Instead[name]}` : '';
  return new Error(`\`${name}\` is not read here${write}`);
}

/** A word, or a number, that begins no condition. `next`: the word after it. */
export function unknownWord(word: string, next: string | undefined): Error {
  return new WordError(wordMessage(word, next).message, word, next);
}

function wordMessage(word: string, next: string | undefined): Error {
  const lower = word.toLowerCase();
  const ps = Object.hasOwn(properties, lower) ? properties[lower] : undefined;
  if (ps?.isUnsupported) return unsupported(lower);
  if (ps) {
    if (!next || Joining.has(next)) return new Error(`\`${lower}\` needs a value: ${ps['@examples'][0]}`);
    if (ps.isNumeric) {
      const insertion = /^(-?\d+)([A-Za-z])$/.exec(next);
      const write = lower === 'resid' && insertion ? `: write resid ${insertion[1]} and insertion ${insertion[2]}` : '';
      return new Error(`\`${lower}\` takes a number, not '${next}'${write}`);
    }
    if (lower === 'structure' && Object.hasOwn(keywords, next)) {
      return new Error(`\`structure\` takes a letter (structure H): write ${next}`);
    }
    if (Words.has(next)) return new Error(`'${next}' is a word of VMD: write ${lower} '${next}'`);
    return new Error(`\`${lower}\` cannot take '${next}': write it in quotes`);
  }
  if (/^[-+.\d]/.test(word)) return new Error(`${word} is compared with nothing an atom has: write resid ${word}`);
  if (Object.hasOwn(Instead, lower)) return new Error(`'${word}' is not a word of VMD: write ${Instead[lower]}`);
  if (Object.hasOwn(functions, lower)) return new Error(`\`${lower}\` takes a value in parentheses: ${lower}(x) < 5`);
  return new Error(notAWord(word, nearest(lower, Words)));
}

const notAWord = (word: string, near: string | undefined) =>
  `'${word}' is not a word of VMD.${near ? ` Did you mean '${near}'?` : " A selection reads like 'chain A and resid 45 to 60'"}`;

/** Neither VMD's, nor a number, nor one that is said how to write. */
const isUnknown = (word: string) =>
  /^[a-z_]\w*$/i.test(word) && !Words.has(word.toLowerCase()) && !Object.hasOwn(Instead, word.toLowerCase());

/** What a text that ends too early still needs. */
function missingAtEnd(text: string): string {
  const last = /(?:^|[\s(])([a-z]+)\s*$/i.exec(text)?.[1].toLowerCase();
  if (last === 'of') return "'of' needs a selection after it: within 5 of protein";
  if (last === 'as') return "'as' needs a selection after it: same residue as name CA";
  const within = /(?:^|[\s(])((?:ex)?within)\s+(?!\d)/i.exec(text)?.[1];
  if (within) return `'${within}' needs a distance: ${within} 5 of protein`;
  if (last === 'within' || last === 'exwithin')
    return `'${last}' needs a distance and a selection: ${last} 5 of protein`;
  if (/(?:^|[\s(])same(\s+[a-z]+)?\s*$/i.test(text))
    return "'same' needs what is the same, and as what: same residue as name CA";
  if (last === 'not') return "'not' needs a condition after it: not protein";
  const bare = text.replace(/"[^"]*"|'[^']*'/g, '');
  if (bare.split('(').length > bare.split(')').length && !/\(\s*$/.test(bare)) return "a ')' is missing at its end";
  return "it reads like 'chain A and resid 45 to 60'";
}

/** What to write for a text that stopped at `rest`, where it is sure what was meant. */
function whatWasMeant(before: string, rest: string, reads: (text: string) => boolean): string | undefined {
  const chain = /(?:^|[\s(])chain\s+(\w+)$/.exec(before);
  const residues = chain && /^:(-?\d+)(?:-(-?\d+))?(?![\w:.-])/.exec(rest);
  if (residues) {
    const range = residues[2] === undefined ? '' : ` to ${residues[2]}`;
    const write = `chain ${chain[1]} and resid ${residues[1]}${range}`;
    return reads(write) ? `write ${write}` : undefined;
  }
  // the word that joins the two is missing: `within 5 protein`, `same residue protein`
  for (const [op, word, example] of [
    [/(?:^|[\s(])((?:ex)?within\s+[\d.]+)$/i, 'of', 'protein'],
    [/(?:^|[\s(])(same\s+[a-z]+)$/i, 'as', 'name CA'],
  ] as const) {
    const start = op.exec(before)?.[1];
    if (!start || !/^\s*[\w(]/.test(rest)) continue;
    const whole = `${start} ${word} ${rest.trim()}`;
    return `'${start}' needs '${word}' after it: write ${reads(whole) ? whole : `${start} ${word} ${example}`}`;
  }
  const within = /(?:^|[\s(])((?:ex)?within)(?:\s+of)?$/i.exec(before)?.[1];
  if (within) return `'${within}' needs a distance: ${within} 5 of protein`;
  const from = /(?:^|[\s(])([a-z]+)\s+(-?[\d.]+)\s*$/.exec(before);
  if (from && Object.hasOwn(properties, from[1]) && /^to\s*(\)|$)/i.test(rest)) {
    return `a range has both ends: ${from[1]} ${from[2]} to ${+from[2] + 10}`;
  }
  if (rest.startsWith(')') && before.split('(').length <= before.split(')').length) return "there is no '(' for it";
  return undefined;
}

/** The parser's error with what it stopped at, in its `line L column C` (what callers read the offset from). */
export function explain(
  text: string,
  error: unknown,
  reads: (text: string) => boolean,
  words?: LanguageWords,
): unknown {
  if (!(error instanceof Error)) return error;
  if (error instanceof WordError) {
    const said = inContext(text, error);
    if (said) return new Error(said);
    if (!isUnknown(error.word)) return error;
    const compared = isCompared(text, error.word);
    return new UnknownWordError(notAWord(error.word, nearestWord(error.word, Words, words)), error.word, compared);
  }
  const at = /line (\d+) column (\d+)/.exec(error.message);
  // no place: the end of the text, or an error that says it all itself
  if (!at) {
    return /^expected/.test(error.message) ? new Error(`the selection ends too early: ${missingAtEnd(text)}`) : error;
  }
  const line = text.split('\n')[+at[1] - 1] ?? '';
  const before = line.slice(0, +at[2] - 1);
  const rest = line.slice(+at[2] - 1);
  const shown = rest.length > 24 ? `${rest.slice(0, 24)}…` : rest;
  const known = whatWasMeant(before, rest, reads);
  const hint = known
    ? `: ${known}`
    : /^,/.test(rest)
      ? ': values are listed with spaces (resname LYS ARG)'
      : /^[-:]\d/.test(rest)
        ? ': a range is written resid 45 to 60'
        : '';
  if (/^\s*(and|or|not)\s*$/i.test(rest))
    return new Error(`the selection ends too early: '${rest.trim()}' needs a condition after it`);
  return new Error(
    rest.trim() ? `cannot read '${shown}' at ${at[0]}${hint}` : `the selection ends too early at ${at[0]}`,
  );
}

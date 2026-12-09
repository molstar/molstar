/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

// The spelling of atoms and keywords, one for addresses (address.ts) and the S-expression codec (codecs/sexpr), so an
// address reads the same inside a spec and alone (_spec/codecs.md "Atoms' spelling"). Words read by one rule in two
// dialects, chosen by the reader and the printer (`atoms`), never by the text:
//
//   true false nil            the booleans and null (JSON's `null`)                     both
//   nan +inf -inf             the numbers JSON lacks                                    both
//   123n -5n                  bigints                                                   both
//   -1 1e5 0.25 .5 +2         a word that parses as a JavaScript decimal number         both
//   "a b" "HBA_HUMAN/1-141"   a string in JSON's grammar, quoted                        both
//   cytoplasm 0x10 94/A       any other word: a string (`strings`), a symbol (`typed`)
//   7.1uM 2eV 94A             the longest decimal number, then a unit: a string (`strings`), a quantity (`typed`)
//   (:$sym a) (:$q nan uM)    the tagged forms, the same in both (with `(:$addr "/a")` and `(:$bytes "…")`)
//   /a/b . .. ./a ../c        an address, absolute or relative: the caller's to read first (`isRelativeWord`); a
//                             string (`strings`), an address atom (`typed`)
//
// A word is printable, non-space code points, no delimiter (`()[]";{},`) and not opening with `:` (a keyword) or `$`
// (reserved). A word that looks like a number but is not JSON's (`+1`, `.5`) is the number JavaScript reads. The
// default dialect, `strings`, reads a text as it was written before the atom objects existed: a residue label with an
// insertion code needs no quotes and a quantity (`2nm`) is a string with no units table. The printer writes a bare word
// only where the reader's dialect gives the atom back, else the tagged form or a quoted string.

import { toBase64 } from '../../util/base64.js';
import type { Atom } from './node.js';
import {
  isAddressAtom,
  isAtomObject,
  isBytes,
  isQuantity,
  isSym,
  type Quantity,
  quantity,
  sym,
  UnitPattern,
} from './values.js';

/** How words read and print: `strings` (the default) a word as a string, `typed` as a symbol or a quantity. */
export type AtomsDialect = 'strings' | 'typed';

/** A JavaScript decimal number, optionally signed (no hex, no `Infinity`, no separators). */
const NumberWord = /^[+-]?(?:[0-9]+(?:\.[0-9]*)?|\.[0-9]+)(?:[eE][+-]?[0-9]+)?$/;
/** The longest decimal number a word opens with, then the rest (a quantity's unit when it is one). */
const QuantityWord = /^([+-]?(?:[0-9]+(?:\.[0-9]*)?|\.[0-9]+)(?:[eE][+-]?[0-9]+)?)(.+)$/;
/** A zero then a radix letter (`0x10`, `0b1`, `0o7`): a number's spelling elsewhere, never a quantity. */
const RadixWord = /^[+-]?0[xXbBoO]/;
const BigIntWord = /^-?[0-9]+n$/;

/** What may be a bare word. */
export const WordPattern = /^[^\p{C}\p{Z}()";[\]{},:$][^\p{C}\p{Z}()";[\]{},]*$/u;
/** A keyword's name written bare (`:name`); any other is quoted (`:"p.ALB"`). */
export const KeywordPattern = /^[A-Za-z_][A-Za-z0-9_-]*$/;
/** What ends a word. */
export const Delimiter = /[ \t\r\n()";[\]{},]/;

/** `Delimiter` by char code, for the readers' loops: a table lookup a character, no regular expression. */
const DelimiterCodes = new Uint8Array(128);
for (const c of ' \t\r\n()";[]{},') DelimiterCodes[c.charCodeAt(0)] = 1;

/** Whether a char code ends a word (`Delimiter`). */
export const isDelimiterCode = (code: number): boolean => code < 128 && DelimiterCodes[code] === 1;

/** A word read as a relative address: `.`, `..`, `./…` or `../…` (never `.5`, a number, or `.x`, a word). */
const RelativeWord = /^\.\.?(?:\/|$)/;

/** Whether a word is a relative address, read as `/a/b` is: a string under `strings`, an address atom under `typed`. */
export const isRelativeWord = (word: string): boolean => RelativeWord.test(word);

const Words: ReadonlyMap<string, Atom> = new Map<string, Atom>([
  ['true', true],
  ['false', false],
  ['nil', null],
  ['nan', Number.NaN],
  ['+inf', Number.POSITIVE_INFINITY],
  ['-inf', Number.NEGATIVE_INFINITY],
]);

/**
 * The atom a bare word reads as in a dialect, or undefined when it is no word. A word opening with `/`, or a relative
 * one (`isRelativeWord`), is an address, the caller's to read first.
 */
export function readWord(word: string, atoms: AtomsDialect = 'strings'): Atom | undefined {
  if (Words.has(word)) return Words.get(word);
  if (NumberWord.test(word)) return Number(word);
  if (BigIntWord.test(word)) return BigInt(word.slice(0, -1));
  if (!WordPattern.test(word)) return undefined;
  return atoms === 'typed' ? (readQuantity(word) ?? sym(word)) : word;
}

/**
 * A quantity word, the longest decimal number then a unit (`7.1uM`, `2eV`, `94A`), or undefined: the unit grammar
 * alone, interning nothing (a number slot reads untrusted strings through it).
 */
export function readQuantity(word: string): Quantity | undefined {
  const m = QuantityWord.exec(word);
  if (!m || !UnitPattern.test(m[2]) || RadixWord.test(word)) return undefined;
  return quantity(Number(m[1]), m[2]);
}

/**
 * Whether a string prints bare: a word that reads back as the same string, with no `/` (a word opening with `/` is an
 * address, the caller's to check; one holding a `/` is quoted so that it never reads as a path: `"HBA_HUMAN/1-141"`).
 * Under `typed` no string does: a word is a symbol there.
 */
export function isBareString(s: string, atoms: AtomsDialect = 'strings'): boolean {
  return atoms === 'strings' && readWord(s) === s && !s.includes('/');
}

/** A number's text: `nan`, `+inf`, `-inf`, `-0`, else as JavaScript prints it. */
function printNumber(v: number): string {
  if (Number.isNaN(v)) return 'nan';
  if (!Number.isFinite(v)) return v > 0 ? '+inf' : '-inf';
  return Object.is(v, -0) ? '-0' : String(v);
}

/** A tagged form's text item: a word when it is one with no `/`, else quoted. */
const tagItem = (s: string) => (WordPattern.test(s) && !s.includes('/') ? s : JSON.stringify(s));

/**
 * An atom's text in a dialect: a string bare when it reads back as itself (`isBareString`), else quoted; an atom object
 * bare where the dialect reads it back (`typed`: a symbol, a finite quantity, not -0, whose unit holds no `/` inside an
 * address), else its tagged form. An address atom is always tagged here: its bare printing is address.ts's
 * (`printAddressAtom`), which re-prints it in the dialect.
 */
export function printAtom(v: Atom, atoms: AtomsDialect = 'strings', inAddress = false): string {
  switch (typeof v) {
    case 'number':
      return printNumber(v);
    case 'bigint':
      return `${v}n`;
    case 'string':
      return isBareString(v, atoms) ? v : JSON.stringify(v);
  }
  if (v === null) return 'nil';
  if (!isAtomObject(v)) return String(v);
  if (isSym(v)) {
    // `.` and `..` read as relative addresses outside an address (inside one, a bare `.` stays a word): tagged there
    const bare =
      atoms === 'typed' &&
      !v.name.includes('/') &&
      !(isRelativeWord(v.name) && !inAddress) &&
      readWord(v.name, atoms) === v;
    return bare ? v.name : `(:$sym ${tagItem(v.name)})`;
  }
  if (isQuantity(v)) {
    const word = `${printNumber(v.value)}${v.unit}`;
    const back = atoms === 'typed' && !(inAddress && v.unit.includes('/')) ? readWord(word, atoms) : undefined;
    const bare = isQuantity(back) && Object.is(back.value, v.value) && back.unit === v.unit && !Object.is(v.value, -0);
    return bare ? word : `(:$q ${printNumber(v.value)} ${tagItem(v.unit)})`;
  }
  if (isAddressAtom(v)) return `(:$addr ${JSON.stringify(v.text)})`;
  if (isBytes(v)) return `(:$bytes "${toBase64(v.data)}")`;
  return String(v);
}

/** A quantity as text (`7.1uM`): what normalization writes for one in a `string` slot. */
export function quantityText(value: number, unit: string): string {
  return `${printNumber(value)}${unit}`;
}

/** The keywords of the tagged atom forms: `(:$sym a)`, `(:$q 7.1 uM)`, `(:$addr "/a/b")`, `(:$bytes "AQI=")`. */
export const TaggedAtomKeys: ReadonlySet<string> = new Set(['$sym', '$q', '$addr', '$bytes']);

/** A key as the printers spell it: `:name`, or `:"…"` when it is not keyword-safe. */
export function printKey(key: string): string {
  return KeywordPattern.test(key) ? `:${key}` : `:${JSON.stringify(key)}`;
}

/**
 * A quoted string from `i` (at its `"`) in JSON's grammar, raw line breaks (CR, LF, CRLF: all `\n`) and tabs allowed:
 * the string and the offset past it, or undefined when it is unterminated or malformed.
 */
export function readQuoted(text: string, i: number, end: number): [string, number] | undefined {
  let j = i + 1;
  while (j < end && text[j] !== '"') j += text[j] === '\\' ? 2 : 1;
  if (j >= end) return undefined;
  const raw = text
    .slice(i, j + 1)
    .replace(/\r\n?/g, '\n')
    .replace(/\n/g, '\\n')
    .replace(/\t/g, '\\t');
  try {
    return [JSON.parse(raw) as string, j + 1];
  } catch {
    return undefined;
  }
}

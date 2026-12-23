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
//   9007199254740993          digits past 2^53 - 1 (no point, no exponent): a bigint       both
//   -1 1e5 0.25 .5 +2         a word that parses as a JavaScript decimal number         both
//   "a b" "HBA_HUMAN/1-141"   a string in JSON's grammar, quoted                        both
//   cytoplasm 0x10 1/2        any other word: a string (`strings`), a symbol (`typed`)
//   7.1uM 2eV 94A 0.01/h      the longest decimal number, then a unit: a string (`strings`), a quantity (`typed`)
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
import { isPastExact, isWholePastExact } from './ids.js';
import type { Atom } from './node.js';
import {
  isAddressAtom,
  isAtomObject,
  isBytes,
  isQuantity,
  isSym,
  isUnitWord,
  type Quantity,
  quantity,
  sym,
  UnitPattern,
} from './values.js';

// the names of values.ts a word's reading calls, bound here: a plain load wherever the module runs (a loader may reach an
// imported binding through its namespace object each use)
const symbolOf = sym;
const quantityOf = quantity;
const isUnitText = isUnitWord;

/** How words read and print: `strings` (the default) a word as a string, `typed` as a symbol or a quantity. */
export type AtomsDialect = 'strings' | 'typed';

// The words' patterns, read by char codes below (`readWord`): a JavaScript decimal number, optionally signed (no hex,
// no `Infinity`, no separators), `^[+-]?(?:[0-9]+(?:\.[0-9]*)?|\.[0-9]+)(?:[eE][+-]?[0-9]+)?$`; a bigint, `^-?[0-9]+n$`.

/** The longest decimal number a word opens with, then the rest (a quantity's unit when it is one). */
const QuantityWord = /^([+-]?(?:[0-9]+(?:\.[0-9]*)?|\.[0-9]+)(?:[eE][+-]?[0-9]+)?)(.+)$/;
/** A zero then a radix letter (`0x10`, `0b1`, `0o7`): a number's spelling elsewhere, never a quantity. */
const RadixWord = /^[+-]?0[xXbBoO]/;

/** What may be a bare word. */
export const WordPattern = /^[^\p{C}\p{Z}()";[\]{},:$][^\p{C}\p{Z}()";[\]{},]*$/u;
/** A keyword's name written bare (`:name`); any other is quoted (`:"p.ALB"`). */
export const KeywordPattern = /^[A-Za-z_][A-Za-z0-9_-]*$/;
/** What ends a word. */
export const Delimiter = /[ \t\r\n()";[\]{},]/;

/** `Delimiter` by char code, for the readers' loops: a table lookup a character, no regular expression. */
export const DelimiterCodes: Uint8Array = new Uint8Array(128);
for (const c of ' \t\r\n()";[]{},') DelimiterCodes[c.charCodeAt(0)] = 1;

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
  // the patterns above, by char codes (a reader's hot path): a number, a bigint and a named word open with a digit, a
  // sign, a dot or `t`, `f`, `n`; any other word skips their tests, and a quantity opens with a number
  const c = word.charCodeAt(0);
  const numeric = isDigit(c) || c === Plus || c === Minus || c === Dot;
  if (numeric || c === LowerT || c === LowerF || c === LowerN) {
    const named = Words.get(word);
    if (named !== undefined) return named;
    if (numeric && numberEnd(word) === word.length) return readNumber(word);
    if (isBigIntWord(word)) return BigInt(word.slice(0, -1));
  }
  if (!isWordText(word)) return undefined;
  if (atoms !== 'typed') return word;
  return (numeric ? readQuantity(word) : undefined) ?? symbolOf(word);
}

/**
 * A quantity word, the longest decimal number then a unit (`7.1uM`, `2eV`, `94A`), or undefined: the unit grammar
 * alone, interning nothing (a number slot reads untrusted strings through it).
 */
export function readQuantity(word: string): Quantity | undefined {
  const end = numberEnd(word);
  if (end === 0) return undefined;
  // the longest number leaves the unit, unless it leaves nothing: the pattern backtracks there (`1e5`: 1 and `e5`)
  if (end === word.length) return readQuantityByPattern(word);
  const unit = word.slice(end);
  if (!isUnitText(unit) || isRadixWord(word)) return undefined;
  return quantityOf(Number(word.slice(0, end)), unit);
}

/** `readQuantity` by its patterns: the rule the char codes follow. */
function readQuantityByPattern(word: string): Quantity | undefined {
  const m = QuantityWord.exec(word);
  if (!m || !UnitPattern.test(m[2]) || RadixWord.test(word)) return undefined;
  return quantity(Number(m[1]), m[2]);
}

const Plus = 43;
const Minus = 45;
const Dot = 46;
const Zero = 48;
const LowerN = 110;
const LowerT = 116;
const LowerF = 102;
const isDigit = (c: number) => c >= Zero && c <= 57;

/**
 * The end of the longest decimal number `word` opens with (`QuantityWord`'s), 0 when it opens with none: a word is a
 * number when it ends there.
 */
function numberEnd(word: string): number {
  let i = 0;
  let c = word.charCodeAt(0);
  if (c === Plus || c === Minus) c = word.charCodeAt(++i);
  if (isDigit(c)) {
    while (isDigit(word.charCodeAt(i))) i++;
    if (word.charCodeAt(i) === Dot) {
      i++;
      while (isDigit(word.charCodeAt(i))) i++;
    }
  } else if (c === Dot && isDigit(word.charCodeAt(i + 1))) {
    i++;
    while (isDigit(word.charCodeAt(i))) i++;
  } else return 0;
  const e = word.charCodeAt(i);
  if (e === 101 || e === 69) {
    let j = i + 1;
    const sign = word.charCodeAt(j);
    if (sign === Plus || sign === Minus) j++;
    if (isDigit(word.charCodeAt(j))) {
      while (isDigit(word.charCodeAt(j))) j++;
      i = j;
    }
  }
  return i;
}

/** A bigint's word, `^-?[0-9]+n$`, by char codes. */
function isBigIntWord(word: string): boolean {
  const n = word.length - 1;
  if (word.charCodeAt(n) !== LowerN) return false;
  let i = word.charCodeAt(0) === Minus ? 1 : 0;
  if (i >= n) return false;
  while (i < n && isDigit(word.charCodeAt(i))) i++;
  return i === n;
}

/** A number's word: digits alone, past the exact range, are a bigint (never rounded); any other a number. */
function readNumber(word: string): number | bigint {
  const n = Number(word);
  // no word of 15 characters is past 2^53
  if (word.length < 16 || Number.isSafeInteger(n)) return n;
  const c = word.charCodeAt(0);
  for (let i = c === Plus || c === Minus ? 1 : 0; i < word.length; i++) if (!isDigit(word.charCodeAt(i))) return n;
  return BigInt(word);
}

/** `RadixWord` by char codes. */
function isRadixWord(word: string): boolean {
  const i = word.charCodeAt(0) === Plus || word.charCodeAt(0) === Minus ? 1 : 0;
  if (word.charCodeAt(i) !== Zero) return false;
  const r = word.charCodeAt(i + 1) | 0x20;
  return r === 120 || r === 98 || r === 111;
}

/** The printable ASCII characters a word never holds: the delimiters but white space. */
const NotInWord = new Uint8Array(128);
for (const c of '()";[]{},') NotInWord[c.charCodeAt(0)] = 1;

/** `WordPattern`, by char codes while the word is printable ASCII. */
function isWordText(word: string): boolean {
  const n = word.length;
  if (n === 0) return false;
  for (let i = 0; i < n; i++) {
    const c = word.charCodeAt(i);
    if (c < 0x21 || c > 0x7e) return WordPattern.test(word);
    if (NotInWord[c]) return false;
  }
  const first = word.charCodeAt(0);
  return first !== 58 && first !== 36;
}

/**
 * Whether a string prints bare: a word that reads back as the same string, with no `/` (a word opening with `/` is an
 * address, the caller's to check; one holding a `/` is quoted so that it never reads as a path: `"HBA_HUMAN/1-141"`).
 * Under `typed` no string does: a word is a symbol there.
 */
export function isBareString(s: string, atoms: AtomsDialect = 'strings'): boolean {
  return atoms === 'strings' && readWord(s) === s && !s.includes('/');
}

/**
 * A number's text: `nan`, `+inf`, `-inf`, `-0`, a whole one past the exact range with an exponent (`2e+16`: its digits
 * alone are a bigint's), else as JavaScript prints it.
 */
function printNumber(v: number): string {
  if (Number.isNaN(v)) return 'nan';
  if (!Number.isFinite(v)) return v > 0 ? '+inf' : '-inf';
  if (isWholePastExact(v)) return v.toExponential();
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
      return isPastExact(v) ? String(v) : `${v}n`;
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

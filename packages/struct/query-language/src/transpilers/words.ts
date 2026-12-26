/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

import * as P from '@molstar/core/util/monadic-parser';
import { nearest } from '@molstar/core/util/nearest';
import type { Expression } from '../language/expression.js';

// Words a caller adds to a language (`TranspileOptions.words`). The grammars are made once and know none of them: each
// has an alternative that asks the call's lookup, and reads what may follow such a word as the language writes it.

/** How a word's value is compared, however the language spells it. */
export type WordComparison = '=' | '!=' | '>' | '<' | '>=' | '<=';

/** What an added word is: one or more of these. */
export interface LanguageWord {
  /** A person's name for atoms: in a list of values it is a value (`name CA`, with a selection saved as CA). */
  readonly isName?: boolean;
  /** What the word alone selects. */
  select?(): Expression;
  /** The atoms whose value compares: `conservation > 0.8`; with `=`, any of the values (`site active+binding`). */
  compare?(op: WordComparison, values: readonly string[]): Expression;
  /** What it selects of the selection after it, as PyMOL's `byres`. */
  of?(operand: Expression): Expression;
}

/** The words added to a language, asked by name (in any case). */
export interface LanguageWords {
  get(name: string): LanguageWord | undefined;
  /** Their names and others a misspelled word may have been meant as. */
  readonly names?: Iterable<string>;
  /** One was read whose values are of what is loaded: what the text compiled to is of that alone. */
  readonly live?: boolean;
}

/** The form of an added word's name: one word of every language, never the start of another token (`c.`, `A:12`). */
export const WordName = /^[a-z][a-z0-9_]*$/i;

/** A word that a text uses and nothing has: what a caller says how to add. */
export class UnknownWordError extends Error {
  override name = 'UnknownWordError';
  constructor(
    message: string,
    readonly word: string,
    /** It stands where a value is compared: `conservation > 0.8`. */
    readonly compared: boolean,
  ) {
    super(message);
  }
}

const Name = /[A-Za-z_][A-Za-z0-9_]*(?![A-Za-z0-9_.'])/;

/** An added word that has `use`, at the parser; fails where the next word is none. */
export function addedWord<K extends keyof LanguageWord>(
  words: () => LanguageWords | undefined,
  use: K,
): P.MonadicParser<{ readonly name: string; readonly word: LanguageWord & Required<Pick<LanguageWord, K>> }> {
  return P.MonadicParser.regexp(Name).chain((name: string) => {
    const word = words()?.get(name);
    return word?.[use] ? P.MonadicParser.of({ name, word }) : P.MonadicParser.fail('an added word');
  }) as P.MonadicParser<any>;
}

/** A word with a value and nothing it is compared with. */
export const needsComparison = (name: string) =>
  new Error(`'${name}' has a value for each residue: compare it, as in ${name} > 0.5`);

/** Whether the word is followed by what compares it, in a text. */
export function isCompared(text: string, word: string): boolean {
  const at = new RegExp(`(?<![\\w.])${word}\\s*(?:[<>!]=?|=)`, 'i');
  return at.test(text);
}

/** The nearest of the words, the caller's names first. */
export function nearestWord(word: string, own: Iterable<string>, words: LanguageWords | undefined): string | undefined {
  const lower = word.toLowerCase();
  return (words?.names && nearest(lower, words.names)) ?? nearest(lower, own);
}

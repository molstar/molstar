/**
 * Copyright (c) 2026 Mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

import { MonadicParser } from '@molstar/core/util/monadic-parser';

// A selection's text may be somebody else's, so reading it takes a time that grows with its length: what a grammar
// tries again at a place is remembered, and what is said of a text that was not read looks at a short one alone.

/** The longest text read as a selection, in letters: a list of 20,000 residues, each with its chain. */
export const MaxQueryText = 600_000;
/** The most brackets in one another. */
const MaxNesting = 200;
/** A longer text that was not read is said by its place alone. */
const MaxExplained = 2000;

/** Throws for a text that is not read at all. */
export function checkQueryText(text: string): void {
  if (text.length > MaxQueryText)
    throw new Error(`the selection is too long: ${text.length} letters, ${MaxQueryText} at most`);
  let depth = 0;
  for (let i = 0; i < text.length; i++) {
    const c = text[i];
    if (c === '(' || c === '[' || c === '{') depth++;
    else if ((c === ')' || c === ']' || c === '}') && depth > 0) depth--;
    if (depth > MaxNesting) throw nestedTooDeep();
  }
}
const nestedTooDeep = () => new Error(`the selection has more than ${MaxNesting} parts in one another`);

/** One for each reading: what a grammar remembers is of the words and the text it reads now. */
let reading = 0;

/** `rule`, asked once at a place: a grammar that tries several rules there may read the same after each. */
export function remembered<T>(rule: MonadicParser<T>): MonadicParser<T> {
  let of = -1;
  let text = '';
  const results = new Map<number, MonadicParser.Result<T>>();
  return new MonadicParser((input, i) => {
    if (of !== reading || text !== input) {
      of = reading;
      text = input;
      results.clear();
    }
    let result = results.get(i);
    if (!result) {
      const at = reading;
      result = rule._(input, i);
      // (a word's own text may have been read meanwhile)
      if (of === at && text === input) results.set(i, result);
    }
    // (who asks writes into it)
    return { ...result };
  });
}

/** Reads `text`; what it throws is said by `explain`, where the text is short enough to look at. */
export function readQueryText<T>(text: string, read: () => T, explain: (error: unknown) => unknown): T {
  checkQueryText(text);
  reading++;
  try {
    return read();
  } catch (e) {
    if (e instanceof RangeError) throw nestedTooDeep();
    throw text.length > MaxExplained ? inShort(e) : explain(e);
  } finally {
    reading++;
  }
}

function inShort(error: unknown): unknown {
  if (!(error instanceof Error)) return error;
  if (error.message.length > 400) error.message = `${error.message.slice(0, 400)}…`;
  const [, at, got] =
    /^expected.* at (line \d+ column \d+), got '(?:\.\.\.)?(.*?)(?:\.\.\.)?'$/s.exec(error.message) ?? [];
  if (at) return new Error(`cannot read '${got}' at ${at}`);
  return /^expected/.test(error.message) ? new Error('the selection ends too early') : error;
}

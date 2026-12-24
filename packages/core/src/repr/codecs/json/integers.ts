/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

// JSON text whose long integers stay exact (_spec/codecs.md "Codecs", JSON, Long integers): `JSON.parse` gives digits
// past 2^53 - 1 as a rounded double. Only a text that holds such digits pays for the reviver (tens of times slower).

/** A text with a long integer, in an engine whose reviver is not given a number's own text: it cannot be read exactly. */
export class InexactJsonError extends Error {}

// what may stand before and after a bare number; a match inside a string costs the reviver, never a value
const LongDigits = /(?:^|[\s,:[-])\d{16,}(?:$|[\s,\]}])/;
const Digits = /^-?\d+$/;

type Reviver = (key: string, value: unknown, context?: { readonly source?: string }) => unknown;

const exact: Reviver = (_key, value, context) => {
  // past the exact range a double is whole or infinite (400 digits): its own text says which it was
  if (typeof value !== 'number' || Math.abs(value) <= Number.MAX_SAFE_INTEGER) return value;
  const source = context?.source;
  if (source === undefined) throw new InexactJsonError('This engine cannot read an integer past 2^53 - 1 exactly');
  return Digits.test(source) ? BigInt(source) : value;
};

/**
 * `JSON.parse`, digits past 2^53 - 1 as a bigint (a point or an exponent means a number). Throws as it does, and
 * `InexactJsonError` rather than round; a `RangeError` for a text nested past the reviver's stack.
 */
export function parseJsonExact(text: string): unknown {
  return LongDigits.test(text) ? JSON.parse(text, exact as (key: string, value: unknown) => unknown) : JSON.parse(text);
}

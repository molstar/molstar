/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

// Integers past 2^53 - 1 as Seq* holds them (_spec/data.md "Data", Long integers): an id is a name, so a field, a rule
// and a query hold its digits, as text; a measured value is its nearest number. No other reader decides.

import { isPastExact } from '@molstar/core/repr/tree';

/** Whether a value is a long integer: one in a field makes the whole field text, its short ids too. */
export const isLongId = (v: unknown): v is bigint => typeof v === 'bigint' && isPastExact(v);

/** A value as a field holds it: a bigint its number while exact, else its digits; anything else as it is. */
export const heldAtom = <T>(v: T): Exclude<T, bigint> | number | string =>
  typeof v === 'bigint' ? (isLongId(v) ? String(v) : Number(v)) : (v as Exclude<T, bigint>);

/** A measured value: a bigint its nearest number; anything else as it is. */
export const measured = <T>(v: T): Exclude<T, bigint> | number =>
  typeof v === 'bigint' ? Number(v) : (v as Exclude<T, bigint>);

const NumberText = /^\s*[-+]?(\d+\.?\d*|\.\d+)([eE][-+]?\d+)?\s*$/;
const DigitsText = /^\s*[-+]?\d+\s*$/;

/**
 * What orders a value that is a number or reads as one, compared with `<` (a bigint minus a number throws): the number,
 * or digits past 2^53 - 1 as a bigint, so two neighbouring ids never tie; undefined when it reads as none.
 */
export function orderValue(v: string | number | bigint): number | bigint | undefined {
  if (typeof v !== 'string') return v;
  if (!NumberText.test(v)) return undefined;
  const n = Number(v);
  return Number.isSafeInteger(n) || !DigitsText.test(v) ? n : BigInt(v.trim());
}

/** A value as JSON text, a bigint its digits (JSON lacks one): to measure, compare or say, never to read back. */
export const jsonText = (v: unknown): string =>
  JSON.stringify(v, (_, x) => (typeof x === 'bigint' ? String(x) : ArrayBuffer.isView(x) ? Array.from(x as never) : x));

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

/** Whether an operand is an integer said exactly: a number past 2^53 - 1 may be an id already rounded. */
export const isIntegerOperand = (v: unknown): v is number | bigint => typeof v === 'bigint' || Number.isSafeInteger(v);

/**
 * How an operand (a rule's, a filter's, a query's, a template's; a list: any of its atoms) meets a field's value: the
 * same atom, or, an integer against text, the same digits: a field with one long id is text whole, its 5 the text `5`.
 * A missing value (undefined) fits nothing.
 */
export function operandFits(v: unknown): (x: unknown) => boolean {
  if (Array.isArray(v)) {
    const each = v.map(operandFits);
    return (x) => each.some((f) => f(x));
  }
  const held = heldAtom(v);
  const digits = isIntegerOperand(v) ? String(v) : undefined;
  return (x) => {
    if (x === undefined) return false;
    const y = heldAtom(x);
    return y === held || Object.is(y, held) || (digits !== undefined && y === digits);
  };
}

/**
 * How an operand meets an element's key (`:id`; a list: any of its atoms): the same atom, a long id by its digits. A
 * key is an identity, no field: 1 (a row's number) and `1` (an id written as text) are two elements of one annotation.
 */
export function keyFits(v: unknown): (x: string | number) => boolean {
  if (Array.isArray(v)) {
    const each = v.map(keyFits);
    return (x) => each.some((f) => f(x));
  }
  const held = heldAtom(v);
  return (x) => x === held;
}

/**
 * How an operand meets the key of a list's row: as an identity (`keyFits`); in a list whose ids are all text
 * (`textIds`), where no key is a number, an integer also by its digits, as in a field (_spec/data.md "Data", Long integers).
 */
export function idFits(v: unknown): (key: string | number, textIds: boolean | undefined) => boolean {
  const key = keyFits(v);
  const text = operandFits(v);
  return (x, textIds) => (textIds ? text(x) : key(x));
}

/** Whether a field's value is of a kind an atom is compared with (its own, or text for an integer) and is another one. */
export function operandDiffers(v: unknown): (x: unknown) => boolean {
  const fits = operandFits(v);
  const type = typeof heldAtom(v);
  const integer = isIntegerOperand(v);
  return (x) => {
    const t = typeof heldAtom(x);
    return (t === type || (integer && t === 'string')) && !fits(x);
  };
}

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

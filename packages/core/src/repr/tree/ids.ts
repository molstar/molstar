/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

// Integer ids (_spec/README.md "Values", Integer ids): an id is a name, compared, looked up, sorted (with `<`: a bigint
// minus a number throws) and printed, never added or used as a size. Its range is 0 to 2^64 - 1 and it has one form: a
// number while that is exact (to 2^53 - 1), else a bigint, so 5 and 5n are never two ids.

/** The largest id, 2^64 - 1. */
export const MaxIntegerId = 0xffff_ffff_ffff_ffffn;

/**
 * An integer id in its one form: a number to 2^53 - 1, a bigint past it; undefined when `v` is none (not an integer,
 * below 0, past 2^64 - 1, or a number past 2^53 - 1, which may be a neighbour's id already rounded).
 */
export function integerId(v: unknown): number | bigint | undefined {
  // `+ 0`: the id 0 is never -0
  if (typeof v === 'number') return Number.isSafeInteger(v) && v >= 0 ? v + 0 : undefined;
  if (typeof v !== 'bigint' || v < 0n || v > MaxIntegerId) return undefined;
  return v <= Number.MAX_SAFE_INTEGER ? Number(v) : v;
}

/** Whether a number is whole and past the exact range: its digits alone would read as a bigint, another value. */
export const isWholePastExact = (v: number): boolean => Number.isInteger(v) && !Number.isSafeInteger(v);

/** Whether a bigint is past the range where a number is exact. */
export const isPastExact = (v: bigint): boolean => v > Number.MAX_SAFE_INTEGER || v < Number.MIN_SAFE_INTEGER;

/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

/**
 * One node's fold between two flattened row lists (tree §3): the rows under the node at `at` shown (`open`) or hidden
 * as one block of `count` rows, everything else the same.
 */
export interface Fold {
  readonly at: number;
  readonly count: number;
  readonly open: boolean;
}

/**
 * The change from `prev` to `next` as the fold of the row `key`, or undefined when it is anything else (a filter, an
 * expand-all, rows loaded elsewhere): only a fold is animated. Checked by the ends of the block, not row by row: the
 * row before it is the node in both lists, every row of the block is deeper than it, and the row after the block is
 * the same in both.
 */
export function foldOf<R>(
  prev: readonly R[],
  next: readonly R[],
  key: string,
  keyOf: (row: R) => string,
  levelOf: (row: R) => number,
): Fold | undefined {
  const open = next.length > prev.length;
  const short = open ? prev : next;
  const long = open ? next : prev;
  const count = long.length - short.length;
  if (count <= 0) return undefined;
  let at = -1;
  for (let i = 0; i < short.length; i++) {
    if (keyOf(short[i]) === key) {
      at = i;
      break;
    }
  }
  if (at < 0 || keyOf(long[at]) !== key) return undefined;
  const level = levelOf(long[at]);
  for (let j = 1; j <= count; j++) if (levelOf(long[at + j]) <= level) return undefined;
  if (at + 1 < short.length && keyOf(short[at + 1]) !== keyOf(long[at + 1 + count])) return undefined;
  return { at, count, open };
}

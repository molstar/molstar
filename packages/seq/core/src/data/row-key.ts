/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

// The key of a list's row (_spec/data.md "Data", Protocol: a row's identity). No other reader makes one, so a row has
// one key in the marks, the cards, the counts and a structure's rows.

import type { RangesList } from './protocol.js';

/**
 * A row's key: its id, as its source wrote it (a number where `idNumber` says so), else its row number: `#<row>` in a
 * list that has ids, where a number is an id's; undefined when it has neither.
 */
export function rowKey(t: RangesList, i: number): string | number | undefined {
  const id = t.id?.get(i);
  if (id !== null && id !== undefined) return t.idNumber?.[i] ? Number(id) : id;
  const row = t.row?.[i];
  return row !== undefined && t.id ? `#${row}` : row;
}

/** Whether a list holds its ids as text alone: an integer then finds one by its digits (`idFits`). */
export const hasTextIds = (t: RangesList): boolean => t.id !== undefined && t.idNumber === undefined;

/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

// The key order of the S-expression printing (_spec/codecs.md "Codecs", S-expressions: Canonical order): as a record
// holds its keys (`held`, the default), or canonical (`declared`): the keys its place declares in their declared order
// (a node's params by its kind, a record's fields, a table's columns), then every key nothing declares (custom data, an
// `any`, an extension's params, all without a language) sorted as the hash sorts them. The printer passes each place's
// declaration down as it walks (print.ts), so equal trees print alike, shared records or not.

import type { Fields } from '../../schema/index.js';
import type { ValueRecord } from '../../tree/index.js';

/** The order of keys: as each record holds them, or canonical. */
export type KeyOrder = 'held' | 'declared';

/** A record's keys as it holds them, `undefined` ones absent (as in JSON and the hash). */
export const heldKeys = (r: ValueRecord): string[] => Object.keys(r).filter((k) => r[k] !== undefined);

/** A record's keys in `order`: under `declared`, those `fields` declares first in their order, then the rest sorted. */
export function orderedKeys(order: KeyOrder, r: ValueRecord, fields?: Fields): string[] {
  const held = heldKeys(r);
  if (order === 'held') return held;
  held.sort();
  if (!fields) return held;
  const first = Object.keys(fields).filter((k) => Object.hasOwn(r, k) && r[k] !== undefined);
  return [...first, ...held.filter((k) => !Object.hasOwn(fields, k))];
}

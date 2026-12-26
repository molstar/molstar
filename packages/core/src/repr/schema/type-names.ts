/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

// A param type as people read it (_spec/schema.md "Validation"): the names and hints an issue's message gives.

import { nearest } from '../../util/nearest.js';
import type { ColumnSpec, ParamType, RefType } from './language.js';

export function columnHint(t: ColumnSpec): string {
  if (t.of === 'category') return t.missing ? 'a string or nil' : 'a string';
  if (t.of === 'float32' || t.of === 'float64') return 'a number, or nil (NaN) for a missing value';
  if (t.of === 'uint64') return 'an integer from 0 to 2^64 - 1 (a number past 2^53 - 1 is not exact: write its digits)';
  return `an integer of ${t.of}`;
}

/** What a reference's slot takes, for a hint: `an address of a sequence`, `an id of a state in states`. */
export function refHint(t: RefType): string {
  const of = t.kinds?.length ? ` of a ${t.kinds.slice(0, 8).join(' or ')}` : '';
  return t.in !== undefined ? `an id${of} in ${t.in}` : `an address${of}: /a/b`;
}

/** A param type as people read it (`integer ≥ 1`, `"a" | "b"`, `list of string`, `int32 column`). */
export function typeName(t: ParamType): string {
  switch (t.type) {
    case 'string':
      if (t.enum) return t.enum.map((e) => JSON.stringify(e)).join(' | ');
      return t.pattern !== undefined ? `string matching ${t.pattern}` : 'string';
    case 'number':
    case 'integer': {
      const r = [t.min !== undefined ? `≥ ${t.min}` : '', t.max !== undefined ? `≤ ${t.max}` : ''].filter(Boolean);
      return [t.long ? `long ${t.type}` : t.type, ...r].join(' ') + (t.unit !== undefined ? ` in ${t.unit}` : '');
    }
    case 'symbol':
      if (t.enum) return t.enum.join(' | ');
      return t.pattern !== undefined ? `symbol matching ${t.pattern}` : 'symbol';
    case 'quantity':
      return t.unit !== undefined ? `quantity in ${t.unit}` : 'quantity';
    case 'list':
      return `list of ${typeName(t.of)}`;
    case 'record':
      return `record (${Object.keys(t.fields).join(', ')})`;
    case 'map':
      return `map of ${typeName(t.of)}`;
    case 'union':
      return t.of.map(typeName).join(' or ');
    case 'node':
      return `${t.language} node${t.kinds ? ` (${t.kinds.join(', ')})` : ''}`;
    case 'ref': {
      const kinds = t.kinds ? ` (${t.kinds.join(', ')})` : '';
      return t.in !== undefined ? `id in ${t.in}${kinds}` : `address${kinds}`;
    }
    case 'column':
      return `${t.of} column`;
    case 'table':
      return `table (${Object.keys(t.columns).join(', ')})`;
    default:
      return t.type;
  }
}

/** A name or a value of the tree in a message: 40 characters at most, no control characters (a tree is untrusted). */
export const quoted = (v: string) => `\`${v.length > 40 ? `${v.slice(0, 39)}…` : v}\``.replace(/[\p{Cc}\p{Cf}]/gu, '');

/** What an unknown name is not ("a param it has"), with the nearest of the names there are. */
export function unknownName(name: string, what: string, names: readonly string[]): string {
  const near = nearest(name.slice(0, 80), names);
  return `${quoted(name)} is not ${what}${near === undefined ? '' : `: did you mean ${quoted(near)}?`}`;
}

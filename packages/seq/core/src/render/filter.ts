/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

import type { Node } from '@molstar/core/repr/tree';
import { idFits, operandFits } from '@molstar/seq-core/theme/ids';

// A layer's data filter read row by row (_spec/themes-and-queries.md "Themes", Filters): the query's form after its annotation,
// as the query sublanguage evaluates it on items (`item` by `:id` or a field, `except`, `intersect`, `merge`), compiled once a
// prepare to a predicate over a row's key and fields. A form it cannot read row by row filters nothing and is said.

/** A row as a filter reads it: its element key and a field's value. */
export interface FilterRow {
  readonly key: string | number;
  /** Its list's ids are all text: an integer finds one by its digits (`idFits`). */
  readonly textIds?: boolean;
  field(name: string): string | number | undefined;
}

export type RowFilter = (row: FilterRow) => boolean;

const isNode = (v: unknown): v is Node => typeof v === 'object' && v !== null && !Array.isArray(v) && 'kind' in v;

/** The predicate of a filter form; undefined for a form not read row by row (a location, a range). */
export function compileRowFilter(form: Node): RowFilter | undefined {
  const params = form.params ?? {};
  switch (form.kind) {
    case 'item': {
      if (!Object.keys(params).length) return undefined;
      const { id, ...fields } = params;
      const key = id === undefined ? undefined : idFits(id);
      const fits = Object.keys(fields).map((k) => [k, operandFits(fields[k])] as const);
      return (row) => {
        if (key && !key(row.key, row.textIds)) return false;
        for (const [k, f] of fits) if (!f(row.field(k))) return false;
        return true;
      };
    }
    case 'except': {
      // one operand: the rows it rejects; several: the first's rows the others reject
      const of = params.of;
      const ops = Array.isArray(of) ? of : [of];
      const parts: RowFilter[] = [];
      for (const o of ops) {
        const f = isNode(o) ? compileRowFilter(o) : undefined;
        if (!f) return undefined;
        parts.push(f);
      }
      if (!parts.length) return undefined;
      if (parts.length === 1) return (row) => !parts[0](row);
      const [first, ...rest] = parts;
      return (row) => first(row) && !rest.some((f) => f(row));
    }
    case 'intersect':
    case 'merge': {
      const of = params.of;
      if (!Array.isArray(of)) return undefined;
      const parts: RowFilter[] = [];
      for (const o of of) {
        const f = isNode(o) ? compileRowFilter(o) : undefined;
        if (!f) return undefined;
        parts.push(f);
      }
      return form.kind === 'intersect' ? (row) => parts.every((f) => f(row)) : (row) => parts.some((f) => f(row));
    }
    default:
      return undefined;
  }
}

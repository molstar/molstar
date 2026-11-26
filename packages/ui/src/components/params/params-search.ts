/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

import { derive, type ReadonlyState } from '@molstar/core/reactive';
import type { ParamDefinition as PD } from '@molstar/core/util/param-definition';
import { labelOf } from './params-place.js';

/**
 * The words of a (normalized) search a level does not match: a search's words may each match at any level of a row's
 * path (a settings group, a nested group, the row's own label or description), so "perf qua" finds Performance ›
 * Quality. Each level takes the words its text contains and passes the rest down; nothing left: the level shows whole.
 */
export function searchRest(text: string, q: string): string {
  if (!q) return q;
  const t = text.toLowerCase();
  if (!q.includes(' ')) return t.includes(q) ? '' : q;
  return q
    .split(' ')
    .filter((w) => w && !t.includes(w))
    .join(' ');
}

/**
 * A search over a form's params (styles §8, settings): which rows show, by their path in the form (`/name`, a group's
 * `/group/name`, a choice's case `/choice:case/name`), and whether any does. One walk per search text and values: rows,
 * sections, folds and settings groups read it instead of walking again each.
 */
export interface ParamsSearch {
  /** The words left for the rows (normalized; '' when the scope took them all: every row shows). */
  readonly query: string;
  readonly rows: ReadonlyMap<string, boolean>;
  /** Some row shows. */
  readonly any: boolean;
}

export interface ParamsSearchOptions {
  /** The current values (the form's): a `hideIf` that holds hides its row, a choice is searched in its chosen case. */
  readonly values?: Record<string, unknown>;
  /** A title above the params (a settings group's): it takes the words it contains first. */
  readonly scope?: string;
}

/**
 * The one search over params (styles §8), for `ParamsForm` and settings alike; none (undefined) for blank text. The text
 * is normalized (trimmed, lower case, single spaces); `scope` takes the words it contains, the rest go to the rows: a
 * row shows when its label and description take every word left, or a row inside it shows (its words passed down).
 * Rows that are never shown are never counted: hidden params, plain values, a `hideIf` that holds on the `values` (the
 * form's, a group's own), a choice's other cases. A choice also shows when one of its options' labels (or ids) takes
 * the words. Without `values`, hideIfs are not asked and every case of a choice is searched.
 */
export function searchParams(
  params: PD.Params,
  text: string,
  options: ParamsSearchOptions = {},
): ParamsSearch | undefined {
  const normalized = text.trim().toLowerCase().replace(/\s+/g, ' ');
  if (!normalized) return undefined;
  const query = options.scope === undefined ? normalized : searchRest(options.scope, normalized);
  const rows = new Map<string, boolean>();
  const any = searchLevel(params, query, options.values, '', rows);
  return { query, rows, any };
}

/** The cases a choice maps to, by option: `map` may build its params each call, so it runs once per option. */
const mappedCases = new WeakMap<PD.Mapped<any>, Map<string, PD.Any>>();

function caseOf(param: PD.Mapped<any>, option: string): PD.Any {
  let cases = mappedCases.get(param);
  if (!cases) mappedCases.set(param, (cases = new Map()));
  let inner = cases.get(option);
  if (!inner) cases.set(option, (inner = param.map(option)));
  return inner;
}

function searchLevel(
  params: PD.Params,
  q: string,
  values: Record<string, unknown> | undefined,
  path: string,
  rows: Map<string, boolean>,
): boolean {
  let any = false;
  for (const k of Object.keys(params)) {
    const p = params[k];
    if (p.isHidden || p.type === 'value') continue;
    if (values && p.hideIf?.(values)) continue;
    if (searchRow(k, p, q, values ? (values[k] as any) : undefined, !!values, `${path}/${k}`, rows)) any = true;
  }
  return any;
}

function searchRow(
  name: string,
  param: PD.Any,
  q: string,
  value: any,
  hasValues: boolean,
  path: string,
  rows: Map<string, boolean>,
): boolean {
  // Converted: its row is what it converts to (`ParamRow`).
  const p: PD.Any =
    param.type === 'converted'
      ? ({ ...param.converted, label: param.converted.label ?? labelOf(name, param) } as PD.Any)
      : param;
  const rest = q && searchRest(p.description ?? '', searchRest(labelOf(name, p), q));
  let shown = !rest;
  if (p.type === 'group') {
    if (searchLevel(p.params, rest, hasValues ? (value ?? {}) : undefined, path, rows)) shown = true;
  } else if (p.type === 'mapped') {
    if (rest && p.select.options.some(([id, label]) => !searchRest(label, rest) || !searchRest(id, rest))) shown = true;
    const cases = hasValues
      ? value?.name !== undefined
        ? [value.name as string]
        : []
      : p.select.options.map((o) => o[0]);
    for (const option of cases) {
      const inner = caseOf(p, option);
      const at = `${path}:${option}`;
      const found =
        inner.type === 'group'
          ? searchLevel(inner.params, rest, hasValues ? (value?.params ?? {}) : undefined, at, rows)
          : searchRow(option, inner, rest, value?.params, hasValues, at, rows);
      if (found) shown = true;
    }
  }
  rows.set(path, shown);
  return shown;
}

/**
 * A form's search as a state (styles §8, long forms): `searchParams` over its params and current values, again as the
 * text or the values change, its `scope` (a section's or a group's title) taking its words first. The one pattern a
 * long form's search field drives: `ParamsForm`'s `search`, and a host's sections reading `any` to show or hide.
 */
export function formSearch(
  form: { readonly params: PD.Params; readonly values: ReadonlyState<Record<string, unknown>> },
  text: ReadonlyState<string>,
  scope?: string,
): ReadonlyState<ParamsSearch | undefined> {
  return derive([text, form.values], (t, values) =>
    searchParams(form.params, t, { values, ...(scope !== undefined ? { scope } : {}) }),
  );
}

/**
 * The rows a form shows at its top level (styles §8, no heading over one row): its params that are neither hidden nor a
 * `hideIf` that holds on `values`. A section or a form of one row draws no heading over it: the row's own label names it.
 */
export function shownRows(params: PD.Params, values?: Record<string, unknown>): number {
  let n = 0;
  for (const p of Object.values(params)) {
    if (p.isHidden) continue;
    if (values && p.hideIf?.(values)) continue;
    n++;
  }
  return n;
}

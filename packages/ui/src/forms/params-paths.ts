/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

import { ParamDefinition as PD } from '@molstar/core/util/param-definition';

/**
 * Paths into a form's values, as the form's rows have them (`ParamsFormModel.error`'s): a param's name, a group's
 * params under `group/name`, a mapped value's case's params under `mapped:case/name` (the case is the step into the
 * value's `params`).
 */
export interface PathStep {
  name: string;
  /** The case of a mapped param the next steps are inside of. */
  case?: string;
}

export function parsePath(path: string): PathStep[] {
  return path
    .split('/')
    .filter(Boolean)
    .map((s) => {
      const i = s.indexOf(':');
      return i < 0 ? { name: s } : { name: s.slice(0, i), case: s.slice(i + 1) };
    });
}

/** The value at a path in a form's values; undefined when the path leads nowhere (another case of a mapped value). */
export function valueAt(values: unknown, steps: readonly PathStep[]): unknown {
  let v: any = values;
  for (const s of steps) {
    v = v?.[s.name];
    if (s.case !== undefined) v = v?.name === s.case ? v.params : undefined;
    if (v === undefined) return undefined;
  }
  return v;
}

/** The values with the value at a path replaced (new objects along the path); unchanged when the path leads nowhere. */
export function withValueAt<V>(values: V, steps: readonly PathStep[], value: unknown): V {
  const update = (v: any, i: number): any => {
    if (i === steps.length) return value;
    const s = steps[i];
    const at = v?.[s.name];
    if (s.case === undefined) return { ...v, [s.name]: update(at, i + 1) };
    if (at?.name !== s.case) return v;
    return { ...v, [s.name]: { ...at, params: update(at.params, i + 1) } };
  };
  return update(values, 0);
}

/** The param at a path (the one a row of that path draws); undefined when it leads nowhere. */
export function paramAt(params: PD.Params, steps: readonly PathStep[]): PD.Any | undefined {
  let level: PD.Params | undefined = params;
  let param: PD.Any | undefined;
  for (const s of steps) {
    param = level?.[s.name];
    if (!param) return undefined;
    if (s.case !== undefined) {
      if (param.type !== 'mapped') return undefined;
      param = param.map(s.case);
    }
    level = param.type === 'group' ? param.params : undefined;
  }
  return param;
}

/** What differs from the defaults: the paths of the params (leaves), and of every row that holds one. */
export interface Changes {
  readonly leaves: readonly string[];
  readonly rows: ReadonlySet<string>;
}

/**
 * The params whose value differs from the default: a group's by its own params, a mapped value's (the same case as the
 * default's, a group) by the case's params, any other whole.
 */
export function changesOf(params: PD.Params, values: unknown, defaults: unknown): Changes {
  const leaves: string[] = [];
  const rows = new Set<string>();
  const walk = (ps: PD.Params, v: any, d: any, base: string) => {
    for (const k of Object.keys(ps)) {
      const p = ps[k];
      if (p.isHidden || p.type === 'value') continue;
      const path = base ? `${base}/${k}` : k;
      const before = leaves.length;
      if (p.type === 'group') {
        walk(p.params, v?.[k], d?.[k], path);
      } else if (p.type === 'mapped' && v?.[k]?.name !== undefined && v[k].name === d?.[k]?.name) {
        const inner = p.map(v[k].name);
        if (inner.type === 'group') walk(inner.params, v[k].params, d[k].params, `${path}:${v[k].name}`);
        else if (!PD.isParamEqual(inner, v[k].params, d[k].params)) leaves.push(path);
      } else if (!PD.isParamEqual(p, v?.[k], d?.[k])) {
        leaves.push(path);
      }
      if (leaves.length > before) rows.add(path);
    }
  };
  walk(params, values, defaults, '');
  return { leaves, rows };
}

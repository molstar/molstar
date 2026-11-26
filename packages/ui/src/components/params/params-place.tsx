/** @jsxImportSource @molstar/ui/dom */

/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

import { derive, type ReadonlyState } from '@molstar/core/reactive';
import type { ParamDefinition as PD } from '@molstar/core/util/param-definition';
import { camelCaseToWords } from '@molstar/core/util/string';
import type { Child } from '../../dom/index.js';
import type { ParamsFormModel } from '../../forms/params-form.js';
import { classes } from './_generated/params-form.module.css.js';
import type { ParamsFormLabels } from './labels.js';
import type { ParamsSearch } from './params-search.js';

/** Where rows are: their form (which keeps the folds' state), their path in it (the folds' keys), their level. */
export interface Place {
  form: ParamsFormModel<any>;
  path: string;
  /** The nesting depth: labels indent by this many `--msui-form-indent`. */
  level: number;
  /** The search's rows by path (undefined while there is no search): what a row, a section and a fold read. */
  search?: ReadonlyState<ParamsSearch | undefined>;
  /** The form's words. */
  labels: ParamsFormLabels;
  /** Units of numbers by their param's name (`ParamsForm`'s `units`). */
  units?: { readonly [name: string]: string };
}

export const at = (place: Place, path: string, deeper = false): Place => ({
  form: place.form,
  path,
  level: deeper ? place.level + 1 : place.level,
  search: place.search,
  labels: place.labels,
  units: place.units,
});

/** A block of rows one level deeper: its labels step in, the label column shrinks as much (styles §5). */
export function Nested(props: { level: number; children: Child }) {
  return (
    <div class={classes.fields} style={{ '--msui-params-level': String(props.level) }}>
      {props.children}
    </div>
  );
}

/** Whether any of the params has a row (not hidden, not a plain value). */
export function hasRows(params: PD.Params): boolean {
  return Object.keys(params).some((k) => !params[k].isHidden && params[k].type !== 'value');
}

export function searching(filter?: ReadonlyState<string>): ReadonlyState<boolean> | undefined {
  return filter && derive(filter, (q) => q.length > 0);
}

export function labelOf(name: string, param: PD.Any): string {
  return param.label || camelCaseToWords(name);
}

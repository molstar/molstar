/** @jsxImportSource @molstar/ui/dom */

/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

import { derive, type ReadonlyState } from '@molstar/core/reactive';
import type { ParamDefinition as PD } from '@molstar/core/util/param-definition';
import { nameToLabel } from '../../forms/labels.js';
import type { Child } from '../../dom/index.js';
import type { ParamsFormModel } from '../../forms/params-form.js';
import { classes } from './_generated/params-form.module.css.js';
import type { HostHelp } from './help.js';
import type { ParamsFormLabels } from './labels.js';
import type { ParamsEditors } from './params-editors.js';
import type { ParamsSearch } from './params-search.js';

/** Where rows are: their form (which keeps the folds' state), their path in it (the folds' keys), their level. */
export interface Place {
  form: ParamsFormModel<any>;
  path: string;
  /** The nesting depth: labels indent by this many `--msui-form-indent`. */
  level: number;
  /** The groups folded around the rows (not Advanced, a category or a choice's params): past two they open as pages. */
  depth: number;
  /** The search's rows by path (undefined while there is no search): what a row, a section and a fold read. */
  search?: ReadonlyState<ParamsSearch | undefined>;
  /** The form's words. */
  labels: ParamsFormLabels;
  /** What the form was given (the same at every level). */
  options: FormOptions;
}

/** The host's say over a form's rows (`ParamsForm`'s props, by their path in the form: `group/name`). */
export interface FormOptions {
  /** The id of this form's views: what a disabled row's controls are described by is made from it. */
  formId: string;
  /** Units of numbers by their param's name, at any depth. */
  units?: { readonly [name: string]: string };
  /** The editors that replace a row's control. */
  editors?: ParamsEditors;
  /** Where a param no editor claims is edited (a command or a node's form), as an action to open it; none: nowhere. */
  elsewhere?: (path: string, param: PD.Any) => (() => void) | undefined;
  /** Mark the rows that differ from their defaults (Use default), and say how many in a group's head. */
  changes?: boolean;
  /** A number emptied goes back to its param's default, as Use default puts it; else its old value comes back. */
  clearToDefault?: boolean;
  /**
   * Whether a choice applies, asked as a select's list opens (`path`: the select's, `group/name`; a choice's own `when`):
   * those that do not are left out of the list (the current one still names the button). Without it every choice is listed.
   */
  choiceWhen?: (path: string, option: PD.SelectOption<any>) => boolean;
  /** What a row is, to find its editor by: the param's format, its provider. */
  describe?: (path: string, param: PD.Any) => { format?: string; provider?: string } | undefined;
  /**
   * The host's help for a row, over its param's own (`help.tsx`): of the row's value as a state, a description, a legend
   * and the host's controls under them (a color theme's legend over what is drawn, following the data; its canvas
   * toggle); none: the param's own help.
   */
  help?: (path: string, param: PD.Any) => HostHelp | undefined;
}

export const at = (place: Place, path: string, deeper = false): Place => ({
  ...place,
  path,
  level: deeper ? place.level + 1 : place.level,
});

/** The place of the rows inside a group's fold (or flat: its own level). */
export const inGroup = (place: Place, deeper: boolean): Place => ({
  ...at(place, place.path, deeper),
  depth: deeper ? place.depth + 1 : place.depth,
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
  return param.label || nameToLabel(name);
}

/** The id of the line that says why the form or the row at `path` is disabled. */
export const disabledId = (formId: string, path: string) => `${formId}-disabled-${path.replace(/\W/g, '_')}`;

/** Adds or removes an id from an element's `aria-describedby`. */
export function describeBy(el: Element, id: string | undefined, on: boolean) {
  if (!id) return;
  const ids = (el.getAttribute('aria-describedby') ?? '').split(/\s+/).filter((i) => i && i !== id);
  if (on) ids.push(id);
  if (ids.length) el.setAttribute('aria-describedby', ids.join(' '));
  else el.removeAttribute('aria-describedby');
}

/** The select at `place` asks the host whether a choice applies (none without `choiceWhen`: every choice is listed). */
export const availableAt = (place: Place): ((option: PD.SelectOption<any>) => boolean) | undefined => {
  const when = place.options.choiceWhen;
  return when && ((option) => when(place.path.slice(1), option));
};

/** The unavailable choices of the select at `place` (`ParamsFormModel.disableChoices`), as they change. */
export const disabledAt = (place: Place): ReadonlyState<ReadonlyMap<unknown, string> | undefined> =>
  place.form.choicesDisabled(place.path.slice(1));

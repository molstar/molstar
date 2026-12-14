/** @jsxImportSource @molstar/ui/dom */ /** * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info. * * @author David Sehnal <david.sehnal@gmail.com> */
import { derive, type ReadonlyState } from '@molstar/core/reactive';
import { type Child, type MaybeReactive, Show, uniqueId } from '../../dom/index.js';
import type { ParamsFormModel } from '../../forms/params-form.js';
import { classes } from './_generated/params-form.module.css.js';
import type { FieldBinding } from './field-binding.js';
import { DefaultParamsFormLabels, type ParamsFormLabels } from './labels.js';
import type { ParamsEditors } from './params-editors.js';
import { disabledId, type FormOptions } from './params-place.js';
import { FormPage, FormRows } from './params-rows.js';
import { type ParamsSearch } from './params-search.js';

export type { FieldBinding };
export type { ParamsFormLabels } from './labels.js';
export { DefaultParamsFormLabels } from './labels.js';
export {
  type ParamEditor,
  type ParamEditorContext,
  type ParamEditorKey,
  type ParamEditorMatch,
  ParamsEditors,
} from './params-editors.js';
export { NumberField, type NumberFieldProps } from './number-field.js';
export { parseNumber } from './number-input.js';
export {
  formSearch,
  type ParamsSearch,
  type ParamsSearchOptions,
  searchParams,
  shownRows,
} from './params-search.js';

/**
 * Several forms of one section on one pair of columns (styles §5, one label column): each `ParamsForm` among its
 * children a subgrid of the group's label and value columns, so the label column fits the widest label of them all and
 * every value starts on one column; any other child (a `ViewHeading`, a note) spans both. Use it where a section holds
 * more than one form (the canvas card's look groups), never a form of its own.
 */
export function FormGroup(props: { children: Child }) {
  return <div class={classes.group}>{props.children}</div>;
}

/**
 * A part of a `FormGroup`: a section of its own (named, `aria-label`), its forms still on the group's columns and any
 * other child (a row, a note) across both (styles §5, one label column). Use it for a section that holds a form among
 * others of one view (the focus's options and its surroundings' params).
 */
export function FormGroupSection(props: {
  label: string;
  children: Child;
  /** Hidden (a search with no match in it): the part goes, its place in the grid with it. */
  hidden?: MaybeReactive<boolean>;
  /** A host's handle on the part (`data-*`: a test's, a story's). */
  data?: Readonly<Record<string, string>>;
}) {
  const data = Object.fromEntries(Object.entries(props.data ?? {}).map(([k, v]) => [`data-${k}`, v]));
  return (
    <section class={classes.part} aria-label={props.label} hidden={props.hidden} {...data}>
      {props.children}
    </section>
  );
}

/**
 * The form for a `ParamsFormModel`, laid out as the classic UI's (v5 `ParameterControls`), at every level: essentials
 * first, the rest under "Advanced"; a choice (PD.Mapped) with its chosen case's params behind a sliders button; groups
 * folded unless flat. Each row is a view of its own field (a derived state of it: a change of another field wakes it
 * not), its control's properties written by one `watch`.
 *
 * Alignment (styles §5): the form pads `--msui-inner`, so in a surface its labels start at the inset; every row is on
 * the form's two columns (the label column, a gap, the values to the inner padding), its control 20px in a 24px row,
 * a control's text at `--msui-control-inset`. The label column is one for the whole form: it fits the widest label at
 * any depth, at least `--msui-label` and at most half the form (every block a subgrid of the form's columns); a label
 * past the cap stays on one line and fades, its full text in its tooltip. A nested level (a group's rows, a choice's
 * params, Advanced, a category) indents its labels by `--msui-form-indent` inside that column, so values share one
 * column at every depth. Selects and lists open over their field and panels float under it: nothing opens inline but
 * the form's own rows (folds, a choice's params) and a field's help.
 */
export function ParamsForm(props: {
  form: ParamsFormModel<any>;
  /**
   * A search over the form (`searchParams` over its params and values, `undefined`: none): only the rows it shows show,
   * and folds open while its words are left to match. One walk per text and values, shared with a host that reads it
   * too (settings: whether a group shows).
   */
  search?: ReadonlyState<ParamsSearch | undefined>;
  labels?: Partial<ParamsFormLabels>;
  /**
   * Units of numbers by their param's name, at any depth ("%" for an opacity in percent, "×" for a scale, "Å"): written
   * after the number in a column of its own (styles §5, numbers by place).
   */
  units?: { readonly [name: string]: string };
  /** The editors that draw a row in place of its default control (by its provider, format or type). */
  editors?: ParamsEditors;
  /** What a row is, to find its editor by (`path`: `group/name`): its field format, its provider (`registry:name`). */
  describe?: FormOptions['describe'];
  /**
   * Where a param no editor claims is edited (`path`: `group/name`): the action that opens it (a command's form, the
   * node's inspector), or none. The row shows its value read-only with "Open where it lives" (EC-248).
   */
  elsewhere?: FormOptions['elsewhere'];
  /**
   * Mark each row whose value differs from its default with a button that puts it back (Use default), and head a group's
   * fold with "N changed" (visual-language B3).
   */
  changes?: boolean;
  /**
   * A number row emptied (and that committed: blur, Enter) goes back to its param's default, the same edit as Use default
   * makes; without it the old value comes back. A number of several (a vector's, an interval's) always keeps its own.
   */
  clearToDefault?: boolean;
  /**
   * Whether a select's choice applies (a choice's own `when`; `path`: the select's, `group/name`): asked as its list opens,
   * the choices that do not are left out (the current one still names the field). Without it every choice is listed.
   */
  choiceWhen?: FormOptions['choiceWhen'];
  /**
   * The host's help for a row (`path`: `group/name`), over its param's own: for its value, a description, a legend and
   * the host's controls under them (a color theme's legend over what is drawn). None: the param's own help.
   */
  help?: FormOptions['help'];
}) {
  const labels = props.labels ? { ...DefaultParamsFormLabels, ...props.labels } : DefaultParamsFormLabels;
  const options: FormOptions = {
    units: props.units,
    editors: props.editors,
    describe: props.describe,
    elsewhere: props.elsewhere,
    changes: props.changes,
    clearToDefault: props.clearToDefault,
    choiceWhen: props.choiceWhen,
    help: props.help,
    formId: uniqueId('msui-form'),
  };
  const search = props.search;
  // The words the search leaves to the form's rows: folds open while any are left (a scope that took them all: none).
  const filter = search && derive(search, (s) => s?.query ?? '');
  return (
    <div class={classes.form}>
      <FormDisabled form={props.form} formId={options.formId} />
      <Show when={derive(props.form.pages, (p) => p.length === 0)}>
        {() => (
          <FormRows form={props.form} filter={filter} search={search} level={0} labels={labels} options={options} />
        )}
      </Show>
      <Show when={derive(props.form.pages, (p) => p.at(-1))}>
        {(path) => (
          <FormPage path={path} place={{ form: props.form, path: '', level: 0, depth: 0, labels, options, search }} />
        )}
      </Show>
    </div>
  );
}

/** The reason the whole form is disabled (`ParamsFormModel.disable('', reason)`): one line at its top, while it is. */
function FormDisabled(props: { form: ParamsFormModel<any>; formId: string }) {
  const reason = derive(props.form.disabledBy(''), (d) => d?.reason);
  return (
    <Show when={reason}>
      {(text) => (
        <div class={classes.formNote} id={disabledId(props.formId, '')}>
          {text}
        </div>
      )}
    </Show>
  );
}

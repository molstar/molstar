/** @jsxImportSource @molstar/ui/dom */

/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

import { derive, type ReadonlyState, type State } from '@molstar/core/reactive';
import type { ParamDefinition as PD } from '@molstar/core/util/param-definition';
import { type Child, deepActiveElement, effect, Show, setAttr, setText, uniqueId, watch } from '../../dom/index.js';
import { state } from '../../state.js';
import { Button } from '../../components/button/button.js';
import { Icon } from '../../components/icon/icon.js';
import { Floating } from '../../components/popover/floating.js';
import { OptionList, SelectButton } from '../../components/select/select.js';
import { classes as field } from '../../components/field/_generated/field.module.css.js';
import { classes } from './_generated/params-form.module.css.js';
import { Row } from '../../components/field/row.js';
import { type FieldBinding, keyBinding, within } from '../../components/field/field-binding.js';
import { Toggle } from './params-fields.js';
import type { ParamsFormLabels } from './labels.js';
import { Nested, type Place } from './params-place.js';
import { setValue } from '../../components/field/number-input.js';
import { PresetsList } from './presets.js';

/**
 * A choice as a row: the label and the current option in a select's field; opened, the options over the field (the
 * current one on its text; grouped by Mol*'s categories). Values may be any type: the list works with indices.
 */
export function SelectRow(props: {
  label: string;
  /** The row label's id: the field is named by it and its value (`<labelId> <labelId>-value`, as a color's). */
  labelId?: string;
  /** A long list's search field's placeholder (the form's `labels.search`). */
  search?: string;
  head: Child;
  options: readonly PD.SelectOption<any>[];
  /** Whether a choice applies, asked as the list opens: those that do not are left out of it. */
  available?: (option: PD.SelectOption<any>) => boolean;
  /** The choices that cannot be picked now, by value, each with why: listed greyed with it, as it changes. */
  disabled?: ReadonlyState<ReadonlyMap<unknown, string> | undefined>;
  binding: FieldBinding;
  /** After the select, in the row (a choice's params toggle). */
  after?: Child;
}) {
  const { options, binding, available } = props;
  const open = state(false);
  const index = derive(binding.value, (v) => String(options.findIndex((o) => o[0] === v)));
  // Mol*'s option categories are the list's groups.
  const indexed = options.map(([, label, group], i) => [String(i), label, group] as const);
  // The button's text: a node of the row's own, written by the row's watch.
  const labelText = document.createTextNode('');
  const { labelId } = props;
  const button = (
    <SelectButton
      size="sm"
      open={open}
      aria-label={labelId ? undefined : props.label}
      label={labelId ? <span id={`${labelId}-value`}>{labelText}</span> : labelText}
    />
  ) as HTMLElement;
  if (labelId) setAttr(button, 'aria-labelledby', `${labelId} ${labelId}-value`);
  watch([index], () => setText(labelText, indexed[Number(index.value)]?.[1] ?? ''));
  return (
    <>
      <Row head={props.head}>
        {button}
        {props.after}
      </Row>
      <Show when={open}>
        {() => (
          <Floating anchor={button} placement="over" onGone={() => open.set(false)}>
            <OptionList
              options={available ? indexed.filter((_, i) => available(options[i])) : indexed}
              disabled={props.disabled && derive(props.disabled, (d) => reasonsOf(options, d))}
              value={index}
              onPick={(i) => {
                open.set(false);
                binding.set(options[Number(i)][0]);
              }}
              onClose={() => open.set(false)}
              floating
              aria-label={props.label}
              {...(props.search ? { search: props.search } : {})}
            />
          </Floating>
        )}
      </Show>
    </>
  );
}

/** The reasons of the choices that cannot be picked now, by their index (the list's values). */
function reasonsOf(
  options: readonly PD.SelectOption<any>[],
  disabled: ReadonlyMap<unknown, string> | undefined,
): Record<string, string> | undefined {
  if (!disabled?.size) return undefined;
  const reasons: Record<string, string> = {};
  for (let i = 0; i < options.length; i++) {
    const reason = disabled.get(options[i][0]);
    if (reason !== undefined) reasons[i] = reason;
  }
  return reasons;
}

/** A flat group's presets: a row like a select's, reading the matching preset (or Custom); the presets over it. */
export function PresetsRow(props: {
  label: string;
  presets: readonly PD.SelectOption<unknown>[];
  current: ReadonlyState<number | undefined>;
  onPick(value: unknown): void;
  labels: ParamsFormLabels;
}) {
  const l = props.labels;
  const open = state(false);
  const labelText = document.createTextNode('');
  const button = (
    <SelectButton size="sm" open={open} aria-label={l.presetsOf(props.label)} label={labelText} />
  ) as HTMLElement;
  watch([props.current], () => {
    const i = props.current.value;
    setText(labelText, i === undefined ? l.custom : props.presets[i][1]);
  });
  return (
    <>
      <Row
        head={
          <span class={field.labelText} data-tip-overflow="">
            {l.presets}
          </span>
        }
      >
        {button}
      </Row>
      <PresetsList
        open={open}
        anchor={button}
        label={l.presetsOf(props.label)}
        presets={() => props.presets}
        current={props.current}
        onPick={props.onPick}
      />
    </>
  );
}

const ScriptLanguages: PD.SelectOption<string>[] = [
  ['mol-script', 'MolScript'],
  ['pymol', 'PyMOL'],
  ['vmd', 'VMD'],
  ['jmol', 'Jmol'],
];

/** A script: its language as a choice, its expression under it (several lines), a level deeper. */
export function ScriptControl(props: {
  head: Child;
  label: string;
  labelId?: string;
  binding: FieldBinding;
  place: Place;
}) {
  const { binding } = props;
  const language = keyBinding(binding, 'language');
  const expression = keyBinding(binding, 'expression');
  const expressionId = uniqueId('msui-field');
  const area = (
    <textarea
      class={field.textarea}
      aria-labelledby={expressionId}
      rows={3}
      spellcheck={false}
      onChange={(e) => expression.set(e.currentTarget.value)}
    />
  ) as HTMLTextAreaElement;
  watch([expression.value], () => setValue(area, expression.value.value));
  return (
    <>
      <SelectRow
        label={props.label}
        labelId={props.labelId}
        head={props.head}
        options={ScriptLanguages}
        binding={language}
      />
      <Nested level={props.place.level + 1}>
        <Row
          head={
            <span class={field.labelText} id={expressionId} data-tip-overflow="">
              Expression
            </span>
          }
        >
          {area}
        </Row>
      </Nested>
    </>
  );
}

/** The sliders button that opens a choice's or a switch's settings: `aria-expanded` follows `open`. */
export function ExpandButton(props: { open: ReadonlyState<boolean>; label: string; onClick(): void }) {
  const el = (
    <Button
      variant="ghost"
      size="sm"
      class={classes.expand}
      title={props.label}
      icon={<Icon name="sliders-horizontal" />}
      onClick={props.onClick}
    />
  ) as HTMLElement;
  watch([props.open], () => setAttr(el, 'aria-expanded', String(props.open.value)));
  return el;
}

/**
 * A fold of the form (Advanced, a category, a group): its header a row on the form's columns (the title on the label
 * column at its level, then a chevron; on the value column the preset its values match and an action at the end); its
 * rows, rendered while open, a level deeper.
 */
export function Collapsible(props: {
  title: string;
  /** Its open state (the form's folds). */
  state: State<boolean>;
  /** Forced open (a search: its matches are inside); the user's choice again once it clears. */
  force?: ReadonlyState<boolean>;
  level: number;
  /** A value after the title (the preset the values match). */
  meta?: ReadonlyState<string>;
  /** A control at the header's end (Presets). */
  action?: Child;
  children: () => Child;
}) {
  const own = props.state;
  const open = props.force ? derive([own, props.force], (o, f) => o || f) : own;
  const meta = props.meta;
  const metaText = document.createTextNode('');
  const header = (
    <button type="button" class={classes.foldHeader} onClick={() => own.set(!own.value)}>
      <span class={field.labelText} data-tip-overflow="">
        {props.title}
      </span>
      <Icon name="chevron-right" class={classes.chevron} />
    </button>
  ) as HTMLElement;
  watch(meta ? [open, meta] : [open], () => {
    setAttr(header, 'aria-expanded', String(open.value));
    if (meta) setText(metaText, meta.value);
  });
  return (
    <div class={classes.fold}>
      <div class={field.row}>
        <span class={field.label}>{header}</span>
        {meta || props.action ? (
          <div class={field.control}>
            {meta ? <span class={classes.meta}>{metaText}</span> : null}
            {props.action}
          </div>
        ) : null}
      </div>
      <Show when={open} reveal>
        {() => <Nested level={props.level + 1}>{props.children()}</Nested>}
      </Show>
    </div>
  );
}

/**
 * A group past two levels of nesting (EC-251): not a fold in place but a row that opens it as a page of the form (the
 * form's pages, `ParamsFormModel.openPage`): its title and a chevron after it, what differs on the value column.
 */
export function PageLink(props: {
  title: string;
  /** The group's path in the form: the way back finds this row by it. */
  path: string;
  /** Opens the page. */
  onOpen(): void;
  /** A value after the title (what differs, the preset the values match). */
  meta?: ReadonlyState<string>;
  /** A control at the row's end (Presets). */
  action?: Child;
}) {
  const metaText = document.createTextNode('');
  const { meta } = props;
  if (meta) watch([meta], () => setText(metaText, meta.value));
  return (
    <div class={classes.fold}>
      <div class={field.row}>
        <span class={field.label}>
          <button
            type="button"
            class={classes.foldHeader}
            aria-haspopup="true"
            data-page-path={props.path}
            onClick={props.onOpen}
          >
            <span class={field.labelText} data-tip-overflow="">
              {props.title}
            </span>
            <Icon name="chevron-right" class={classes.chevron} />
          </button>
        </span>
        {meta || props.action ? (
          <div class={field.control}>
            {meta ? <span class={classes.meta}>{metaText}</span> : null}
            {props.action}
          </div>
        ) : null}
      </div>
    </div>
  );
}

/**
 * A switched row (params spec §2): its label and a switch on one row and, while on, its settings behind a sliders button
 * after it, opening as rows a level deeper under the row; off, the button is gone and the rows are not drawn. The shape
 * of an on/off mapped param and of a group switched by its boolean (`PD.Group`'s `switchedBy`). Turned off while the focus
 * is on its sliders button or in its rows (a command, an undo), the focus goes to its switch (dom §7).
 */
export function SwitchControl(props: {
  label: string;
  labelId: string;
  head: Child;
  place: Place;
  /** The row's binding (its edit's gesture). */
  binding: FieldBinding;
  on: ReadonlyState<boolean>;
  /** Writes the switch (the fold is closed as it turns off). */
  set(on: boolean): void;
  /** The rows behind the button; none: a switch alone. */
  settings?: () => Child;
  /** Open while searching (a match among its rows). */
  force?: ReadonlyState<boolean>;
}) {
  const { on, place, settings } = props;
  const open = place.form.fold(`${place.path}#params`);
  const toggle: FieldBinding<boolean> = within(props.binding, {
    value: on,
    set: (v) => {
      props.set(v);
      if (!v) open.set(false);
    },
  });
  const shown = props.force ? derive([open, props.force], (o, f) => o || f) : open;
  let sw: HTMLElement | undefined;
  let button: HTMLElement | undefined;
  let rows: HTMLElement | undefined;
  // Before the sliders button and the rows go (a binding made before their Shows, at their depth: run first): the focus
  // on the button or inside the rows goes to the switch (turned off by a command, an undo).
  if (settings)
    effect(on, (v) => {
      if (v || !sw) return;
      const active = deepActiveElement(sw.ownerDocument);
      if (active && (button?.contains(active) || rows?.contains(active))) sw.focus();
    });
  const row = (
    <Row head={props.head}>
      {(sw = (<Toggle binding={toggle} labelId={props.labelId} />) as HTMLElement)}
      {settings ? (
        <Show when={on}>
          {() =>
            (button = (
              <ExpandButton
                open={shown}
                label={place.labels.settingsOf(props.label)}
                onClick={() => open.set(!open.value)}
              />
            ) as HTMLElement)
          }
        </Show>
      ) : null}
    </Row>
  ) as HTMLElement;
  if (!settings) return row;
  return (
    <>
      {row}
      <Show when={derive([on, shown], (a, b) => a && b)} reveal>
        {() => {
          const el = settings() as HTMLElement;
          rows = el;
          return el;
        }}
      </Show>
    </>
  );
}

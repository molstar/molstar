/** @jsxImportSource @molstar/ui/dom */

/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

import { derive } from '@molstar/core/reactive';
import { ParamDefinition as PD } from '@molstar/core/util/param-definition';
import type { Meta, StoryObj } from '@storybook/web-components-vite';
import { story, ThemePair } from '../../../_stories/support.js';
import { ParamsFormModel } from '../../params-form.js';
import { Button } from '../../../components/button/button.js';
import { installTooltips } from '../../../components/tooltip/tooltip.js';
import { NumberField } from '../../../components/field/number-field.js';
import { ParamsEditors, ParamsForm } from '../params-form.js';
import { state } from '../../../state.js';
import { RowsTogether } from './rows-together.js';

/**
 * The params form's rows: the editor registry, a param no editor claims, "N changed", the changed
 * mark and Use default, disabled, paging past two levels, a select's choices with their own `when`, the number field.
 * Each beside its values; light and dark.
 */
const meta: Meta = { title: 'Components/Params form/Rows' };
export default meta;

const values =
  'margin: var(--msui-space-3) 0 0; padding: var(--msui-space-2); border-radius: var(--msui-radius-md); background: var(--msui-surface); color: var(--msui-text-muted); font: var(--msui-text-xs) / var(--msui-leading-xs) var(--msui-font-mono); white-space: pre-wrap; word-break: break-all;';

/** A form on a surface at a panel's width, its values below. */
function Demo(props: {
  form: ParamsFormModel<any>;
  form_?: Partial<Parameters<typeof ParamsForm>[0]>;
  width?: number;
}) {
  return (
    <div style={`width: ${props.width ?? 320}px`} ref={(el: HTMLElement) => installTooltips(el)}>
      <div class="msui-surface">
        <ParamsForm form={props.form} {...props.form_} />
      </div>
      <pre style={values}>{derive(props.form.values, (v) => JSON.stringify(v, undefined, 1))}</pre>
    </div>
  );
}

const render = (content: () => Node): StoryObj => ({
  render: () =>
    story(() => (
      <div style="padding: var(--msui-space-5);">
        <ThemePair>{content}</ThemePair>
      </div>
    )),
});

/**
 * The editor registry (by type, by format, by provider): "Opacity" is drawn by the editor registered for numbers (a row
 * of preset buttons), "Palette" by the one for the `color` format, "Theme" by its provider's, which wins over its format.
 * The rest keep their own controls.
 */
export const Editors = render(() => {
  const editors = new ParamsEditors();
  const buttons =
    (label: string, picks: string[]) =>
    ({ binding, labelId }: { binding: { set(v: any): void }; labelId: string }) => (
      <div role="group" aria-labelledby={labelId} style="display: flex; gap: var(--msui-space-1);">
        {picks.map((p) => (
          <Button size="sm" onClick={() => binding.set(p === 'min' ? 0 : p === 'max' ? 1 : p)}>{`${label}${p}`}</Button>
        ))}
      </div>
    );
  editors.register({ type: 'number' }, buttons('', ['min', 'max']));
  editors.register({ format: 'color' }, buttons('color ', ['red', 'blue']));
  editors.register({ provider: 'color-theme:map' }, buttons('Map ', ['low', 'high']));
  const form = new ParamsFormModel({
    opacity: PD.Numeric(1, { min: 0, max: 1, step: 0.1 }),
    palette: PD.Text('red', { label: 'Palette' }),
    theme: PD.Text('low', { label: 'Theme' }),
    name: PD.Text('Strand A', { label: 'Name' }),
  });
  const describe = (path: string) =>
    path === 'palette'
      ? { format: 'color' }
      : path === 'theme'
        ? { format: 'color', provider: 'color-theme:map' }
        : undefined;
  return <Demo form={form} form_={{ editors, describe }} />;
});

/** A type no editor draws (an extension's): its value read-only, and where a node or command edits it, a button. */
const alien = (value: unknown, label: string) =>
  ({ type: 'node-ref', defaultValue: value, label }) as unknown as PD.Any;

/**
 * A param no editor claims (EC-248): "Source" shows its value read-only with "Open where it lives" (the host says where:
 * here a log line); "Reference" has nowhere, so only its value. Never "unsupported"; the other rows work.
 */
export const OpenWhereItLives = render(() => {
  const form = new ParamsFormModel({
    name: PD.Text('Strand A', { label: 'Name' }),
    source: alien({ ref: 'volume-1' }, 'Source'),
    reference: alien('s-102', 'Reference'),
  });
  return (
    <Demo
      form={form}
      form_={{ elsewhere: (path) => (path === 'source' ? () => console.log(`open ${path}`) : undefined) }}
    />
  );
});

const changedParams = {
  opacity: PD.Numeric(1, { min: 0, max: 1, step: 0.1 }),
  name: PD.Text('Strand A', { label: 'Name' }),
  quality: PD.Group(
    {
      samples: PD.Numeric(32, { min: 1, max: 256, step: 1 }),
      bias: PD.Numeric(0.5, { min: 0, max: 1, step: 0.05 }),
      detail: PD.Group({ level: PD.Numeric(2, { min: 0, max: 4, step: 1 }) }, { isExpanded: true }),
    },
    { isExpanded: true },
  ),
};

/**
 * "N changed" and the changed mark (B3, F-LOOK-2; `changes`): Quality's head says how many of its params differ from
 * their defaults; each changed row has a dot after its label, "Use default" putting it back. Edit a value and watch both.
 */
export const Changed = render(() => (
  <Demo
    form={
      new ParamsFormModel(changedParams, {
        ...PD.getDefaultValues(changedParams),
        opacity: 0.4,
        quality: { samples: 64, bias: 0.5, detail: { level: 3 } },
      })
    }
    form_={{ changes: true }}
  />
));

/**
 * Disabled, with its reason (`ParamsFormModel.disable`): the first form has one field disabled (a line under it says
 * why; its controls are described by it), the second a group (its rows go with it), the third the whole form (one line
 * at its top, "Loading…").
 */
export const Disabled = render(() => {
  const params = {
    name: PD.Text('Strand A', { label: 'Name' }),
    quality: PD.Select('auto', PD.arrayToOptions(['auto', 'high']), { label: 'Quality' }),
    detail: PD.Group({ level: PD.Numeric(2, { min: 0, max: 4, step: 1 }) }, { isExpanded: true }),
  };
  const field = new ParamsFormModel(params);
  field.disable('name', 'The name is taken from the file.');
  const group = new ParamsFormModel(params);
  group.disable('detail', 'Detail follows the quality.');
  const whole = new ParamsFormModel(params);
  whole.disable('', 'Loading…');
  return (
    <div style="display: grid; gap: var(--msui-space-4);">
      <Demo form={field} />
      <Demo form={group} />
      <Demo form={whole} />
    </div>
  );
});

/**
 * Paging past two levels (EC-251): One and Two fold in place (a step of indent each), Three is a row with a chevron that
 * opens it as a page of the form: a way back, its title, its rows from the first level. Press Three, then Back.
 */
export const Paging = render(() => {
  const form = new ParamsFormModel({
    top: PD.Numeric(1, { min: 0, max: 2, step: 0.1 }, { label: 'Top' }),
    one: PD.Group(
      {
        a: PD.Numeric(2, { min: 0, max: 4, step: 1 }),
        two: PD.Group(
          {
            b: PD.Boolean(true),
            three: PD.Group({ c: PD.Numeric(4, { min: 0, max: 8, step: 1 }), d: PD.Text('deep') }, { label: 'Three' }),
          },
          { label: 'Two', isExpanded: true },
        ),
      },
      { label: 'One', isExpanded: true },
    ),
  });
  return <Demo form={form} />;
});

/**
 * A select's choices with their own `when` (`choiceWhen`): open "Color theme" and the list holds the choices that apply
 * here (no Map or confidence without an Predictor model); "Style" has no `when`, so it lists every choice.
 */
export const ChoicesWhen = render(() => {
  const themes: PD.SelectOption<string>[] = [
    ['strand-id', 'Strand ID'],
    ['element', 'Element'],
    ['map', 'Map (Predictor)'],
    ['confidence', 'confidence (Predictor)'],
  ];
  const form = new ParamsFormModel({
    theme: PD.Select('strand-id', themes, { label: 'Color theme' }),
    style: PD.Select('outline', PD.arrayToOptions(['outline', 'surface', 'filled']), { label: 'Style' }),
  });
  return (
    <Demo
      form={form}
      form_={{ choiceWhen: (path, [value]) => path !== 'theme' || !['map', 'confidence'].includes(value) }}
    />
  );
});

/**
 * `NumberField`: the form's number field for what is not a params form: here the volume's level in σ, then the same in
 * map units, where the unit is empty and keeps its place so the field never moves (B9). Type a number, press Enter.
 */
export const NumberFieldWithUnit = render(() => {
  const level = state<number | undefined>(1.5);
  const sigma = state(true);
  return (
    <div style="display: grid; gap: var(--msui-space-3); width: 200px;">
      <div style="display: flex; align-items: center; gap: var(--msui-space-2);">
        <span style="flex: none; color: var(--msui-text-muted);">Level</span>
        <NumberField
          value={level}
          min={0}
          max={6}
          step={0.05}
          unit={derive(sigma, (s) => (s ? 'σ' : ''))}
          aria-label="Iso level"
          onChange={(v) => level.set(v)}
        />
      </div>
      <Button size="sm" onClick={() => sigma.set(!sigma.value)}>
        {derive(sigma, (s) => (s ? 'Show map units' : 'Show σ'))}
      </Button>
      <pre style={values}>{derive(level, (v) => String(v))}</pre>
    </div>
  );
});

/**
 * A number field with no value: its default muted in it, as a placeholder, read as one and never set. Type a number and
 * it is the value; Clear empties the field and the default shows again. Beside it, a word in place of a number.
 */
export const NumberFieldEmpty = render(() => {
  const width = state<number | undefined>(undefined);
  const height = state<number | undefined>(undefined);
  return (
    <div style="display: grid; grid-template-columns: auto 1fr; gap: var(--msui-space-2) var(--msui-space-3); align-items: center; width: 200px;">
      <span style="color: var(--msui-text-muted);">Width</span>
      <NumberField
        value={width}
        min={0}
        step={0.5}
        placeholder={12}
        unit="Å"
        aria-label="Width"
        onChange={(v) => width.set(v)}
      />
      <span style="color: var(--msui-text-muted);">Height</span>
      <NumberField
        value={height}
        min={0}
        placeholder="auto"
        unit="Å"
        aria-label="Height"
        onChange={(v) => height.set(v)}
      />
      <Button size="sm" onClick={() => (width.set(undefined), height.set(undefined))}>
        Clear
      </Button>
      <pre style={`${values} margin: 0;`}>{derive([width, height], (w, h) => `${w} × ${h}`)}</pre>
    </div>
  );
});

/**
 * A number field emptied (select its number, delete it, Tab or Enter): Width may have none (`onClear`), so it stays empty
 * and its default shows; Height may not, so its number comes back. Escape in an emptied Width puts its number back. Under
 * them a form's rows with `clearToDefault`: an emptied one goes back to its default.
 */
export const NumberFieldEmptied = render(() => {
  const width = state<number | undefined>(20);
  const height = state<number | undefined>(8);
  const form = new ParamsFormModel(
    {
      size: PD.Numeric(1, { min: 0, max: 4, step: 0.1 }, { label: 'Size' }),
      count: PD.Numeric(3, { min: 0 }, { label: 'Count' }),
    },
    { size: 2.5, count: 9 },
  );
  return (
    <div style="display: grid; gap: var(--msui-space-4); width: 260px;">
      <div style="display: grid; grid-template-columns: auto 1fr; gap: var(--msui-space-2) var(--msui-space-3); align-items: center;">
        <span style="color: var(--msui-text-muted);">Width</span>
        <NumberField
          value={width}
          min={0}
          placeholder={12}
          unit="Å"
          aria-label="Width"
          onChange={(v) => width.set(v)}
          onClear={() => width.set(undefined)}
        />
        <span style="color: var(--msui-text-muted);">Height</span>
        <NumberField value={height} min={0} unit="Å" aria-label="Height" onChange={(v) => height.set(v)} />
      </div>
      <div class="msui-surface">
        <ParamsForm form={form} changes clearToDefault />
      </div>
      <pre style={`${values} margin: 0;`}>
        {derive([width, height, form.values], (w, h, v) => `${w} × ${h}; size ${v.size}, count ${v.count}`)}
      </pre>
    </div>
  );
});

/**
 * A form's generated rows with an app's own `Row`s over and under them in one `FormGroup` (styles §5), at 320, 280 and
 * 200: every label on one column, every value on one, label and value on one line, and the line under a row (its error, why
 * it is disabled, an own row's note) under its value, also where the value goes under its label.
 */
export const OwnRowsBeside = render(() => (
  <div style="display: flex; flex-wrap: wrap; align-items: start; gap: var(--msui-space-4);">
    {[320, 280, 200].map((w) => (
      <div style={`width: ${w}px;`}>
        <RowsTogether />
      </div>
    ))}
  </div>
));

/** @jsxImportSource @molstar/ui/dom */

/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

import { derive, type ReadonlyState } from '@molstar/core/reactive';
import { nameToLabel } from '../../text/labels.js';
import type { ParamDefinition as PD } from '@molstar/core/util/param-definition';
import { type Child, Show, setAttr, uniqueId, type WatchSource, watch } from '../../dom/index.js';
import { type ParamSection, ParamsFormModel, paramSections } from '../params-form.js';
import { Icon } from '../../components/icon/icon.js';
import { classes as field } from '../../components/field/_generated/field.module.css.js';
import { classes } from './_generated/params-form.module.css.js';
import { ColorListRow, LineGraphRow, Mat4Row, MultiSelectRow } from './extra-controls.js';
import { Row } from '../../components/field/row.js';
import { type FieldBinding, keyBinding, within } from '../../components/field/field-binding.js';
import { helpOf, withHelp } from './help.js';
import type { ParamsFormLabels } from './labels.js';
import { ChangedMark } from './params-changed.js';
import { ColorRow, control, Unclaimed } from './params-fields.js';
import {
  Collapsible,
  ExpandButton,
  PageLink,
  PresetsRow,
  ScriptControl,
  SelectRow,
  SwitchControl,
} from './params-folds.js';
import {
  at,
  availableAt,
  disabledAt,
  type FormOptions,
  hasRows,
  inGroup,
  labelOf,
  Nested,
  type Place,
  searching,
} from './params-place.js';
import { type ParamsSearch, searchRest } from './params-search.js';
import { ObjectListRow } from './params-list.js';
import { drawEditor, withDisabled, withError, withNote, withSending } from './params-row-wrap.js';
import { PresetsButton, presetIndex } from './presets.js';
import { CutText } from '../../components/cut-text/cut-text.js';

/** A form's rows at a level (the top of a form, an object list's item). */
export function FormRows(props: {
  form: ParamsFormModel<any>;
  filter?: ReadonlyState<string>;
  search?: ReadonlyState<ParamsSearch | undefined>;
  level: number;
  labels: ParamsFormLabels;
  options: FormOptions;
}) {
  const { form } = props;
  return (
    <ParamControls
      params={form.params}
      field={(name) => ({ value: form.field(name), set: (v) => form.set(name, v), gesture: form.gesture(name) })}
      visible={(name) => (form.params[name].hideIf ? form.visible(name) : undefined)}
      filter={props.filter}
      place={{
        form,
        path: '',
        level: props.level,
        depth: 0,
        search: props.search,
        labels: props.labels,
        options: props.options,
      }}
    />
  );
}

/**
 * The rows of a set of params (a form's, a group's, a choice's case's), as v5's `ParameterControls`: the essential ones
 * (`isEssential`), then the rest folded under "Advanced", only when there are both; within each, a category's params
 * (PD `category`) under a fold of their own. `isHidden` params have no row, a `hideIf` one hides by the values it is
 * given; a fold with nothing to show hides.
 */
function ParamControls(props: {
  params: PD.Params;
  field(name: string): FieldBinding;
  /** Whether a row shows now (its `hideIf`); undefined when it always does. */
  visible(name: string): ReadonlyState<boolean> | undefined;
  filter?: ReadonlyState<string>;
  place: Place;
}): Child {
  const { params, filter, place } = props;
  const { essentials, advanced } = paramSections(params);
  const force = searching(filter);
  const visibles = new Map<string, ReadonlyState<boolean> | undefined>();
  const visible = (name: string) => {
    if (!visibles.has(name)) visibles.set(name, props.visible(name));
    return visibles.get(name);
  };
  const search = place.search;
  // A section is hidden while none of its rows shows (all hidden by their hideIf, none matching a search): one watch of
  // their hideIfs and the search, a lookup by path in the search's one walk. None when a row among them always shows
  // and there is no search.
  const hiddenWhenEmpty = (el: HTMLElement, names: string[]) => {
    if (!search && names.some((n) => !visible(n))) return el;
    const sources: WatchSource[] = [];
    for (const n of names) {
      const v = visible(n);
      if (v) sources.push(v);
    }
    if (search) sources.push(search);
    watch(sources, () => {
      const found = search?.value;
      setAttr(
        el,
        'hidden',
        !names.some((n) => visible(n)?.value !== false && (!found || found.rows.get(`${place.path}/${n}`) === true)),
      );
    });
    return el;
  };
  const row = (name: string, base: Place) => (
    <ParamRow
      name={name}
      param={params[name]}
      binding={props.field(name)}
      visible={visible(name)}
      filter={filter}
      place={at(base, `${place.path}/${name}`)}
    />
  );
  // A section's rows at `base`'s level; a category's under its fold, a level deeper.
  const sections = (list: ParamSection[], key: string, base: Place): Child[] =>
    list.flatMap((s) => {
      if (!s.category) return s.names.map((n) => row(n, base));
      const inside = at(base, base.path, true);
      return [
        hiddenWhenEmpty(
          (
            <div class={field.fields}>
              <Collapsible
                title={s.category}
                state={place.form.fold(`${place.path}#${key}${s.category}`)}
                force={force}
                level={base.level}
              >
                {() => s.names.map((n) => row(n, inside))}
              </Collapsible>
            </div>
          ) as HTMLElement,
          s.names,
        ),
      ];
    });
  if (!essentials.length || !advanced.length)
    return <>{sections(essentials.length ? essentials : advanced, '', place)}</>;
  return (
    <>
      {sections(essentials, '', place)}
      {hiddenWhenEmpty(
        (
          <div class={field.fields}>
            <Collapsible
              title={place.labels.advanced}
              state={place.form.fold(`${place.path}#advanced`)}
              force={force}
              level={place.level}
            >
              {() => sections(advanced, 'advanced/', at(place, place.path, true))}
            </Collapsible>
          </div>
        ) as HTMLElement,
        advanced.flatMap((s) => s.names),
      )}
    </>
  );
}

function ParamRow(props: {
  name: string;
  param: PD.Any;
  binding: FieldBinding;
  visible?: ReadonlyState<boolean>;
  filter?: ReadonlyState<string>;
  place: Place;
}): Child {
  const { name, param, binding, filter, place, visible } = props;
  // A plain value (data carried along, not edited): no row, as in the classic UI.
  if (param.type === 'value') return null;
  // Converted: the control of what it converts to, the value converted both ways.
  if (param.type === 'converted') {
    const converted: FieldBinding = within(binding, {
      value: derive(binding.value, (v) => param.fromValue(v)),
      set: (v) => binding.set(param.toValue(v)),
    });
    const as = { ...param.converted, label: param.converted.label ?? labelOf(name, param) } as PD.Any;
    return <ParamRow name={name} param={as} binding={converted} visible={visible} filter={filter} place={place} />;
  }
  // A choice none of whose options applies (the host's `choiceWhen`) has nothing to pick: no row.
  const choices =
    param.type === 'select'
      ? param.options
      : param.type === 'conditioned' || (param.type === 'mapped' && !isOnOff(param))
        ? param.select.options
        : undefined;
  const available = availableAt(place);
  if (choices && available && !choices.some((o) => available(o))) return null;
  const label = labelOf(name, param);
  // Hidden by its hideIf and the search (its path in the search's one walk): one watch of both (none when neither).
  const search = place.search;
  const sources: WatchSource[] = [];
  if (visible) sources.push(visible);
  if (search) sources.push(search);
  const wrapper = (...children: Child[]) => {
    const el = (<div class={field.field}>{children}</div>) as HTMLElement;
    if (sources.length)
      watch(sources, () => {
        const found = search?.value;
        setAttr(el, 'hidden', !((visible?.value ?? true) && (!found || found.rows.get(place.path) === true)));
      });
    return el;
  };
  // A row's label with its help, and its changed mark while the form shows them (a group's fold says it in its head).
  const rowHead = (text: string, id: string) => {
    const host = place.options.help?.(place.path.slice(1), param);
    const { head, block } = withHelp(
      text,
      helpOf(param, binding.value, host, !!place.options.legend),
      id,
      place.labels.about,
      place.options.legend,
    );
    return {
      head: place.options.changes ? (
        <>
          {head}
          <ChangedMark place={place} label={text} />
        </>
      ) : (
        head
      ),
      block,
    };
  };
  // An editor registered for the row (its provider, format or type) draws its control, the row's label and help kept; one
  // that throws or draws nothing leaves the row to its own control (EC-250).
  const formPath = place.path.slice(1);
  const editors = place.options.editors;
  const editor = editors?.find({ type: param.type, ...place.options.describe?.(formPath, param) });
  if (editor) {
    const labelId = uniqueId('msui-field');
    const { head, block } = rowHead(label, labelId);
    const drawn = drawEditor(editor, { name, path: formPath, label, labelId, param, binding, labels: place.labels });
    if (drawn != null)
      return withDisabled(
        withError(withSending(wrapper(<Row head={head}>{drawn}</Row>, block), place), place, labelId),
        place,
      );
  }
  // A group or a choice passes down the words its label and description do not match (as the search's walk): all of
  // them matched, all of its rows show.
  const inner = filter && derive(filter, (q) => searchRest(param.description ?? '', searchRest(label, q)));
  if (param.type === 'group' && !param.switchedBy) {
    return withDisabled(
      wrapper(
        <GroupControl
          label={label}
          param={param}
          binding={binding}
          filter={inner}
          force={searching(filter)}
          place={place}
        />,
      ),
      place,
      false,
    );
  }
  // Its help (a description, a legend; for a theme choice, the chosen theme's): a ? after the label, opening under the
  // row. The label's text has an id: the row's control is labelled by it (every field has a name).
  const labelId = uniqueId('msui-field');
  const { head, block } = rowHead(label, labelId);
  const wrap = (row: Child) =>
    withNote(withDisabled(withError(withSending(wrapper(row, block), place), place, labelId), place), place);
  switch (param.type) {
    case 'mapped':
      return wrap(
        isOnOff(param) ? (
          <OnOffControl label={label} labelId={labelId} head={head} param={param} binding={binding} place={place} />
        ) : (
          <MappedControl
            label={label}
            labelId={labelId}
            head={head}
            param={param}
            binding={binding}
            filter={inner}
            force={searching(filter)}
            place={place}
          />
        ),
      );
    case 'group': {
      // Switched by its boolean (PD's `switchedBy`): the on/off shape, the switch writing only the boolean (the other
      // values kept), its other params behind the sliders button.
      const key = param.switchedBy!;
      const { [key]: _switch, ...rest } = param.params;
      const rows = () => (
        <GroupFields params={rest} binding={binding} filter={inner} place={at(place, place.path, true)} />
      );
      return wrap(
        <SwitchControl
          label={label}
          labelId={labelId}
          head={head}
          place={place}
          binding={binding}
          on={derive(binding.value, (v) => !!v?.[key])}
          set={(v) => binding.set({ ...binding.value.value, [key]: v })}
          force={searching(filter)}
          settings={hasRows(rest) ? rows : undefined}
        />,
      );
    }
    case 'select':
      return wrap(
        <SelectRow
          label={label}
          labelId={labelId}
          search={place.labels.search}
          head={head}
          options={param.options}
          available={availableAt(place)}
          disabled={disabledAt(place)}
          binding={binding}
        />,
      );
    case 'color':
      return wrap(<ColorRow label={label} labelId={labelId} head={head} binding={binding} />);
    case 'multi-select':
      return wrap(
        <MultiSelectRow
          head={head}
          label={label}
          labelId={labelId}
          param={param}
          binding={binding}
          labels={place.labels}
          disabled={disabledAt(place)}
        />,
      );
    case 'mat4':
      return wrap(
        <Mat4Row head={head} label={label} labelId={labelId} param={param} binding={binding} labels={place.labels} />,
      );
    case 'line-graph':
      return wrap(
        <LineGraphRow
          head={head}
          label={label}
          labelId={labelId}
          param={param}
          binding={binding}
          labels={place.labels}
        />,
      );
    case 'color-list':
      return wrap(
        <ColorListRow
          head={head}
          label={label}
          labelId={labelId}
          param={param}
          binding={binding}
          labels={place.labels}
        />,
      );
    case 'object-list':
      return wrap(<ObjectListRow head={head} label={label} param={param} binding={binding} place={place} />);
    case 'conditioned':
      return wrap(
        <ConditionedControl
          head={head}
          label={label}
          labelId={labelId}
          param={param}
          binding={binding}
          place={place}
        />,
      );
    case 'script':
      return wrap(<ScriptControl head={head} label={label} labelId={labelId} binding={binding} place={place} />);
    default: {
      // the row's own reset, one edit; a row the form has no path to (a conditioned value's) sets its param's default
      const cleared = place.options.clearToDefault
        ? () =>
            place.form.param(formPath)
              ? place.form.useDefault(formPath)
              : binding.set((param as PD.Base<unknown>).defaultValue)
        : undefined;
      return wrap(
        <Row head={head}>
          {control(param, binding, labelId, label, place.labels, place.options.units?.[name], cleared) ?? (
            <Unclaimed
              label={label}
              labelId={labelId}
              binding={binding}
              open={place.options.elsewhere?.(place.path.slice(1), param)}
              labels={place.labels}
            />
          )}
        </Row>,
      );
    }
  }
}

function GroupControl(props: {
  label: string;
  param: PD.Group<any>;
  binding: FieldBinding;
  /** For its rows (cleared when the group's own name matches: all of them show). */
  filter?: ReadonlyState<string>;
  /** Open while searching. */
  force?: ReadonlyState<boolean>;
  place: Place;
}): Child {
  const { param, binding, filter, place } = props;
  // As v5's: a group with nothing to show has no row.
  if (!hasRows(param.params)) return null;
  const presets = param.presets;
  // A fold's rows are a level deeper; a flat group's at its own level.
  const fields = (params: PD.Params, deeper: boolean) => (
    <GroupFields params={params} binding={binding} filter={filter} place={inGroup(place, deeper)} />
  );
  // Its fold, open as the param says at first, then as the user leaves it (for the form's life).
  const folded = place.form.fold(`${place.path}#open`, !!param.isExpanded);
  // A preset sets the fields it names, over the group's current values (Mol*'s presets name them all).
  const apply = (value: unknown) => binding.set({ ...(binding.value.value ?? {}), ...(value as object) });
  const current = presets ? derive(binding.value, (v) => presetIndex(presets, v, true)) : undefined;
  // A flat group has no header of its own: its params are rows like the others, its presets a row before them.
  if (param.isFlat)
    return (
      <>
        {presets && current ? (
          <PresetsRow label={props.label} presets={presets} current={current} onPick={apply} labels={place.labels} />
        ) : null}
        {fields(param.params, false)}
      </>
    );
  // What differs from the defaults, in its head, while the form shows changes (a preset's name says it with presets).
  const changed = place.options.changes
    ? derive(place.form.changedCount(place.path.slice(1)), (n) => (n ? place.labels.changed(n) : ''))
    : undefined;
  // The preset its values match (named on the head), and what differs from the defaults beside it.
  const presetName =
    presets && current ? derive(current, (i) => (i === undefined ? place.labels.custom : presets[i][1])) : undefined;
  // Past two groups of nesting a group opens as a page of the form with a way back, not a fold in place (EC-251): the page
  // is `FormPage`, its rows the group's whole.
  if (place.depth >= 2) {
    const path = place.path.slice(1);
    return (
      <PageLink
        title={props.label}
        path={path}
        onOpen={() => place.form.openPage(path)}
        meta={headMeta(presetName, changed)}
        action={
          presets && current ? (
            <PresetsButton
              label={props.label}
              labels={place.labels}
              presets={() => presets}
              current={current}
              onPick={apply}
            />
          ) : undefined
        }
      />
    );
  }
  // A pivot (Mol*'s: a provider's id) is the group's main field: a row of its own, the rest folded under the group.
  const pivot = typeof param.pivot === 'string' && param.params[param.pivot] ? param.pivot : undefined;
  if (pivot && (!presets || !current)) {
    const { [pivot]: main, ...rest } = param.params;
    return (
      <>
        {fields({ [pivot]: main }, false)}
        {hasRows(rest) ? (
          <Collapsible title={props.label} state={folded} force={props.force} level={place.level} meta={changed}>
            {() => fields(rest, true)}
          </Collapsible>
        ) : null}
      </>
    );
  }
  if (!presets || !current)
    return (
      <Collapsible title={props.label} state={folded} force={props.force} level={place.level} meta={changed}>
        {() => fields(param.params, true)}
      </Collapsible>
    );
  // With presets: Presets at the header's end (as Mol*'s), the matching one named on the value column; a pick opens the
  // group so what it set shows.
  return (
    <Collapsible
      title={props.label}
      state={folded}
      force={props.force}
      level={place.level}
      meta={headMeta(presetName, changed)}
      action={
        <PresetsButton
          label={props.label}
          labels={place.labels}
          presets={() => presets}
          current={current}
          onPick={(v) => {
            apply(v);
            folded.set(true);
          }}
        />
      }
    >
      {() => fields(param.params, true)}
    </Collapsible>
  );
}

/** A fold's or page link's meta: the preset's name and "N changed" after it (EC-251: the head says what differs). */
function headMeta(
  preset: ReadonlyState<string> | undefined,
  changed: ReadonlyState<string> | undefined,
): ReadonlyState<string> | undefined {
  if (!preset || !changed) return preset ?? changed;
  return derive([preset, changed], (p, c) => (c ? `${p} · ${c}` : p));
}

/** Mol*'s on/off pattern (occlusion, shadows, outline): a mapped param whose choices are exactly 'on' and 'off'. */
function isOnOff(param: PD.Mapped<any>): boolean {
  const names = param.select.options.map((o) => o[0]).sort();
  return names.length === 2 && names[0] === 'off' && names[1] === 'on';
}

/**
 * An on/off mapped param: a switch, and while on, its own settings behind a sliders button after it, opening as rows a
 * level deeper under the row (occlusion's samples, radius, bias…). Turned on, the case's own default (a group's
 * `customDefault` when it has one).
 */
function OnOffControl(props: {
  label: string;
  labelId: string;
  head: Child;
  param: PD.Mapped<any>;
  binding: FieldBinding;
  place: Place;
}) {
  const { param, binding, place } = props;
  const inner = param.map('on');
  const settings = inner.type === 'group' && hasRows(inner.params) ? inner.params : undefined;
  const paramsBinding: FieldBinding = within(binding, {
    value: derive(binding.value, (v) => v?.params),
    set: (p) => binding.set({ name: 'on', params: p }),
  });
  return (
    <SwitchControl
      label={props.label}
      labelId={props.labelId}
      head={props.head}
      place={place}
      binding={binding}
      on={derive(binding.value, (v) => v?.name === 'on')}
      set={(v) => binding.set({ name: v ? 'on' : 'off', params: param.map(v ? 'on' : 'off').defaultValue })}
      settings={
        settings &&
        (() => <GroupFields params={settings} binding={paramsBinding} place={at(place, `${place.path}:on`, true)} />)
      }
    />
  );
}

/**
 * A mapped param (PD.Mapped, MappedStatic), as v5's `MappedControl`: the choice; when the chosen case's params are a
 * group, a sliders button after it opens them a level deeper (with the form's rules inside: essentials, then Advanced);
 * a flat group's params are rows at the same level, any other case's value one row under the choice. Its open state is
 * the form's (kept from one case to the next, as v5's).
 */
function MappedControl(props: {
  label: string;
  labelId?: string;
  head: Child;
  param: PD.Mapped<any>;
  binding: FieldBinding;
  /** For the chosen case's rows. */
  filter?: ReadonlyState<string>;
  /** Open while searching. */
  force?: ReadonlyState<boolean>;
  place: Place;
}) {
  const { param, binding, place } = props;
  const name = derive(binding.value, (v) => v?.name as string | undefined);
  const nameBinding: FieldBinding = within(binding, {
    value: name,
    set: (n) => binding.set({ name: n, params: param.map(n).defaultValue }),
  });
  /** Does the case have params behind the button (a group that is not flat, with a row to show)? */
  const toggled = (n: string | undefined) => {
    if (n === undefined) return false;
    const inner = param.map(n);
    return inner.type === 'group' && !inner.isFlat && hasRows(inner.params);
  };
  const hasToggle = derive(name, toggled);
  const open = place.form.fold(`${place.path}#params`);
  const shown = props.force ? derive([open, props.force], (o, f) => o || f) : open;
  const toggle = (
    <Show when={hasToggle}>
      {() => (
        <ExpandButton open={shown} label={place.labels.settingsOf(props.label)} onClick={() => open.set(!open.value)} />
      )}
    </Show>
  );
  return (
    <>
      <SelectRow
        label={props.label}
        labelId={props.labelId}
        search={place.labels.search}
        head={props.head}
        options={param.select.options}
        available={availableAt(place)}
        disabled={disabledAt(place)}
        binding={nameBinding}
        after={toggle}
      />
      <Show when={name}>
        {(n) => {
          const inner = param.map(n);
          const paramsBinding: FieldBinding = within(binding, {
            value: derive(binding.value, (v) => v?.params),
            set: (p) => binding.set({ name: n, params: p }),
          });
          const path = `${place.path}:${n}`;
          if (inner.type === 'group') {
            // A flat group (PD's isFlat) reads as more rows at the same level.
            if (inner.isFlat)
              return (
                <GroupFields
                  params={inner.params}
                  binding={paramsBinding}
                  filter={props.filter}
                  place={at(place, path)}
                />
              );
            if (!hasRows(inner.params)) return null;
            return (
              <Show when={shown} reveal>
                {() => (
                  <GroupFields
                    params={inner.params}
                    binding={paramsBinding}
                    filter={props.filter}
                    place={at(place, path, true)}
                  />
                )}
              </Show>
            );
          }
          // Another kind of value: its own row, named by the case (as v5's), a level deeper.
          return (
            <Nested level={place.level + 1}>
              <ParamRow
                name={n}
                param={inner}
                binding={paramsBinding}
                filter={props.filter}
                place={at(place, path, true)}
              />
            </Nested>
          );
        }}
      </Show>
    </>
  );
}

/**
 * The params of a group as rows (the form's rules: essentials, Advanced, categories, hideIf on the group's values),
 * bound to the group's value object, at their place's level.
 */
function GroupFields(props: {
  params: PD.Params;
  binding: FieldBinding;
  filter?: ReadonlyState<string>;
  place: Place;
}) {
  const { params, binding } = props;
  return (
    <Nested level={props.place.level}>
      <ParamControls
        params={params}
        field={(k) => keyBinding(binding, k)}
        visible={(k) => {
          const hideIf = params[k].hideIf;
          if (!hideIf) return undefined;
          return derive(binding.value, (v) => !hideIf(v ?? {}));
        }}
        filter={props.filter}
        place={props.place}
      />
    </Nested>
  );
}

/** Conditioned: the condition as a choice, then the value's own control for it, a level deeper. */
function ConditionedControl(props: {
  head: Child;
  label: string;
  labelId?: string;
  param: PD.Conditioned<any, any, any>;
  binding: FieldBinding;
  place: Place;
}) {
  const { param, binding, place } = props;
  const condition = derive(binding.value, (v) => String(param.conditionForValue(v)));
  const conditionBinding: FieldBinding = within(binding, {
    value: condition,
    set: (c) => binding.set(param.conditionedValue(binding.value.value, c)),
  });
  return (
    <>
      <SelectRow
        label={props.label}
        labelId={props.labelId}
        search={place.labels.search}
        head={props.head}
        options={param.select.options}
        available={availableAt(place)}
        disabled={disabledAt(place)}
        binding={conditionBinding}
      />
      <Show when={condition}>
        {(c) => (
          <Nested level={place.level + 1}>
            <ParamRow
              name={c}
              param={param.conditionParams[c]}
              binding={binding}
              place={at(place, `${place.path}:${c}`, true)}
            />
          </Nested>
        )}
      </Show>
    </>
  );
}

/**
 * A group opened as a page (EC-251): a way back (to the form, or to the page it was opened from) and the group's rows
 * from the form's first level on, so the nesting past two levels never indents further. Its rows keep their paths in the
 * form (folds, errors, changes). Groups inside it past two levels open pages of their own, on top.
 */
export function FormPage(props: { path: string; place: Place }) {
  const { path, place } = props;
  const { form } = place;
  const param = form.param(path);
  if (param?.type !== 'group') {
    // A path that leads nowhere (the params changed under it): back.
    queueMicrotask(() => form.back());
    return null;
  }
  const pages = form.pages.value;
  const parent = pages.length > 1 ? form.param(pages[pages.length - 2]) : undefined;
  const titleOf = (p: string, g: PD.Any | undefined) => g?.label || nameToLabel(p.split(/[/:]/).pop() ?? p);
  const binding: FieldBinding = {
    value: form.valueOf(path),
    set: (v) => form.setAt(path, v),
    gesture: form.gesture(path),
  };
  return (
    <div class={classes.page}>
      <div class={field.row}>
        <span class={field.label}>
          <button
            type="button"
            class={classes.foldHeader}
            ref={(el: HTMLElement) => queueMicrotask(() => el.focus())}
            onClick={(e) => {
              // The way back lands on the row that opened this page (found by its path once the rows are drawn again).
              const root = e.currentTarget.closest(`.${field.form}`);
              form.back();
              queueMicrotask(() => root?.querySelector<HTMLElement>(`[data-page-path="${path}"]`)?.focus());
            }}
          >
            <Icon name="chevron-left" class={classes.chevron} />
            <CutText
              text={parent ? place.labels.backTo(titleOf(pages[pages.length - 2], parent)) : place.labels.back}
            />
          </button>
        </span>
      </div>
      <div class={classes.pageTitle} role="heading" aria-level="3">
        {titleOf(path, param)}
      </div>
      <GroupFields params={param.params} binding={binding} place={{ ...place, path: `/${path}`, level: 0, depth: 0 }} />
    </div>
  );
}

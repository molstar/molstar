/** @jsxImportSource @molstar/ui/dom */

/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 * @author Zuolin Cheng <zuolin8@vt.edu>
 * @author Alexander Rose <alexander.rose@weirdbyte.de>
 */

import { derive } from '@molstar/core/reactive';
import { Asset } from '@molstar/core/util/assets';
import { filePickerAccept } from '@molstar/core/util/browser';
import { ParamDefinition as PD } from '@molstar/core/util/param-definition';
import { Switch } from '../../components/switch/switch.js';
import { type Child, dropTarget, Show, setAttr, setStyle, setText, watch } from '../../dom/index.js';
import { Button } from '../../components/button/button.js';
import { ColorPicker, colorToHex, colorToRgb } from '../../components/color/color-picker.js';
import { Icon } from '../../components/icon/icon.js';
import { escapeDraft } from '../../components/field/draft.js';
import { classes as field } from '../../components/field/_generated/field.module.css.js';
import { classes } from './_generated/params-form.module.css.js';
import { PanelRow, UrlControl, Vec3Control } from './extra-controls.js';
import type { FieldBinding } from '../../components/field/field-binding.js';
import type { ParamsFormLabels } from './labels.js';
import { Interval } from '../../components/field/interval.js';
import { NumberField } from '../../components/field/number-field.js';
import { setValue } from '../../components/field/number-input.js';
import { Slider } from '../../components/field/slider.js';

/** A color: the swatch and its channels (decimal) in a field; the picker in a panel under it. */
export function ColorRow(props: { label: string; labelId: string; head: Child; binding: FieldBinding }) {
  const { binding, labelId } = props;
  const swatch = (<span class={classes.swatch} />) as HTMLElement;
  const channels = document.createTextNode('');
  watch([binding.value], () => {
    const v = binding.value.value as number;
    setStyle(swatch, 'background', colorToHex(v));
    setText(channels, colorToRgb(v));
  });
  return (
    <PanelRow
      head={props.head}
      label={props.label}
      labelledBy={`${labelId} ${labelId}-value`}
      field={
        <>
          {swatch}
          <span class={classes.channels} id={`${labelId}-value`}>
            {channels}
          </span>
        </>
      }
      panel={() => <ColorPicker value={binding.value} onChange={(c) => binding.set(c)} gesture={binding.gesture} />}
    />
  );
}

/**
 * Files (PD.File, PD.FileList): a field like a select's, "Select files…" until some are chosen, then their names; a
 * click picks, files dropped on it are taken too, ✕ clears.
 */
function FileControl(props: {
  param: PD.FileParam | PD.FileListParam;
  binding: FieldBinding;
  labelId?: string;
  labels: ParamsFormLabels;
}) {
  const l = props.labels;
  const { param, binding, labelId } = props;
  const multiple = param.type === 'file-list';
  const take = (files: readonly File[]) => {
    if (!files.length) return;
    binding.set(multiple ? files.map((f) => Asset.File(f)) : Asset.File(files[0]));
  };
  const input = (
    <input
      type="file"
      hidden
      multiple={multiple}
      accept={filePickerAccept(param.accept)}
      onChange={(e) => {
        take([...(e.currentTarget.files ?? [])]);
        e.currentTarget.value = '';
      }}
    />
  ) as HTMLInputElement;
  const names = derive(binding.value, (v: Asset.File | Asset.File[] | null) =>
    (v ? (Array.isArray(v) ? v : [v]) : []).map((f) => f.name),
  );
  const namesText = document.createTextNode('');
  const nameField = (
    <span class={classes.fileNames} id={labelId ? `${labelId}-value` : undefined}>
      {namesText}
    </span>
  ) as HTMLElement;
  const root = (
    <div class={classes.file}>
      <button
        type="button"
        class={classes.filePick}
        aria-labelledby={labelId ? `${labelId} ${labelId}-value` : undefined}
        onClick={() => input.click()}
      >
        {nameField}
      </button>
      <Show when={derive(names, (n) => n.length > 0)}>
        {() => (
          <button
            type="button"
            class={classes.fileClear}
            aria-label={l.clearFile}
            data-tip={l.clearFile}
            onClick={() => binding.set(null)}
          >
            <Icon name="x" />
          </button>
        )}
      </Show>
      {input}
    </div>
  ) as HTMLElement;
  // files dropped on the field are taken (its `data-dragging` while a drag is over); the shell's drop leaves them alone
  dropTarget(root, { onDrop: take });
  watch([names], () => {
    const n = names.value;
    setAttr(nameField, 'data-empty', n.length === 0);
    setText(namesText, n.length === 0 ? (multiple ? l.selectFiles : l.selectFile) : l.files(n));
  });
  return root;
}

/** A plain row's control, labelled by the row's label (`labelId`; `label` its text, for the parts of a compound one). */
export function control(
  param: PD.Any,
  binding: FieldBinding,
  labelId: string,
  label: string,
  labels: ParamsFormLabels,
  unit?: string,
  /** A number emptied (`FormOptions.clearToDefault`); none: the old value comes back. */
  onClear?: () => void,
): Child {
  switch (param.type) {
    case 'boolean':
      return <Toggle binding={binding} labelId={labelId} />;
    case 'number':
      return <NumberControl param={param} binding={binding} labelId={labelId} unit={unit} onClear={onClear} />;
    case 'text':
      return (
        <TextControl binding={binding} labelId={labelId} placeholder={param.placeholder} multiline={param.multiline} />
      );
    case 'file':
    case 'file-list':
      return <FileControl param={param} binding={binding} labelId={labelId} labels={labels} />;
    case 'vec3':
      return <Vec3Control param={param} binding={binding} label={label} labels={labels} />;
    case 'interval':
      return (
        <Interval
          value={binding.value}
          onChange={(v) => binding.set(v)}
          gesture={binding.gesture}
          min={param.min}
          max={param.max}
          step={param.step}
          unit={unit}
          ends={[labels.intervalEnd(label, 'from'), labels.intervalEnd(label, 'to')]}
        />
      );
    case 'url':
      return <UrlControl binding={binding} labelId={labelId} />;
    default:
      return null;
  }
}

/** A value read as a short line (a param no editor claims). */
export function summarize(value: unknown): string {
  if (value === undefined || value === null) return '';
  if (Array.isArray(value)) return `${value.length} ${value.length === 1 ? 'item' : 'items'}`;
  if (typeof value === 'object') {
    try {
      return JSON.stringify(value);
    } catch {
      return String(value);
    }
  }
  return String(value);
}

/**
 * A param no editor claims (a type the form does not draw: a value reference, a type of an extension): its value
 * read-only, and "Open where it lives" when a command or node edits it elsewhere (`elsewhere`); never "unsupported"
 * (EC-248). The rest of the form works.
 */
export function Unclaimed(props: {
  label: string;
  labelId: string;
  binding: FieldBinding;
  open?: () => void;
  labels: ParamsFormLabels;
}) {
  const text = document.createTextNode('');
  watch([props.binding.value], () => setText(text, summarize(props.binding.value.value)));
  return (
    <>
      <span class={classes.count} id={`${props.labelId}-value`} data-tip-overflow="">
        {text}
      </span>
      {props.open ? (
        <Button
          variant="ghost"
          size="sm"
          aria-label={props.labels.openWhereItLivesOf(props.label)}
          onClick={props.open}
        >
          {props.labels.openWhereItLives}
        </Button>
      ) : null}
    </>
  );
}

/**
 * Text: one line, or several (a description, a script: a field that grows by hand, Enter makes a new line). Committed on
 * `change` (blur; Enter in one line). A draft (text that differs from the committed value) owns Escape: it puts the
 * committed value back and keeps the focus (params §2, `data-msui-escape`); with no draft Escape is not the field's.
 */
function TextControl(props: { binding: FieldBinding; labelId?: string; placeholder?: string; multiline?: boolean }) {
  const { binding } = props;
  const committed = () => {
    const v = binding.value.value;
    return v === null || v === undefined ? '' : String(v);
  };
  const el = (
    props.multiline ? (
      <textarea
        class={field.textarea}
        rows={6}
        aria-labelledby={props.labelId}
        placeholder={props.placeholder}
        onChange={(e) => binding.set(e.currentTarget.value)}
      />
    ) : (
      <input
        class={field.input}
        aria-labelledby={props.labelId}
        placeholder={props.placeholder}
        onChange={(e) => binding.set(e.currentTarget.value)}
      />
    )
  ) as HTMLInputElement | HTMLTextAreaElement;
  const draft = escapeDraft(el, committed);
  watch([binding.value], () => {
    setValue(el, binding.value.value);
    draft.claim();
  });
  return el;
}

export function Toggle(props: { binding: FieldBinding<boolean>; labelId?: string }) {
  const { binding } = props;
  return <Switch on={binding.value} onChange={(on) => binding.set(on)} aria-labelledby={props.labelId} />;
}

/** A number: a slider with both bounds (on a log scale by its param's: `PD.getNumericSlider`), else a number field. */
function NumberControl(props: {
  param: PD.Numeric;
  binding: FieldBinding<number>;
  labelId?: string;
  unit?: string;
  onClear?: () => void;
}) {
  const { param, binding, labelId, unit, onClear } = props;
  const track = PD.getNumericSlider(param);
  if (!track)
    return (
      <NumberField
        value={binding.value}
        onChange={(v) => binding.set(v)}
        min={param.min}
        max={param.max}
        step={param.step}
        unit={unit}
        onClear={onClear}
        aria-labelledby={labelId}
      />
    );
  return (
    <Slider
      value={binding.value}
      onChange={(v) => binding.set(v)}
      gesture={binding.gesture}
      min={param.min!}
      max={param.max!}
      step={param.step}
      track={track.log ? track : undefined}
      unit={unit}
      onClear={onClear}
      aria-labelledby={labelId}
    />
  );
}

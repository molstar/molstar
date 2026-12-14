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
import { type Child, dropTarget, on, onCleanup, Show, setAttr, setStyle, setText, watch } from '../../dom/index.js';
import { Button } from '../button/button.js';
import { ColorPicker, colorToHex, colorToRgb } from '../color/color-picker.js';
import { Icon } from '../icon/icon.js';
import { EscapeClaim } from '../popover/dismiss.js';
import { classes } from './_generated/params-form.module.css.js';
import { IntervalControl, PanelRow, UrlControl, Vec3Control } from './extra-controls.js';
import type { FieldBinding } from './field-binding.js';
import type { ParamsFormLabels } from './labels.js';
import { formatNumber, frameInput, holdNumber, NumberInput, setValue } from './number-input.js';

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
      panel={() => <ColorPicker value={binding.value} onChange={(c) => binding.set(c)} />}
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
      return <IntervalControl param={param} binding={binding} label={label} labels={labels} />;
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
  // the draft's claim on Escape, so an overlay or the ladder waits for the next one (shell §4)
  const claim = () => setAttr(el, EscapeClaim, el.value !== committed() ? 'own' : false);
  const onKeyDown = (e: KeyboardEvent) => {
    // a key that ends an IME composition is the composition's
    if (e.key !== 'Escape' || e.isComposing || el.value === committed()) return;
    el.value = committed();
    claim();
    e.preventDefault();
    e.stopPropagation();
  };
  const el = (
    props.multiline ? (
      <textarea
        class={classes.textarea}
        rows={6}
        aria-labelledby={props.labelId}
        placeholder={props.placeholder}
        onInput={claim}
        onChange={(e) => binding.set(e.currentTarget.value)}
      />
    ) : (
      <input
        class={classes.input}
        aria-labelledby={props.labelId}
        placeholder={props.placeholder}
        onInput={claim}
        onChange={(e) => binding.set(e.currentTarget.value)}
      />
    )
  ) as HTMLInputElement | HTMLTextAreaElement;
  // on the field itself, not delegated: the Escape taken (prevented) before a listener between the field and the
  // document hears it (an app's Escape order on its root), so one Escape does one thing
  on(el, 'keydown', onKeyDown);
  watch([binding.value], () => {
    setValue(el, binding.value.value);
    claim();
  });
  return el;
}

export function Toggle(props: { binding: FieldBinding<boolean>; labelId?: string }) {
  const { binding } = props;
  const el = (
    <button
      type="button"
      role="switch"
      class={classes.switch}
      aria-labelledby={props.labelId}
      onClick={() => binding.set(!binding.value.value)}
    >
      <span class={classes.knob} />
    </button>
  ) as HTMLElement;
  watch([binding.value], () => setAttr(el, 'aria-checked', String(!!binding.value.value)));
  return el;
}

/** The keys that move a slider (a keyboard drag: begun at the first, committed at its key's release). */
const RangeKeys = new Set(['ArrowLeft', 'ArrowRight', 'ArrowUp', 'ArrowDown', 'Home', 'End', 'PageUp', 'PageDown']);

function NumberControl(props: {
  param: PD.Numeric;
  binding: FieldBinding<number>;
  labelId?: string;
  unit?: string;
  onClear?: () => void;
}) {
  const { param, binding, labelId, unit } = props;
  // Its unit after the number, a column of its own (styles §5); the slider reads it with its value (`aria-valuetext`).
  const unitEl = () =>
    unit ? (
      <span class={classes.unit} aria-hidden="true">
        {unit}
      </span>
    ) : null;
  // Typed numbers keep to whichever bounds exist and to the step's decimals (`holdNumber`).
  const box = (cls: string) =>
    (
      <NumberInput
        class={cls}
        aria-labelledby={labelId}
        range={param}
        current={() => binding.value.value}
        commit={(v) => binding.set(v)}
        onClear={props.onClear}
      />
    ) as HTMLInputElement;
  // A slider needs both bounds; otherwise a number field. Its track in positions: the value's, or its logarithm's on a
  // log scale (`PD.getNumericSlider`).
  const track = PD.getNumericSlider(param);
  if (!track) {
    const input = box(`${classes.input} ${classes.numeric}`);
    watch([binding.value], () => setValue(input, formatNumber(binding.value.value, param.step)));
    if (!unit) return input;
    return (
      <div class={classes.numberWithUnit}>
        {input}
        {unitEl()}
      </div>
    );
  }
  const { min, max } = track;
  const step = track.step ?? (max - min) / 100;
  // A drag in the frame lane (dom §3): input events come several a frame, the field is set once a frame (it may update
  // a drawing of the scene).
  const drag = frameInput<number>(
    (v) => binding.set(v),
    (v) => Object.is(v, binding.value.value),
  );
  // The edit's phase (params §2): a press (pointer, or a key that moves it) begins it, the drag is live, the release
  // commits it with the last value (no frame waited for), a pointercancel, Escape or the row's end cancels it.
  const gesture = binding.gesture;
  let pressed: 'pointer' | 'key' | undefined;
  const begin = (by: 'pointer' | 'key') => {
    if (pressed) return;
    pressed = by;
    gesture?.begin();
  };
  const finish = () => {
    if (!pressed) return;
    pressed = undefined;
    drag.drop();
    const v = holdNumber(track.value(Number(range.value)), param);
    if (!Object.is(v, binding.value.value)) binding.set(v);
    gesture?.commit();
  };
  const cancel = () => {
    if (!pressed) return;
    pressed = undefined;
    drag.drop();
    gesture?.cancel();
  };
  if (gesture) onCleanup(cancel);
  const range = (
    <input
      class={classes.range}
      type="range"
      aria-labelledby={labelId}
      min={String(min)}
      max={String(max)}
      step={String(step)}
      onPointerDown={() => begin('pointer')}
      onPointerUp={finish}
      onPointerCancel={cancel}
      onKeyDown={(e) => {
        if (e.key === 'Escape') {
          if (pressed) e.preventDefault();
          cancel();
        } else if (RangeKeys.has(e.key)) begin('key');
      }}
      onKeyUp={(e) => {
        if (pressed === 'key' && RangeKeys.has(e.key)) finish();
      }}
      onBlur={finish}
      onInput={(e) => drag(holdNumber(track.value(Number(e.currentTarget.value)), param))}
      onChange={() => {
        if (pressed === 'pointer') finish();
      }}
    />
  ) as HTMLInputElement;
  const number = box(classes.number);
  watch([binding.value], () => {
    const v = binding.value.value;
    const position = track.position(v);
    setValue(range, position);
    // The filled part of the track (no native accent fill: a setting is not the action).
    setStyle(range, '--msui-params-progress', `${(100 * (position - min)) / (max - min || 1)}%`);
    setValue(number, formatNumber(v, param.step));
    // The unit is read with the value (it is shown beside the field, not in it).
    if (unit) setAttr(range, 'aria-valuetext', `${formatNumber(v, param.step)} ${unit}`);
  });
  return (
    // A container: below about 120 px it drops its track and keeps the number (styles §5, the narrow form).
    <div class={classes.slider} data-unit={unit ? '' : undefined}>
      {range}
      {number}
      {unitEl()}
    </div>
  );
}

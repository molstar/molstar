/** @jsxImportSource @molstar/ui/dom */

/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

import type { ReadonlyState } from '@molstar/core/reactive';
import { type MaybeReactive, setAttr, setStyle, setText, uniqueId, watch } from '../../dom/index.js';
import { held } from '../../state.js';
import { classes } from './_generated/field.module.css.js';
import type { FieldGesture } from './field-binding.js';
import { fieldEdit, rangeEvents } from './field-edit.js';
import { formatNumber, holdNumber, NumberInput, type NumberRange, setValue } from './number-input.js';

/** What a field shows for several values, where a number would be (field §4). */
export const SeveralMark = '—';
/** What is said of several values. */
export const SeveralText = 'Several values';

/** What the fields a drag changes share (field §3, §4). */
export interface DraggedFieldProps {
  /**
   * The host's edit (a transaction): each change comes between its `begin` and its `commit` (one step) or its `cancel`
   * (Escape, a lost pointer, the field gone), which is the host's to undo. None: a cancel tells `onChange` the value
   * before.
   */
  gesture?: FieldGesture;
  /**
   * The field stands for several values that differ: none of them is shown, the first change is for all of them. Give
   * `gesture` with it: only the host knows what a cancel puts back (without one, what was dragged stays).
   */
  several?: MaybeReactive<boolean | undefined>;
  /** What is said of several values (a reader, the tooltip); default "Several values". */
  severalText?: string;
  /** The unit after the number, said with it; a state of it keeps its place while empty. None: no room for one. */
  unit?: MaybeReactive<string>;
}

/** A slider's track in positions (a log scale's are the logarithms): `ParamDefinition`'s `NumericSlider` is one. */
export interface SliderTrack {
  readonly min: number;
  readonly max: number;
  readonly step?: number;
  position(value: number): number;
  value(position: number): number;
}

export interface SliderProps extends DraggedFieldProps {
  value: MaybeReactive<number | undefined>;
  /** Told the new value: once a frame while dragged, held to the bounds and the step's decimals. */
  onChange(value: number): void;
  min: number;
  max: number;
  step?: number;
  /** The track, where a position is not the value (a log scale). */
  track?: SliderTrack;
  /** The number in a field after the track, to type (default); false: the track alone, its unit only said. */
  number?: boolean;
  /** The number's field emptied (`NumberField`'s `onClear`). */
  onClear?(): void;
  disabled?: MaybeReactive<boolean | undefined>;
  'aria-label'?: MaybeReactive<string>;
  'aria-labelledby'?: string;
  class?: string;
}

/** A field's unit, after what it measures. */
export function Unit(props: { unit: ReadonlyState<string>; id?: string }) {
  const text = document.createTextNode('');
  watch([props.unit], () => setText(text, props.unit.value));
  return (
    <span class={classes.unit} id={props.id} aria-hidden="true">
      {text}
    </span>
  );
}

/** `props.unit` as a state; undefined where there is none to keep room for. */
export function unitOf(unit: MaybeReactive<string> | undefined): ReadonlyState<string> | undefined {
  return unit === undefined || unit === '' ? undefined : held(unit, '');
}

/**
 * A number on a track, and in a field after it (field §3): a drag is one edit, live once a frame; a key held on it is
 * one too. The unit follows the number and is read with it.
 */
export function Slider(props: SliderProps) {
  const { min, max, step } = props;
  const range: NumberRange = { min, max, step };
  const track: SliderTrack = props.track ?? { min, max, step, position: (v) => v, value: (p) => p };
  const value = held<number | undefined>(props.value, undefined);
  const several = held(props.several, false);
  const unit = unitOf(props.unit);
  const current = () => (several.value ? undefined : value.value);
  const edit = fieldEdit<number | undefined>({
    // (of several values there is no one value before: what a cancel puts back is the gesture's)
    value: current,
    set: (v) => v !== undefined && props.onChange(v),
    show: () => show(),
    ...(props.gesture ? { gesture: props.gesture } : {}),
  });
  const show = () => setValue(el, String(track.position(edit.value() ?? value.value ?? min)));
  const el = (
    <input
      class={classes.range}
      type="range"
      aria-label={props['aria-label']}
      aria-labelledby={props['aria-labelledby']}
      min={String(track.min)}
      max={String(track.max)}
      step={String(track.step ?? (track.max - track.min) / 100)}
      {...rangeEvents(edit, () => holdNumber(track.value(Number(el.value)), range))}
    />
  ) as HTMLInputElement;
  const number =
    props.number === false
      ? undefined
      : ((
          <NumberInput
            class={classes.number}
            aria-label={props['aria-label']}
            aria-labelledby={props['aria-labelledby']}
            range={range}
            current={edit.value}
            commit={(v) => edit.change(v)}
            onClear={props.onClear && (() => props.onClear?.())}
          />
        ) as HTMLInputElement);
  const words = props.severalText ?? SeveralText;
  const unitId = unit && number ? uniqueId('msui-slider-unit') : undefined;
  if (number) setAttr(number, 'aria-describedby', unitId);
  watch(unit ? [value, several, unit] : [value, several], () => {
    const v = value.value ?? min;
    const no = several.value;
    show();
    // the filled part of the track (no native accent fill: a setting is not the action)
    const at = no ? 0 : (100 * (track.position(v) - track.min)) / (track.max - track.min || 1);
    setStyle(el, '--msui-range-progress', `${at}%`);
    setAttr(el, 'data-several', !!no);
    const text = formatNumber(v, step);
    const u = unit?.value;
    setAttr(el, 'aria-valuetext', no ? words : u ? `${text} ${u}` : props.track ? text : undefined);
    if (number) {
      setValue(number, no ? '' : text);
      showSeveral(number, !!no, words);
    }
  });
  // (a form disables its rows' controls itself: only a slider told so writes it)
  if (props.disabled !== undefined) {
    const disabled = held(props.disabled, false);
    watch([disabled], () => {
      el.disabled = !!disabled.value;
      if (number) number.disabled = !!disabled.value;
    });
  }
  return (
    // a container: below about 120 px it drops its track and keeps the number (styles §5, the narrow form)
    <div
      class={props.class ? `${classes.slider} ${props.class}` : classes.slider}
      data-unit={unit && number ? '' : undefined}
      data-plain={number ? undefined : ''}
    >
      {el}
      {number}
      {unit && number ? <Unit unit={unit} id={unitId} /> : null}
    </div>
  );
}

/** A number's field for several values (field §4): empty, a dash in it, said and in its tooltip. */
export function showSeveral(
  input: HTMLInputElement,
  several: boolean,
  words: string,
  own?: { placeholder?: string; tip?: string },
) {
  setAttr(input, 'placeholder', several ? SeveralMark : own?.placeholder || undefined);
  setAttr(input, 'aria-description', several ? words : undefined);
  setAttr(input, 'data-tip', several ? words : own?.tip);
}

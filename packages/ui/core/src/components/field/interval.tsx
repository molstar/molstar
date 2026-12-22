/** @jsxImportSource @molstar/ui/dom */

/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

import { type Child, type MaybeReactive, setAttr, setStyle, setText, uniqueId, watch } from '../../dom/index.js';
import { held } from '../../state.js';
import { classes } from './_generated/field.module.css.js';
import { fieldEdit, rangeEvents } from './field-edit.js';
import { formatNumber, holdNumber, NumberInput, setValue } from './number-input.js';
import { type DraggedFieldProps, SeveralMark, SeveralText, showSeveral, Unit, unitOf } from './slider.js';

export interface IntervalProps extends DraggedFieldProps {
  value: MaybeReactive<readonly [number, number] | undefined>;
  /** Told the new ends, low then high: once a frame while one is dragged, held to the bounds and the step's decimals. */
  onChange(value: [number, number]): void;
  /** Both: a track with two knobs. Without one, two number fields, each up to the other. */
  min?: number;
  max?: number;
  step?: number;
  /** The names of the low and the high end ("Range from", "Range to"). */
  ends: readonly [string, string];
  disabled?: MaybeReactive<boolean | undefined>;
  /** What names the pair as a group (a row's label); each end keeps its own name. */
  'aria-labelledby'?: string;
  class?: string;
}

const same = (a: readonly number[] | undefined, b: readonly number[] | undefined) =>
  a === b || (!!a && !!b && a[0] === b[0] && a[1] === b[1]);

/**
 * Two ends of a range: one track, a knob for each, what they hold after it (field §3: a knob's drag is one edit, as a
 * slider's); without both bounds there is no track to place them on: two number fields. The ends cannot cross.
 */
export function Interval(props: IntervalProps) {
  const value = held<readonly [number, number] | undefined>(props.value, undefined);
  const several = held(props.several, false);
  const words = props.severalText ?? SeveralText;
  const unit = unitOf(props.unit);
  const current = () => (several.value ? undefined : value.value);
  const edit = fieldEdit<readonly [number, number] | undefined>({
    value: current,
    set: (v) => v && props.onChange([v[0], v[1]]),
    equals: same,
    show: () => show(),
    ...(props.gesture ? { gesture: props.gesture } : {}),
  });
  const ends = [0, 1] as const;
  const { min, max, step } = props;
  const unitId = unit && uniqueId('msui-interval-unit');
  const wrap = (cls: string, children: Child) => (
    <div
      class={props.class ? `${cls} ${props.class}` : cls}
      data-unit={unit ? '' : undefined}
      role={props['aria-labelledby'] ? 'group' : undefined}
      aria-labelledby={props['aria-labelledby']}
    >
      {children}
      {unit ? <Unit unit={unit} id={unitId} /> : null}
    </div>
  );

  // (a form disables its rows' controls itself: only an interval told so writes it)
  const enable = (inputs: readonly HTMLInputElement[]) => {
    if (props.disabled === undefined) return;
    const disabled = held(props.disabled, false);
    watch([disabled], () => {
      for (const input of inputs) input.disabled = !!disabled.value;
    });
  };

  if (min === undefined || max === undefined) {
    const inputs = ends.map(
      (i) =>
        (
          <NumberInput
            class={classes.number}
            aria-label={props.ends[i]}
            range={() =>
              i === 0 ? { min, max: edit.value()?.[1] ?? max, step } : { min: edit.value()?.[0] ?? min, max, step }
            }
            current={() => edit.value()?.[i]}
            commit={(n) => {
              // of several values, the end not typed is the one given
              const v = edit.value() ?? value.value ?? [n, n];
              edit.change(i === 0 ? [n, Math.max(n, v[1])] : [Math.min(n, v[0]), n]);
            }}
          />
        ) as HTMLInputElement,
    );
    for (const input of inputs) setAttr(input, 'aria-describedby', unitId);
    enable(inputs);
    watch([value, several], () => {
      for (const i of ends) {
        setValue(inputs[i], formatNumber(current()?.[i], step));
        showSeveral(inputs[i], !!several.value, words);
      }
    });
    return wrap(classes.pair, inputs);
  }

  const knobs: HTMLInputElement[] = [];
  /** The ends as the track shows them: of several values, the bounds. */
  const shown = () => edit.value() ?? ([min, max] as const);
  const show = () => {
    const v = shown();
    for (const i of ends) setValue(knobs[i], String(v[i]));
  };
  for (const i of ends) {
    const read = (): [number, number] => {
      const n = holdNumber(Number(knobs[i].value), { min, max, step });
      // the other end as it shows (the value may not have it yet: it is set in the frame)
      const other = Number(knobs[1 - i].value);
      const v: [number, number] = i === 0 ? [Math.min(n, other), other] : [other, Math.max(n, other)];
      knobs[i].value = String(v[i]);
      return v;
    };
    knobs[i] = (
      <input
        class={classes.knob}
        type="range"
        min={String(min)}
        max={String(max)}
        step={String(step ?? (max - min) / 100)}
        aria-label={props.ends[i]}
        {...rangeEvents(edit, read)}
      />
    ) as HTMLInputElement;
  }
  enable(knobs);
  const track = (<div class={classes.intervalTrack}>{knobs}</div>) as HTMLElement;
  const text = document.createTextNode('');
  const place = (v: number) => `${(100 * (v - min)) / (max - min || 1)}%`;
  watch(unit ? [value, several, unit] : [value, several], () => {
    const v = current() ?? ([min, max] as const);
    const no = !!several.value;
    show();
    // of two knobs at one place the upper one must have somewhere to go: past the middle that is the low end's
    setStyle(knobs[0], 'z-index', v[0] - min > max - v[0] ? '1' : '');
    setStyle(track, '--msui-interval-from', place(no ? min : v[0]));
    setStyle(track, '--msui-interval-to', place(no ? min : v[1]));
    setAttr(track, 'data-several', no);
    setText(text, no ? SeveralMark : `${formatNumber(v[0], step)}–${formatNumber(v[1], step)}`);
    const u = unit?.value;
    for (const i of ends)
      setAttr(knobs[i], 'aria-valuetext', no ? words : u ? `${formatNumber(v[i], step)} ${u}` : undefined);
  });
  return wrap(
    classes.interval,
    <>
      {track}
      <span class={classes.intervalValue}>{text}</span>
    </>,
  );
}

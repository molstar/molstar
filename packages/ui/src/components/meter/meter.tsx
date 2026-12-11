/** @jsxImportSource @molstar/ui/dom */

/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

import { derive } from '@molstar/core/reactive';
import { type Child, type MaybeReactive, uniqueId } from '../../dom/index.js';
import { held } from '../../state.js';
import { classes } from './_generated/meter.module.css.js';

export interface MeterProps {
  /** What it measures ("Memory", "Coverage"): shown muted at its start, and its accessible name. */
  label: string;
  /**
   * Where it is, between `min` and `max`; a state is followed in place. A value outside them fills to that end and is
   * read at it (`aria-valuenow` within the bounds), its words (`format`) saying the real value.
   */
  value: MaybeReactive<number>;
  /** Default 0. With `max` the wrong way round, the two are taken in order. */
  min?: number;
  /** Default 1. Equal to `min`: an empty range, full from `min` on. */
  max?: number;
  /** The value in words, shown at its end and read (`aria-valuetext`); default the share in percent ("42%"). */
  format?: (value: number, min: number, max: number) => string;
  /**
   * A place on the track worth naming (a limit, a target): a 1px tick through the track at `at` (a value between `min`
   * and `max`, clamped to the track), its `label` in the track's tip and after the value in `aria-valuetext`.
   */
  mark?: { at: number; label: string };
  class?: string;
}

/**
 * Where `value` is between `min` and `max`, 0 to 1, clamped. An empty range (`min` equal to `max`) is full from `min`
 * on; a value that is not a number is at `min`.
 */
export function meterShare(value: number, min: number, max: number): number {
  if (Number.isNaN(value)) return 0;
  if (max <= min) return value >= min ? 1 : 0;
  return Math.min(1, Math.max(0, (value - min) / (max - min)));
}

const percent = (value: number, min: number, max: number) => `${Math.round(100 * meterShare(value, min, max))}%`;

/**
 * A small meter (styles §10, small parts): its label muted, a bar 4px high (its track the sunken surface, its fill the
 * accent) and its value in words, on one line a row high. `role="meter"` with `aria-valuenow`, `aria-valuemin`,
 * `aria-valuemax` and `aria-valuetext`, named by its label. Not a control: it takes no focus and no press.
 *
 * Rules: the fill's share is clamped to the track; a value past `max` (under `min`) is also drawn past the end: the
 * meter's `data-over` (`data-under`) and a notch on the track's end, so a full bar never reads as an exact one (the
 * words say the real value). A `mark` is a 1px tick through the track at its place, its words in the track's tip and
 * after the value's in `aria-valuetext`; the tick is decoration (`aria-hidden`), the words are the meaning.
 */
export function Meter(props: MeterProps) {
  // bounds given the wrong way round are taken in order (ARIA's min is never over its max)
  const [min, max] = (props.min ?? 0) <= (props.max ?? 1) ? [props.min ?? 0, props.max ?? 1] : [props.max!, props.min!];
  const format = props.format ?? percent;
  const value = held(props.value, min);
  const id = uniqueId('msui-meter');
  const share = derive(value, (v) => meterShare(v, min, max));
  // ARIA's value stays within its bounds; the real value, past them, is in the words (`aria-valuetext`)
  const now = derive(value, (v) => String(Number.isNaN(v) ? min : Math.min(max, Math.max(min, v))));
  const text = derive(value, (v) => format(v, min, max));
  const mark = props.mark;
  const spoken = mark ? derive(text, (t) => `${t}, ${mark.label}`) : text;
  const over = derive(value, (v) => (v > max ? '' : undefined));
  const under = derive(value, (v) => (v < min ? '' : undefined));
  return (
    <div
      class={props.class ? `${classes.meter} ${props.class}` : classes.meter}
      role="meter"
      aria-labelledby={id}
      aria-valuemin={String(min)}
      aria-valuemax={String(max)}
      aria-valuenow={now}
      aria-valuetext={spoken}
      data-over={over}
      data-under={under}
    >
      <span class={classes.label} id={id}>
        {props.label}
      </span>
      <span class={classes.track} aria-hidden="true" data-tip={mark?.label}>
        <span class={classes.fill} style={derive(share, (s) => `inline-size: ${s * 100}%`)} />
        {mark ? (
          <span
            class={classes.mark}
            style={`inset-inline-start: calc(${meterShare(mark.at, min, max)} * (100% - 1px))`}
          />
        ) : undefined}
      </span>
      <span class={classes.value} aria-hidden="true">
        {text}
      </span>
    </div>
  );
}

/** A list of meters on shared columns. */
export interface MeterListProps {
  children?: Child;
  class?: string;
}

/**
 * Meters one under another on shared columns (styles §10, small parts): the labels in one column, the tracks in the
 * next, the values in the last, each meter a subgrid across them, so every track starts and ends on one line down the
 * list. Why a list of its own: a meter alone sizes its label and value to their own words, and stacked meters' tracks
 * would start and end where each one's words end.
 */
export function MeterList(props: MeterListProps) {
  return <div class={props.class ? `${classes.list} ${props.class}` : classes.list}>{props.children}</div>;
}

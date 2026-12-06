/** @jsxImportSource @molstar/ui/dom */

/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

import { derive } from '@molstar/core/reactive';
import { type MaybeReactive, uniqueId } from '../../dom/index.js';
import { held } from '../../state.js';
import { classes } from './_generated/meter.module.css.js';

export interface MeterProps {
  /** What it measures ("Memory", "Coverage"): shown muted at its start, and its accessible name. */
  label: string;
  /** Where it is, between `min` and `max`; a state is followed in place. A value outside them fills to the end. */
  value: MaybeReactive<number>;
  /** Default 0. */
  min?: number;
  /** Default 1. */
  max?: number;
  /** The value in words, shown at its end and read (`aria-valuetext`); default the share in percent ("42%"). */
  format?: (value: number, min: number, max: number) => string;
  class?: string;
}

const percent = (value: number, min: number, max: number) => `${Math.round((100 * (value - min)) / (max - min || 1))}%`;

/**
 * A small meter (styles §10, small parts): its label muted, a bar 4px high (its track the sunken surface, its fill the
 * accent) and its value in words, on one line a row high. `role="meter"` with `aria-valuenow`, `aria-valuemin`,
 * `aria-valuemax` and `aria-valuetext`, named by its label. Not a control: it takes no focus and no press.
 */
export function Meter(props: MeterProps) {
  const min = props.min ?? 0;
  const max = props.max ?? 1;
  const format = props.format ?? percent;
  const value = held(props.value, min);
  const id = uniqueId('msui-meter');
  const share = derive(value, (v) => Math.min(1, Math.max(0, (v - min) / (max - min || 1))));
  const text = derive(value, (v) => format(v, min, max));
  return (
    <div
      class={props.class ? `${classes.meter} ${props.class}` : classes.meter}
      role="meter"
      aria-labelledby={id}
      aria-valuemin={String(min)}
      aria-valuemax={String(max)}
      aria-valuenow={derive(value, String)}
      aria-valuetext={text}
    >
      <span class={classes.label} id={id}>
        {props.label}
      </span>
      <span class={classes.track} aria-hidden="true">
        <span class={classes.fill} style={derive(share, (s) => `inline-size: ${s * 100}%`)} />
      </span>
      <span class={classes.value} aria-hidden="true">
        {text}
      </span>
    </div>
  );
}

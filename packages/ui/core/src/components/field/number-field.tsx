/** @jsxImportSource @molstar/ui/dom */

/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

import { isState, type ReadonlyState } from '@molstar/core/reactive';
import { type MaybeReactive, uniqueId, watch } from '../../dom/index.js';
import { held } from '../../state.js';
import { classes } from './_generated/field.module.css.js';
import { formatNumber, NumberInput, type NumberRange, setValue } from './number-input.js';
import { SeveralText, showSeveral, Unit, unitOf } from './slider.js';

export interface NumberFieldProps extends NumberRange {
  /** The number, or a state of it. */
  value: ReadonlyState<number | undefined> | number | undefined;
  /** Told the new number when one is committed (blur, Enter), held to the bounds and the step's decimals. */
  onChange(value: number): void;
  /**
   * The person emptied the field of the value it held, and committed that (blur, Enter): what empty means (back to the
   * default, "auto", no bound) is the caller's, who sets the value (undefined: the field stays empty, its `placeholder`
   * showing). One left as it is shows again. Not called for a field that held none, at Escape (the value back), nor
   * while disabled. Left out (a value that may not be absent): nothing is committed and the old value comes back.
   */
  onClear?(): void;
  /**
   * The unit after the number (σ, Å, %), a column of its own outside the field: a state of it changes it with the field
   * staying put, and keeps its place while empty (so a unit that comes and goes moves nothing). Without one the field takes
   * the whole width.
   */
  unit?: ReadonlyState<string> | string;
  /** The field stands for several values that differ (field §4): a dash in it, said; the first number is for all. */
  several?: MaybeReactive<boolean | undefined>;
  /** What is said of several values; default "Several values". */
  severalText?: string;
  /** The field's accessible name (it has no label of its own: a row, a caption names it). */
  'aria-label'?: string;
  'aria-labelledby'?: string;
  disabled?: boolean;
  /**
   * What holds while the field is empty (a default, "auto"), muted in it: the native placeholder, never a value (an empty
   * field commits no number). A number reads as the field's own numbers do; none once the field has a value.
   */
  placeholder?: ReadonlyState<number | string | undefined> | number | string;
  /** A width or a grid slot for the whole field and its unit. */
  class?: string;
}

/**
 * A number field of the params form's look, for what is not a params form (a row's value, a toolbar: the volume level in
 * σ): the typed number text (a comma is the decimal point), held to its bounds and step's decimals on commit, its unit
 * muted after it, outside the field, read with the value (`aria-describedby`).
 */
export function NumberField(props: NumberFieldProps) {
  const value = isState(props.value) ? (props.value as ReadonlyState<number | undefined>) : undefined;
  const several = held(props.several, false);
  const shown = () => (value ? value.value : (props.value as number | undefined));
  const current = () => (several.value ? undefined : shown());
  const unit = unitOf(props.unit);
  const unitId = unit && uniqueId('msui-number-unit');
  const input = (
    <NumberInput
      class={`${classes.input} ${classes.numeric}`}
      aria-label={props['aria-label']}
      aria-labelledby={props['aria-labelledby']}
      range={props}
      current={current}
      commit={(v) => props.onChange(v)}
      onClear={props.onClear && (() => props.onClear?.())}
    />
  ) as HTMLInputElement;
  input.disabled = !!props.disabled;
  if (unitId) input.setAttribute('aria-describedby', unitId);
  const placeholder = held(props.placeholder, undefined);
  watch(value ? [value, several, placeholder] : [several, placeholder], () => {
    setValue(input, formatNumber(current(), props.step));
    const p = placeholder.value;
    const own = typeof p === 'number' ? formatNumber(p, props.step) : p;
    showSeveral(input, !!several.value, props.severalText ?? SeveralText, { placeholder: own });
  });
  return (
    <div class={props.class ? `${classes.numberWithUnit} ${props.class}` : classes.numberWithUnit}>
      {input}
      {unit ? <Unit unit={unit} id={unitId} /> : null}
    </div>
  );
}

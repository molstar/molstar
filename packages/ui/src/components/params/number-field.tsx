/** @jsxImportSource @molstar/ui/dom */

/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

import type { ReadonlyState } from '@molstar/core/reactive';
import { isState } from '@molstar/core/reactive';
import { setAttr, setText, uniqueId, watch } from '../../dom/index.js';
import { held } from '../../state.js';
import { classes } from './_generated/params-form.module.css.js';
import { formatNumber, NumberInput, type NumberRange, setValue } from './number-input.js';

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
   * staying put, an empty unit keeps its place (so a unit that comes and goes moves nothing).
   */
  unit?: ReadonlyState<string> | string;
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
  const current = () => (value ? value.value : (props.value as number | undefined));
  const unitId = uniqueId('msui-number-unit');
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
  input.setAttribute('aria-describedby', unitId);
  setValue(input, formatNumber(current(), props.step));
  if (value) watch([value], () => setValue(input, formatNumber(value.value, props.step)));
  const placeholder = held(props.placeholder, undefined);
  watch([placeholder], () => {
    const p = placeholder.value;
    setAttr(input, 'placeholder', (typeof p === 'number' ? formatNumber(p, props.step) : p) || undefined);
  });
  const unit = props.unit;
  const unitState = isState(unit) ? (unit as ReadonlyState<string>) : undefined;
  const unitText = document.createTextNode(unitState ? unitState.value : ((unit as string | undefined) ?? ''));
  if (unitState) watch([unitState], () => setText(unitText, unitState.value));
  const unitEl = (
    <span class={classes.unit} id={unitId} aria-hidden="true">
      {unitText}
    </span>
  ) as HTMLElement;
  return (
    <div class={props.class ? `${classes.numberWithUnit} ${props.class}` : classes.numberWithUnit}>
      {input}
      {unitEl}
    </div>
  );
}

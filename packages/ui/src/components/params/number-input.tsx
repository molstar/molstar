/** @jsxImportSource @molstar/ui/dom */

/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

import { round } from '@molstar/core/util';
import { getPrecision } from '@molstar/core/util/number';
import { effect, frameState, on, setAttr } from '../../dom/index.js';
import { EscapeClaim } from '../popover/dismiss.js';

/** A number param's range (PD's `Range`): any of the bounds, the step. */
export interface NumberRange {
  min?: number;
  max?: number;
  step?: number;
}

/** The decimals kept and shown for a number without a step. */
const MaxDigits = 4;

/** A typed number: "0.5", "0,5" (a comma as the decimal point), " -1 "; NaN when it is not one. */
export function parseNumber(text: string): number {
  const t = text.trim().replace(',', '.');
  return t === '' ? Number.NaN : Number(t);
}

/** The decimals of a step (0.25 → 2, 2.5 → 1, 1 → 0); undefined without one. */
export function stepDigits(step?: number): number | undefined {
  return step !== undefined && step > 0 ? getPrecision(step) : undefined;
}

/**
 * A number as the field keeps it: rounded to its step's decimals (as v5's number field: the step's precision, not snapped
 * to a multiple of it; at most 4 decimals without a step), then clamped to whichever bounds exist.
 */
export function holdNumber(v: number, range: NumberRange = {}): number {
  let x = round(v, stepDigits(range.step) ?? MaxDigits);
  if (range.min !== undefined && x < range.min) x = range.min;
  if (range.max !== undefined && x > range.max) x = range.max;
  return x;
}

/**
 * A number's text: the step's decimals at least (0.5 with a step of 0.25 reads "0.50"), more when the value has them (up
 * to 4 past none), so a value set elsewhere reads as it is held; without a step, the value as it is (at most 4 decimals).
 */
export function formatNumber(v: number | undefined, step?: number): string {
  if (v === undefined || !Number.isFinite(v)) return '';
  const digits = stepDigits(step);
  if (digits === undefined) return String(round(v, MaxDigits));
  return v.toFixed(Math.max(digits, Math.min(MaxDigits, getPrecision(round(v, MaxDigits)))));
}

/**
 * A number shown at a fixed precision while its field is not focused (`digits` decimals, trailing zeros kept so a column
 * of them aligns: "-19.06"), the full value (`formatNumber`) while it is: a coordinate fits its field, and what is typed
 * starts from what is held (styles §5, numbers). Without `digits`, always the full value.
 */
export function showNumber(el: HTMLInputElement, v: number | undefined, step?: number, digits?: number) {
  const focused = el.ownerDocument?.activeElement === el;
  setValue(
    el,
    digits === undefined || focused || v === undefined || !Number.isFinite(v)
      ? formatNumber(v, step)
      : v.toFixed(digits),
  );
}

/**
 * An input's value ('' for none), written only when it differs (a write moves the caret). What it had typed is gone, and
 * its claim on Escape with it.
 */
export function setValue(el: HTMLInputElement | HTMLTextAreaElement, value: unknown) {
  setAttr(el, EscapeClaim, false);
  const v = value === null || value === undefined ? '' : String(value);
  if (el.value !== v) el.value = v;
}

/**
 * A typed number: text, not a native number field (that one shows decimals in the browser's locale, "0,5", while every
 * other number reads "0.5"; a comma typed is read as the decimal point). A commit (change: blur, Enter) is held
 * (`holdNumber`) and set when it differs; the field then says what holds, whether or not it changed (a clamp to the same
 * value, "1.50" for 1.5), and text that is no number goes back to the value. So does an emptied field, unless the caller
 * takes it (`onClear`, params §2). The caller writes the value (`setValue(el, formatNumber(v, step))` in its watch).
 */
export function NumberInput(props: {
  current(): number | undefined;
  commit(v: number): void;
  /**
   * The field emptied of a value it held, and that committed: what it means is the caller's. The field then shows what
   * is held. With it, an emptied field owns Escape until then: the value back, nothing called.
   */
  onClear?(): void;
  /** Its bounds and step; a function when they move (an interval's end: up to the other end). */
  range?: NumberRange | (() => NumberRange);
  class?: string;
  'aria-label'?: string;
  'aria-labelledby'?: string;
  'data-tip'?: string;
  /** Shown at this many decimals while not focused, the full value while it is (`showNumber`). */
  digits?: number;
}): HTMLInputElement {
  // Enter applies at once (a keydown some ancestor handles never reaches the browser's own `change`); the `change` that
  // follows it, if any, is the same text: skipped, until the next typing
  let applied = false;
  // typed and not yet applied (a window's blur keeps it: no change came)
  let dirty = false;
  // emptied of a value it holds, for a caller that takes that
  const emptied = (input: HTMLInputElement) =>
    !!props.onClear && input.value.trim() === '' && Number.isFinite(props.current() ?? Number.NaN);
  const apply = (input: HTMLInputElement) => {
    dirty = false;
    const range = typeof props.range === 'function' ? props.range() : props.range;
    if (emptied(input)) {
      if (!input.disabled) props.onClear?.();
      // what is held now: nothing, another value, or the same one (refused)
      setValue(input, formatNumber(props.current(), range?.step));
      return;
    }
    const n = parseNumber(input.value);
    const current = props.current();
    const v = Number.isFinite(n) ? holdNumber(n, range) : current;
    if (v !== undefined && Number.isFinite(v) && !Object.is(v, current)) props.commit(v);
    input.value = formatNumber(v, range?.step);
  };
  const step = () => (typeof props.range === 'function' ? props.range() : props.range)?.step;
  const el = (
    <input
      class={props.class}
      type="text"
      inputMode="decimal"
      aria-label={props['aria-label']}
      aria-labelledby={props['aria-labelledby']}
      data-tip={props['data-tip']}
      onInput={(e) => {
        applied = false;
        dirty = true;
        if (props.onClear) setAttr(e.currentTarget, EscapeClaim, emptied(e.currentTarget) ? 'own' : false);
      }}
      onFocus={(e) => {
        if (props.digits === undefined) return;
        // the full value in: a whole selection (Tab selects all) stays whole, so typing replaces it; else the caret
        // stays where the press put it (the shown text is the full one's start)
        const el = e.currentTarget;
        const whole = el.value.length > 0 && el.selectionStart === 0 && el.selectionEnd === el.value.length;
        const at = el.selectionStart ?? el.value.length;
        showNumber(el, props.current(), step(), props.digits);
        if (whole) el.select();
        else el.setSelectionRange(Math.min(at, el.value.length), Math.min(at, el.value.length));
      }}
      onBlur={(e) => {
        // the short value back, unless typed text waits (a window's blur: no change came to apply it)
        if (props.digits !== undefined && !dirty) showNumber(e.currentTarget, props.current(), step(), props.digits);
      }}
      onKeyDown={(e) => {
        if (e.key !== 'Enter' || e.isComposing) return;
        applied = true;
        apply(e.currentTarget);
      }}
      onChange={(e) => {
        if (applied) {
          applied = false;
          return;
        }
        apply(e.currentTarget);
      }}
    />
  ) as HTMLInputElement;
  // As a text field's draft (params §2): on the field itself, not delegated, so an overlay does not close on the same
  // key, whose blur would commit the emptied field.
  if (props.onClear)
    on<KeyboardEvent>(el, 'keydown', (e) => {
      if (e.key !== 'Escape' || e.isComposing || !emptied(el)) return;
      dirty = false;
      setValue(el, formatNumber(props.current(), step()));
      e.preventDefault();
      e.stopPropagation();
    });
  return el;
}

/**
 * Input published in the frame lane (dom §3: input events come several a frame; a set may update a drawing of
 * the scene): `offer` keeps the latest, the frame sets it unless the field already `holds` it. Only what was
 * offered since the last frame is published, so a drag back to the last dragged value after a change from elsewhere (a
 * typed value, a reset) is set again, and a resume sets nothing stale.
 */
export function frameInput<T>(set: (v: T) => void, holds: (v: T) => boolean): ((v: T) => void) & { drop(): void } {
  let pending = false;
  // Never equal: each frame's offer is published; whether it is new is the field's to say, not the last offer's.
  const offered = frameState<T | undefined>(undefined, () => false);
  effect(offered, (v) => {
    if (!pending) return;
    pending = false;
    if (!holds(v as T)) set(v as T);
  });
  const offer = (v: T) => {
    pending = true;
    offered.offer(v);
  };
  // A cancelled drag: what was offered since the last frame is not set.
  return Object.assign(offer, {
    drop: () => {
      pending = false;
    },
  });
}

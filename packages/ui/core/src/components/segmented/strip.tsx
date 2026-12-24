/** @jsxImportSource @molstar/ui/dom */

/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

import { derive, isState, type ReadonlyState, State } from '@molstar/core/reactive';
import { getScope, type MaybeReactive, toStream, uniqueId } from '../../dom/index.js';
import { held } from '../../state.js';
import { Caption } from '../caption/caption.js';
import { evenColumns } from '../choices/even-columns.js';
import { radioGroup } from '../choices/radio-group.js';
import { Icon, type IconName } from '../icon/icon.js';
import { classes } from './_generated/segmented.module.css.js';

export interface SegmentedOption<T> {
  value: T;
  /** Its name: the segment's text, or with `iconOnly` its accessible name and tooltip; the heading shows it. */
  label: string;
  icon?: IconName;
  /** Not available now: greyed, not picked, skipped by the arrows; a string says why (its tooltip). */
  disabled?: boolean | string;
}

export interface SegmentedProps<T> {
  options: readonly SegmentedOption<T>[];
  /**
   * The option in effect. A `State` is set when a segment is picked; a plain value is where the picker starts (it
   * keeps the pick itself); a read-only state or a stream is followed (`onChange` updates its source).
   */
  value: State<T> | MaybeReactive<T | undefined>;
  /** Told the picked value (after a `State` or a plain value took it). */
  onChange?(value: T): void;
  /**
   * What is picked: a caption over the segments (`Caption`: the name muted, the chosen option's name strong after it);
   * the group's accessible name.
   */
  label?: string;
  /**
   * The caption's value when the options do not name it: a value the strip has no shortcut for (the strip's options are
   * the common ones of a longer list). Default: the picked option's label, empty when none is picked.
   */
  valueLabel?: MaybeReactive<string | undefined>;
  /** Only the icons: each option's label is its accessible name and its tooltip. */
  iconOnly?: boolean;
  /**
   * `md` (default): segments a row high (24px) in a well a header high (32px), 16px icons (an icon names an object, a
   * drawing type); `sm`: segments a control high (20px) in a well a row high, 12px icons, for a form row; `lg`:
   * segments a header high (32px) in a well a surface pad around them (40px), 20px icons, for a strip of primary
   * choices (styles §4.1).
   */
  size?: 'md' | 'sm' | 'lg';
  /** The group's accessible name when it has no `label`. */
  'aria-label'?: string;
  /**
   * On a raised bar (a tool's chip, a toolbar's block): no well of its own, its segments the bar's buttons, the chosen
   * one drawn as a tool that is on (styles §5). Their height: `--msui-segmented-bare-height`, the bar's.
   */
  bare?: boolean;
  class?: string;
}

/** What a strip gives its fallback (`SegmentedStripProps.fallback`). */
export interface StripParts<T> {
  root: HTMLElement;
  well: HTMLElement;
  buttons: HTMLButtonElement[];
  options: readonly SegmentedOption<T>[];
  value: ReadonlyState<T | undefined>;
  pick(i: number): void;
  scope: ReturnType<typeof getScope>;
  size?: 'md' | 'sm' | 'lg';
  label?: string;
  ariaLabel?: string;
}

export interface SegmentedStripProps<T> extends SegmentedProps<T> {
  /** What the strip becomes in a narrow container: given its parts, returns what runs after each measure of its columns. */
  fallback?(parts: StripParts<T>): (well: HTMLElement) => void;
}

/**
 * A segmented picker: one option of a few (a drawing's type: outline, dots & lines, filled, smooth), as a
 * row of equal segments in a quiet well (`--msui-surface-sunken`), the chosen one raised in it (a raised segment with a
 * hairline, its icon and text in the accent); with `label`, a caption over it (`Caption`), the label muted, then
 * the chosen option's name strong. Segments are an even grid (styles §5, strips that wrap): one width, the widest
 * content's (a label is never cut, styles §2), one line sharing the strip's width, never wrapped. A single-select WAI-ARIA radio group
 * (`radioGroup`: one tab stop, the arrows, Home and End move and pick), so a change rewrites the two segments it
 * concerns. Narrower than its line of segments (a container below their width) the strip is a `Select` of the same
 * options, named by the same label, the pick kept; the focus follows it (a segment's to the select's button, and back).
 * With no `fallback` the strip never turns into a select (a strip of content width, a chip's, needs none). Use it where the options are few and seen at once, their icons the way they are told apart; `Choices` for a
 * form's row of labelled choices or of actions.
 */
export function SegmentedStrip<T>(props: SegmentedStripProps<T>) {
  const { options, iconOnly } = props;
  // A writable state or a plain value takes the pick here; a read-only source is the caller's to update.
  const own =
    props.value instanceof State
      ? (props.value as State<T | undefined>)
      : !isState(props.value) && !toStream(props.value)
        ? new State(props.value as T | undefined)
        : undefined;
  const value = own ?? held<T | undefined>(props.value as MaybeReactive<T | undefined>, undefined);
  const labelId = props.label ? uniqueId('msui-segmented') : undefined;
  const buttons: HTMLButtonElement[] = [];
  // The scope the strip is rendered in: the select it falls back to is made later, by a resize, and lives in it.
  const scope = getScope();

  const pick = (i: number) => {
    const o = options[i];
    if (!o || o.disabled) return;
    own?.set(o.value);
    props.onChange?.(o.value);
  };

  const segment = (o: SegmentedOption<T>, i: number) => {
    const reason = typeof o.disabled === 'string' ? o.disabled : undefined;
    const el = (
      <button
        type="button"
        role="radio"
        class={classes.segment}
        aria-label={iconOnly ? o.label : undefined}
        aria-disabled={o.disabled ? 'true' : undefined}
        data-tip={reason ?? (iconOnly ? o.label : undefined)}
        onClick={() => pick(i)}
      >
        {/* Its content at its own width: what the well measures for its columns (`evenColumns`). */}
        <span class={classes.content}>
          {o.icon ? <Icon name={o.icon} /> : null}
          {iconOnly ? null : o.label}
        </span>
      </button>
    ) as HTMLButtonElement;
    buttons.push(el);
    return el;
  };

  // What the fallback does after each measure of the columns (set once the strip is built).
  let measured: ((well: HTMLElement) => void) | undefined;

  const well = (
    <div
      ref={(el: HTMLElement) => evenColumns(el, buttons, '--msui-segmented-min', (w) => measured?.(w))}
      class={classes.well}
      role="radiogroup"
      aria-labelledby={labelId}
      aria-label={labelId ? undefined : props['aria-label']}
      data-icons={iconOnly ? '' : undefined}
      onKeyDown={(e: KeyboardEvent) => onKey(e)}
    >
      {options.map(segment)}
    </div>
  );

  const onKey = radioGroup({
    keys: options.map((o) => o.value),
    buttons,
    disabled: (i) => !!options[i].disabled,
    active: value,
    pick,
  });

  const root = (
    <div
      class={props.class ? `${classes.segmented} ${props.class}` : classes.segmented}
      data-size={props.size ?? 'md'}
      data-strip=""
      data-bare={props.bare ? '' : undefined}
      data-labelled={props.label ? '' : undefined}
    >
      {props.label ? (
        <Caption
          label={props.label}
          id={labelId}
          value={
            props.valueLabel !== undefined
              ? props.valueLabel
              : derive(value, (v) => options.find((o) => Object.is(o.value, v))?.label ?? '')
          }
        />
      ) : null}
      {well}
    </div>
  ) as HTMLElement;
  measured = props.fallback?.({
    root,
    well: well as HTMLElement,
    buttons,
    options,
    value,
    pick,
    scope,
    size: props.size,
    label: props.label,
    ariaLabel: props['aria-label'],
  });
  return root;
}

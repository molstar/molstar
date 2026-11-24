/** @jsxImportSource @molstar/ui/dom */

/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

import { derive, isState, State } from '@molstar/core/reactive';
import { type MaybeReactive, toStream, uniqueId } from '../../dom/index.js';
import { held } from '../../state.js';
import { Caption } from '../caption/caption.js';
import { radioGroup } from '../choices/radio-group.js';
import { classes } from './_generated/swatches.module.css.js';

export interface SwatchOption<T> {
  value: T;
  /** Its name: the tile's accessible name and tooltip; the caption shows it. */
  label: string;
  /**
   * What the tile is painted with (data colors, kept in every theme): one color is a flat tile, several a gradient
   * across it in their order.
   */
  colors: readonly string[];
  /** A single color the person picks (a uniform theme): a dot on the tile says it is a color to set, not a scheme. */
  dot?: boolean;
  /** Not available now: greyed, skipped by the arrows; a string says why (its tooltip). */
  disabled?: boolean | string;
}

export interface SwatchesProps<T> {
  options: readonly SwatchOption<T>[];
  /**
   * The option in effect. A `State` is set when a tile is picked; a plain value is where the strip starts (it keeps
   * the pick itself); a read-only state or a stream is followed (`onChange` updates its source).
   */
  value: State<T> | MaybeReactive<T | undefined>;
  /** Told the picked value (after a `State` or a plain value took it). */
  onChange?(value: T): void;
  /** A caption over the tiles (`Caption`: the name muted, the picked option's name strong); the group's name. */
  label?: string;
  /** The caption's value when the options do not name it (a value without a shortcut); default the picked label. */
  valueLabel?: MaybeReactive<string | undefined>;
  /** The group's accessible name when it has no `label`. */
  'aria-label'?: string;
  class?: string;
}

/** A tile's paint: a flat color, or a gradient across it; a dot over it for a single color to set. */
export function swatchPaint(o: Pick<SwatchOption<unknown>, 'colors' | 'dot'>): string {
  const base = o.colors.length > 1 ? `linear-gradient(90deg, ${o.colors.join(', ')})` : (o.colors[0] ?? 'transparent');
  return o.dot ? `radial-gradient(circle, var(--msui-surface) 0 3px, transparent 3.5px), ${base}` : base;
}

/**
 * A strip of painted choices (a color theme, a palette): tiles 32 × 24 in the controls' shape (`--msui-radius-md`, the
 * root's corner shape), two units apart in both directions, wrapping by whole tiles; the picked one ringed by
 * `--msui-picked-ring`, concentric, so a ring keeps a unit clear of its neighbours (styles §6, picked). The strip pads a
 * unit above and below, so it is a header high (32) and a ring never touches the rows around it. With `label`, a
 * caption over it names the picked value in words. A single-select WAI-ARIA radio group (`radioGroup`: one tab stop,
 * the arrows, Home and End move and pick); each tile's name is its tooltip. Use it for the common choices of a longer
 * list (a select in the form keeps every choice).
 */
export function Swatches<T>(props: SwatchesProps<T>) {
  const { options } = props;
  const own =
    props.value instanceof State
      ? (props.value as State<T | undefined>)
      : !isState(props.value) && !toStream(props.value)
        ? new State(props.value as T | undefined)
        : undefined;
  const value = own ?? held<T | undefined>(props.value as MaybeReactive<T | undefined>, undefined);
  const labelId = props.label ? uniqueId('msui-swatches') : undefined;
  const buttons: HTMLButtonElement[] = [];

  const pick = (i: number) => {
    const o = options[i];
    if (!o || o.disabled) return;
    own?.set(o.value);
    props.onChange?.(o.value);
  };

  const tiles = options.map((o, i) => {
    const reason = typeof o.disabled === 'string' ? o.disabled : undefined;
    const el = (
      <button
        type="button"
        role="radio"
        class={classes.tile}
        aria-label={o.label}
        aria-disabled={o.disabled ? 'true' : undefined}
        data-tip={reason ? `${o.label}: ${reason}` : o.label}
        style={{ background: swatchPaint(o) }}
        onClick={() => pick(i)}
      />
    ) as HTMLButtonElement;
    buttons.push(el);
    return el;
  });

  const onKey = radioGroup({
    keys: options.map((o) => o.value),
    buttons,
    disabled: (i) => !!options[i].disabled,
    active: value,
    pick,
  });

  return (
    <div class={props.class ? `${classes.swatches} ${props.class}` : classes.swatches}>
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
      <div
        class={classes.strip}
        role="radiogroup"
        aria-labelledby={labelId}
        aria-label={labelId ? undefined : props['aria-label']}
        onKeyDown={(e: KeyboardEvent) => onKey(e)}
      >
        {tiles}
      </div>
    </div>
  );
}

/** @jsxImportSource @molstar/ui/dom */

/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

import { derive, isState, State } from '@molstar/core/reactive';
import { type MaybeReactive, observeResize, Show, setStyle, toStream, uniqueId } from '../../dom/index.js';
import { held } from '../../state.js';
import { Caption } from '../caption/caption.js';
import { radioGroup } from '../choices/radio-group.js';
import { ColorPicker, colorToHex } from '../color/color-picker.js';
import { type DraggedFieldProps, SeveralText } from '../field/slider.js';
import { Popover } from '../popover/popover.js';
import { classes } from './_generated/swatches.module.css.js';

export interface SwatchOption<T> {
  value: T;
  /** Its name: the tile's accessible name and tooltip; the caption shows it. */
  label: string;
  /**
   * What the tile is painted with (data colors, kept in every theme): one color is a flat tile, several a gradient
   * across it in their order, or bands with `bands`.
   */
  colors: readonly string[];
  /**
   * The colors are a theme's categories (its kinds, its groups): side by side as bands of equal width, not blended.
   * Why: a gradient between categories reads as a scale (a theme's four kinds read as a rainbow).
   */
  bands?: boolean;
  /**
   * A single color the person picks (a uniform theme): a dot on the tile says it is a color to set, not a scheme. With
   * the strip's `color`, the tile is painted with that color and a press opens its picker.
   */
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
  /**
   * The strip stands for several values that differ (field §4): no tile is picked, the caption says so; the first pick is
   * for all of them.
   */
  several?: MaybeReactive<boolean | undefined>;
  /** What is said of several values; default "Several values". */
  severalText?: string;
  /** The group's accessible name when it has no `label`. */
  'aria-label'?: string;
  /**
   * The color of the `dot` option (a single color the person sets: Uniform), adjusted in place: its tile is painted
   * with it; the first press on it picks the option, a press on it picked (a click, Enter or Space) opens
   * `ColorPicker` in a `Popover` from the tile, over the panel's column; Escape closes it and the focus goes back to
   * the tile. Why: picking Uniform is a choice of theme like any tile's; its color is the next step (the author's).
   */
  color?: SwatchColor;
  class?: string;
}

/** (A drag across the picker is one edit of its `gesture`, field §3.) */
export interface SwatchColor extends Omit<DraggedFieldProps, 'unit'> {
  /** The color in effect (`0xRRGGBB`). */
  value: MaybeReactive<number>;
  /** Told the color picked in the picker. */
  onChange(color: number): void;
  /**
   * The column the picker covers, read when it opens (`Popover`'s `column`: `null` for none); default the panel the
   * strip is in (its `.msui-surface`).
   */
  column?(): HTMLElement | null | undefined;
}

/** A tile's paint: a flat color, a gradient across it or bands; a dot over it for a single color to set. */
export function swatchPaint(o: Pick<SwatchOption<unknown>, 'colors' | 'dot' | 'bands'>): string {
  const n = o.colors.length;
  const stops = o.bands
    ? o.colors.map((c, i) => `${c} ${pc((i * 100) / n)} ${pc(((i + 1) * 100) / n)}`)
    : (o.colors as string[]);
  const base = n > 1 ? `linear-gradient(90deg, ${stops.join(', ')})` : (o.colors[0] ?? 'transparent');
  return o.dot ? `radial-gradient(circle, var(--msui-surface) 0 3px, transparent 3.5px), ${base}` : base;
}

const pc = (v: number) => `${Math.round(v * 100) / 100}%`;

/**
 * The strip's columns (styles §6, picked tiles): every tile on one line while they fit at their least width (`least`, a
 * row high: square), else lines of as even a count as can be (nine at seven a line: five and four, never seven and
 * two), on the same columns. `width` 0 (not laid out): one line.
 */
export function swatchColumns(count: number, width: number, least: number, gap: number): number {
  if (count <= 1 || !(width > 0) || !(least > 0)) return Math.max(count, 1);
  const perLine = Math.max(1, Math.floor((width + gap) / (least + gap)));
  if (count <= perLine) return count;
  return Math.ceil(count / Math.ceil(count / perLine));
}

/**
 * A strip of painted choices (a color theme, a palette): tiles 32 × 24 in the controls' shape (`--msui-radius-md`, the
 * root's corner shape), two units apart in both directions, one line while they fit narrowed to square, else even lines
 * on one set of columns (`swatchColumns`); the picked one ringed by
 * `--msui-picked-ring`, concentric, so a ring keeps a unit clear of its neighbours (styles §6, picked). The strip pads a
 * unit above and below, so it is a header high (32) and a ring never touches the rows around it. With `label`, a
 * caption over it names the picked value in words. A single-select WAI-ARIA radio group (`radioGroup`: one tab stop,
 * the arrows, Home and End move and pick); each tile's name is its tooltip. Use it for the common choices of a longer
 * list (a select in the form keeps every choice). With `color`, the `dot` option's tile, picked, opens its color
 * picker on a press (`aria-haspopup="dialog"`), so a single color is set where it is picked (styles §6).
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
  const several = held(props.several, false);
  const picked = derive([value, several], (v, no) => (no ? undefined : v));
  const words = props.severalText ?? SeveralText;
  const valueLabel =
    props.valueLabel !== undefined
      ? held(props.valueLabel, undefined)
      : derive(value, (v) => options.find((o) => Object.is(o.value, v))?.label ?? '');
  const labelId = props.label ? uniqueId('msui-swatches') : undefined;
  const buttons: HTMLButtonElement[] = [];
  const color = props.color;
  // The dot tile whose picker is open (its index).
  const picking = new State<number | undefined>(undefined);

  const pick = (i: number) => {
    const o = options[i];
    if (!o || o.disabled) return;
    own?.set(o.value);
    props.onChange?.(o.value);
  };

  const tiles = options.map((o, i) => {
    const reason = typeof o.disabled === 'string' ? o.disabled : undefined;
    const sets = !!(o.dot && color);
    const el = (
      <button
        type="button"
        role="radio"
        class={classes.tile}
        aria-label={o.label}
        aria-disabled={o.disabled ? 'true' : undefined}
        aria-haspopup={sets ? 'dialog' : undefined}
        aria-expanded={sets ? derive(picking, (p) => String(p === i)) : undefined}
        data-tip={reason ? `${o.label}: ${reason}` : o.label}
        style={
          sets
            ? derive(
                [held(color!.value, 0), held(color!.several, false)],
                (c, no) =>
                  `background: ${swatchPaint({ colors: [no ? 'var(--msui-control-active)' : colorToHex(c)], dot: true })};`,
              )
            : { background: swatchPaint(o) }
        }
        onClick={() => {
          // the dot tile: the first press picks it; a press on it picked opens its picker (or closes it)
          const was = Object.is(picked.value, o.value);
          pick(i);
          if (sets && !o.disabled && was) picking.set(picking.value === i ? undefined : i);
        }}
      />
    ) as HTMLButtonElement;
    buttons.push(el);
    return el;
  });

  const onKey = radioGroup({
    keys: options.map((o) => o.value),
    buttons,
    disabled: (i) => !!options[i].disabled,
    active: picked,
    pick,
  });

  return (
    <div class={props.class ? `${classes.swatches} ${props.class}` : classes.swatches} data-strip="">
      {props.label ? (
        <Caption label={props.label} id={labelId} value={derive([valueLabel, several], (v, no) => (no ? words : v))} />
      ) : null}
      <div
        ref={(el: HTMLElement) => {
          // the columns by the strip's width, at each resize (`swatchColumns`)
          const measure = () => {
            const tile = buttons[0];
            const least = tile ? tile.getBoundingClientRect().height : 0;
            const gap = Number.parseFloat(getComputedStyle(el).columnGap) || 0;
            setStyle(el, '--msui-swatches-columns', String(swatchColumns(buttons.length, el.clientWidth, least, gap)));
          };
          observeResize(el, measure);
        }}
        class={classes.strip}
        style={{ '--msui-swatches-columns': String(Math.max(options.length, 1)) }}
        role="radiogroup"
        aria-labelledby={labelId}
        aria-label={labelId ? undefined : props['aria-label']}
        aria-description={derive(several, (no) => (no ? words : undefined))}
        onKeyDown={(e: KeyboardEvent) => onKey(e)}
      >
        {tiles}
      </div>
      {color ? (
        <Show when={derive(picking, (p) => (p === undefined ? undefined : buttons[p]))}>
          {(anchor) => (
            <Popover
              anchor={anchor}
              align="start"
              column={color.column?.()}
              title={options.find((o) => o.dot)?.label}
              onClose={(refocus) => {
                picking.set(undefined);
                if (refocus) anchor.focus();
              }}
            >
              <div class={`msui-block ${classes.picker}`}>
                <ColorPicker
                  value={color.value}
                  onChange={(c) => color.onChange(c)}
                  gesture={color.gesture}
                  several={color.several}
                  severalText={color.severalText}
                />
              </div>
            </Popover>
          )}
        </Show>
      ) : null}
    </div>
  );
}

export interface ColorTileProps {
  /** Its paint (data colors, kept in every theme): one color flat, several a gradient across it. */
  colors: MaybeReactive<readonly string[]>;
  /** What the color is of ("Isosurface color"): its accessible name and its tooltip. */
  label: MaybeReactive<string>;
  /** Pressed: open what sets the color (a `ColorPicker` in a `Popover`). Without it the tile is a mark, not a button. */
  onClick?(e: MouseEvent): void;
  /** Its popover is open (`aria-expanded`). */
  expanded?: MaybeReactive<boolean>;
  class?: string;
}

/**
 * One color on its own, where an icon would sit (a level's color in its row's slot, a group's color trailing its
 * check): a tile of the small icon size (`--msui-icon-sm`) in a box the size an icon takes there (`--msui-icon-size`:
 * a row's slot, 16), else a control's square, as an xs icon button's icon (styles §4.1), so it fills a row's slot and
 * ends on the trailing column when it trails; the inline marks' radius (styles §6) and the tiles' faint edge, so a
 * color near the surface's still shows. With `onClick` a button that opens what sets the color
 * (`aria-haspopup="dialog"`), shown whether or not the row is hovered (it says the row's state, styles §8.5); without,
 * a mark. Why: a color in a row was drawn by hand in each view, its size, radius and edge each its own.
 */
export function ColorTile(props: ColorTileProps) {
  const paint = derive(
    held(props.colors, [] as readonly string[]),
    (c) => `--msui-tile-paint: ${swatchPaint({ colors: c })};`,
  );
  const label = held(props.label, '');
  const cls = props.class ? `${classes.colorTile} ${props.class}` : classes.colorTile;
  if (!props.onClick) return <span class={cls} role="img" aria-label={label} data-tip={label} style={paint} />;
  return (
    <button
      type="button"
      class={cls}
      aria-label={label}
      data-tip={label}
      aria-haspopup="dialog"
      data-row-state=""
      aria-expanded={props.expanded === undefined ? undefined : derive(held(props.expanded, false), String)}
      style={paint}
      onClick={(e) => props.onClick?.(e)}
    />
  );
}

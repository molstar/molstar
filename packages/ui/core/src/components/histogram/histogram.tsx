/** @jsxImportSource @molstar/ui/dom */

/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

import { derive, type ReadonlyState, type State } from '@molstar/core/reactive';
import { clamp } from '@molstar/core/math/interpolate';
import { type Child, drag, effect, frameState, type MaybeReactive, setAttr, watch } from '../../dom/index.js';
import { held, state } from '../../state.js';
import { classes } from './_generated/histogram.module.css.js';

// What the controls over a map's values share (a level's, the transfer function's): the values' statistics and
// histogram as data, the plot's value ↔ x mapping, the units values are written in (the caller's) and their switch, the
// plot's well with the histogram and the mean, and the axis' ends under it.

/** The values' statistics: the axis spans them, a caller's unit may count from them. */
export interface ValueStats {
  readonly min: number;
  readonly max: number;
  readonly mean: number;
  /** The standard deviation (0: none). */
  readonly sigma: number;
}

/** The same statistics: each number alike (a copy is the same). */
export function sameStats(a: ValueStats | undefined, b: ValueStats | undefined): boolean {
  if (a === b) return true;
  if (!a || !b) return false;
  return a.min === b.min && a.max === b.max && a.mean === b.mean && a.sigma === b.sigma;
}

/**
 * The statistics a control is drawn for, moving only when they differ (`sameStats`): a caller that hands a copy of the
 * same ones (a map read again after each step of a drag) never redraws the control under the pointer, so the drag goes
 * on. Within the current scope (a stream is held with it).
 */
export function statsState(stats: MaybeReactive<ValueStats | undefined>): ReadonlyState<ValueStats | undefined> {
  return derive(held<ValueStats | undefined>(stats, undefined), (s) => s, sameStats);
}

/** Counts per bin over [min, max], equal bins. Its range need not be the axis': the bins are placed by value. */
export interface Histogram {
  readonly min: number;
  readonly max: number;
  readonly counts: ArrayLike<number>;
}

/** A unit values are written in, the caller's: how one reads, and its place on the switch. */
export interface ValueUnit<Id extends string = string> {
  readonly id: Id;
  /** On the switch, short ("abs"). */
  readonly label: string;
  /** Its tooltip and accessible name ("Absolute values"). */
  readonly title: string;
  /** A value with its unit. */
  text(value: number, stats: ValueStats): string;
  /** A value in the unit as the plain number ARIA wants (an ASCII minus; the typographic one is for text). */
  number(value: number, stats: ValueStats): number;
}

/** A number as text, its minus the typographic one. */
export const numberText = (s: string): string => s.replace('-', '−');

/** The values as they are, three significant digits ("0.0734"): the unit of a control given none. */
export const AbsoluteUnit: ValueUnit<'absolute'> = {
  id: 'absolute',
  label: 'abs',
  title: 'Absolute values',
  text: (v) => numberText(String(Number(v.toPrecision(3)))),
  number: (v) => Number(v.toPrecision(3)),
};

/** The units a control takes: the caller's, and which one shows. */
export interface ValueUnitProps<Id extends string = string> {
  /** What values can be written in (default the values' own, `AbsoluteUnit`); several: a switch in the header. */
  units?: readonly ValueUnit<Id>[];
  /** The unit shown, by id: shared between controls when given; else the control's own, the first. */
  unit?: State<Id>;
}

/** A control's units: all of them, the id of the one shown (the caller's state or its own) and that unit. */
export function valueUnits<Id extends string>(
  props: ValueUnitProps<Id>,
): {
  units: readonly ValueUnit<Id>[];
  id: State<Id>;
  unit: ReadonlyState<ValueUnit<Id>>;
} {
  // none given: the one id is this unit's
  const units = props.units?.length ? props.units : [AbsoluteUnit as ValueUnit as ValueUnit<Id>];
  const id = props.unit ?? state<Id>(units[0].id);
  return { units, id, unit: derive(id, (i) => units.find((u) => u.id === i) ?? units[0]) };
}

/** The plot's axis: values in [min, max] to x in [0, 1] and back. */
export interface ValueAxis {
  readonly min: number;
  readonly max: number;
  /** max − min (1 for an empty range, so nothing divides by zero). */
  readonly span: number;
  /** A value's place, 0 to 1 (clamped). */
  at(value: number): number;
  /** The value at a place (0 to 1, clamped). */
  valueAt(x: number): number;
  /** A value kept in [min, max]. */
  clamp(value: number): number;
}

export function valueAxis(stats: ValueStats): ValueAxis {
  const { min, max } = stats;
  const span = max - min || 1;
  return {
    min,
    max,
    span,
    at: (v) => clamp((v - min) / span, 0, 1),
    valueAt: (x) => min + span * clamp(x, 0, 1),
    clamp: (v) => clamp(v, min, max),
  };
}

/**
 * The histogram as a filled step path in a 1 × 1 box over the axis (each bin placed by its values, the parts outside
 * the axis cut off); log counts, as a map's tails are thin.
 */
export function histogramPath(h: Histogram | undefined, axis: ValueAxis): string {
  if (!h || !h.counts.length) return '';
  const n = h.counts.length;
  let top = 0;
  for (let i = 0; i < n; i++) top = Math.max(top, h.counts[i]);
  const scale = top > 0 ? 1 / Math.log1p(top) : 0;
  const width = (h.max - h.min) / n;
  const parts = [`M${axis.at(h.min).toFixed(4)} 1`];
  for (let i = 0; i < n; i++) {
    const y = (1 - Math.log1p(h.counts[i]) * scale).toFixed(4);
    const x0 = axis.at(h.min + i * width).toFixed(4);
    const x1 = axis.at(h.min + (i + 1) * width).toFixed(4);
    parts.push(`L${x0} ${y}L${x1} ${y}`);
  }
  parts.push(`L${axis.at(h.max).toFixed(4)} 1Z`);
  return parts.join('');
}

/**
 * The units as a radio group of xs controls (20px), the one in use pressed (WAI-ARIA radio group: one Tab stop, the
 * arrows pick the next); nothing for one unit.
 */
export function UnitSwitch<Id extends string>(props: { units: readonly ValueUnit<Id>[]; unit: State<Id> }) {
  const { units, unit } = props;
  if (units.length < 2) return null;
  const buttons = units.map(
    (u) =>
      (
        <button
          type="button"
          role="radio"
          class={classes.unit}
          aria-label={u.title}
          data-tip={u.title}
          onClick={() => unit.set(u.id)}
        >
          {u.label}
        </button>
      ) as HTMLButtonElement,
  );
  /** The shown unit's place; an id of none of them shows the first, as the values are written. */
  const shown = () =>
    Math.max(
      0,
      units.findIndex((u) => u.id === unit.value),
    );
  watch([unit], () => {
    const at = shown();
    buttons.forEach((b, i) => {
      setAttr(b, 'aria-checked', String(i === at));
      b.tabIndex = i === at ? 0 : -1;
    });
  });
  const onKey = (e: KeyboardEvent) => {
    const n = units.length;
    const next = e.key === 'ArrowRight' || e.key === 'ArrowDown';
    const prev = e.key === 'ArrowLeft' || e.key === 'ArrowUp';
    if (!next && !prev && e.key !== 'Home' && e.key !== 'End') return;
    e.preventDefault();
    const i = e.key === 'Home' ? 0 : e.key === 'End' ? n - 1 : (shown() + (next ? 1 : n - 1)) % n;
    unit.set(units[i].id);
    buttons[i].focus();
  };
  return (
    <span class={classes.units} role="radiogroup" aria-label="Unit" onKeyDown={onKey}>
      {buttons}
    </span>
  );
}

/** A control's header: its title on the inset, its tools at the plot's right edge. */
export function PlotHeader(props: { title: Child; children?: Child }) {
  return (
    <div class={classes.head}>
      <span class={classes.title}>{props.title}</span>
      <span class={classes.tools}>{props.children}</span>
    </div>
  );
}

/**
 * The values' well: the histogram (a muted area) and the mean (a dashed line), then `children` over them (each placed
 * absolutely over the plot). `height` in px (on the 4px grid; default 48).
 */
export function HistogramPlot(props: {
  stats: ValueStats;
  axis: ValueAxis;
  histogram: ReadonlyState<Histogram | undefined>;
  height?: number;
  class?: string;
  /** The plot's element (a drag is attached to it). */
  ref?: (el: HTMLElement) => void;
  'data-tip'?: string;
  children?: Child;
}) {
  const { axis } = props;
  return (
    <div
      class={props.class ? `${classes.plot} ${props.class}` : classes.plot}
      style={props.height ? { '--msui-plot-height': `${props.height}px` } : undefined}
      data-tip={props['data-tip']}
      ref={props.ref}
    >
      <svg class={classes.layer} viewBox="0 0 1 1" preserveAspectRatio="none" aria-hidden="true">
        <path class={classes.bars} d={derive(props.histogram, (h) => histogramPath(h, axis))} />
      </svg>
      <span
        class={classes.mean}
        style={{ transform: `translateX(${axis.at(props.stats.mean) * 100}%)` }}
        aria-hidden="true"
      />
      {props.children}
    </div>
  );
}

/** The axis' ends under the plot, in the unit. */
export function AxisLabels(props: { stats: ValueStats; unit: ReadonlyState<ValueUnit> }) {
  const { stats, unit } = props;
  return (
    <div class={classes.axis} aria-hidden="true">
      <span>{derive(unit, (u) => u.text(stats.min, stats))}</span>
      <span>{derive(unit, (u) => u.text(stats.max, stats))}</span>
    </div>
  );
}

/** The control's root class (it pads the rest of the inset in a surface, styles §5). */
export const controlClass: string = classes.control;

/** A place on the plot: x from its left, y from its bottom, as fractions (not clamped: past an edge reads past 0 or 1). */
export interface PlotPoint {
  readonly x: number;
  readonly y: number;
}

/**
 * A drag on a plot (the plots' shared gesture): `start` picks what a press drags (its key; undefined: none),
 * `move` takes each place, once a frame (the moves a frame state, dom §3) and where it is let go (and the press's own,
 * with `snap`: the dragged thing jumps to the pointer), `end` its release (a step: `onCommit`), `cancel` a pointercancel
 * (nothing kept; `end` when not given; a scope paused or gone ends with `end`). The plot's box is read at each step, not once at the press: a panel that
 * scrolls under a drag does not shift the values (one read a frame).
 */
export function plotGesture<K>(
  plot: HTMLElement,
  handlers: {
    start(e: PointerEvent, at: PlotPoint): K | undefined;
    move(key: K, at: PlotPoint): void;
    end(): void;
    /** A gesture the system ended (a pointercancel): nothing kept; without it, `end`. */
    cancel?(): void;
  },
  options: { snap?: boolean } = {},
): void {
  let px = 0;
  let py = 0;
  let key: K | undefined;
  let moves = 0;
  const moved = frameState(0);
  const at = (): PlotPoint => {
    const r = plot.getBoundingClientRect();
    return { x: (px - r.left) / (r.width || 1), y: 1 - (py - r.top) / (r.height || 1) };
  };
  effect(moved, () => {
    if (key !== undefined) handlers.move(key, at());
  });
  drag(plot, {
    start: (e) => {
      if (e.button !== 0) return undefined;
      px = e.clientX;
      py = e.clientY;
      const k = handlers.start(e, at());
      if (k === undefined) return undefined;
      e.preventDefault();
      key = k;
      if (options.snap) handlers.move(k, at());
      return k;
    },
    move: (e) => {
      px = e.clientX;
      py = e.clientY;
      moved.offer(++moves);
    },
    // Let go: where it was let go, now. Ended otherwise (cancelled, the scope paused or gone): no more steps. Either way
    // the gesture is over.
    end: (k, how, e) => {
      if (how === 'up' && e) {
        px = e.clientX;
        py = e.clientY;
        handlers.move(k, at());
      }
      key = undefined;
      // a pointercancel (the system took the pointer): nothing kept; any other end closes the step
      if (how === 'cancel' && e?.type === 'pointercancel' && handlers.cancel) handlers.cancel();
      else handlers.end();
    },
  });
}

/**
 * Keys as one gesture: a key held or pressed again before it is released is one step, ended (`commit`) when the key is
 * up. `stepped()` after a key moved something; `up` is the keyup handler.
 */
export function keySteps(commit: () => void): { stepped(): void; up(): void } {
  let keyed = false;
  return {
    stepped: () => {
      keyed = true;
    },
    up: () => {
      if (!keyed) return;
      keyed = false;
      commit();
    },
  };
}

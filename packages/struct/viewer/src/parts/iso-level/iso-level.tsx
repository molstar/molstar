/** @jsxImportSource @molstar/ui/dom */

/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

import { derive, type ReadonlyState, type State } from '@molstar/core/reactive';
import { For, type MaybeReactive, Show, setAttr, setClass, setStyle, watch } from '@molstar/ui/dom';
import { held } from '@molstar/ui/state';
import { colorToHex } from '@molstar/ui/components/color/color-picker';
import type { FieldGesture } from '@molstar/ui/components/field/field-binding';
import { editDrag, endKey, fieldEdit } from '@molstar/ui/components/field/field-edit';
import {
  AxisLabels,
  controlClass,
  type Histogram,
  HistogramPlot,
  PlotHeader,
  statsState,
  UnitSwitch,
  type ValueStats,
  valueAxis,
  valueUnits,
} from '@molstar/ui/components/histogram/histogram';
import { classes } from './_generated/iso-level.module.css.js';
import { type LevelUnit, LevelUnits } from './units.js';

/** A level: an iso value on the values' axis, in a color. */
export interface IsoLevel {
  /** Its key (stable while it lives: a marker keeps its element). */
  readonly id: string;
  /** Its name, for its slider's accessible name ("<label> iso value"). */
  readonly label: string;
  /** The iso value, in the values' own units. */
  readonly value: number;
  /** Its marker's color; none: the text's. */
  readonly color?: number;
  /** Not shown: its marker and what it encloses faded. */
  readonly hidden?: boolean;
}

export interface IsoLevelProps {
  /** The header's title (default "Levels"); also names the section. */
  title?: string;
  /**
   * The values' statistics: the axis spans [min, max]; σ is counted from the mean. A state or a stream when they change
   * (another map): the control is drawn again for them, and only for other numbers (`statsState`: a copy of the same
   * ones, a map read again mid-drag, keeps the control and its drag).
   */
  stats: MaybeReactive<ValueStats>;
  /** Counts of the values; none (yet): an empty well. */
  histogram?: MaybeReactive<Histogram | undefined>;
  /** The levels, with any change made through `onChange` already in (the control shows what it is given). */
  levels: MaybeReactive<readonly IsoLevel[]>;
  /** The unit values are written in: shared between controls when given; else the control's own (σ). */
  unit?: State<LevelUnit>;
  /** The σ / abs switch in the header (default); off where another control of the same `unit` has it. */
  unitSwitch?: MaybeReactive<boolean>;
  /** A level moved (pointer rate: once a frame while dragged; a key). The value is within [min, max]. */
  onChange(id: string, value: number): void;
  /**
   * The host's edit (field §3): each move comes between its `begin` and its `commit` (a drag let go, a key released: one
   * step) or its `cancel` (Escape, a lost pointer, the control gone), which is the host's to undo. None: a cancel tells
   * `onChange` the value before.
   */
  gesture?: FieldGesture;
}

/** Arrow-key steps in σ (Shift, PageUp/PageDown: the big one); without σ, a hundredth and a tenth of the range. */
const Step = 0.1;
const BigStep = 1;

/**
 * Iso levels over a histogram of the values: a "Levels" header with the σ / abs switch; the histogram in a well, the
 * mean dashed, a marker per level (a line in its color, a handle on top) with what the level encloses tinted (above it;
 * below one under the mean); the axis' ends under it in the unit. Drag anywhere on the plot: the marker under the
 * pointer, else the nearest, follows it, once a frame (`drag`, the moves a frame state). A marker is a slider (WAI-ARIA):
 * the arrows step it by 0.1 σ (Shift: 1 σ), PageUp/PageDown by 1 σ, Home and End to the ends; its value is read in the
 * unit. Model-free: the levels come in as data, a move goes out through `onChange`, a drag or a held key one edit of the host's
 * `gesture` (field §3).
 */
export function IsoLevelControl(props: IsoLevelProps) {
  const stats = statsState(props.stats);
  return <Show when={stats}>{(s) => <IsoLevels {...props} stats={s} />}</Show>;
}

/** The control for one set of statistics. */
function IsoLevels(props: IsoLevelProps & { stats: ValueStats }) {
  const { stats } = props;
  const axis = valueAxis(stats);
  const { units, id: unitId, unit } = valueUnits({ units: LevelUnits, unit: props.unit });
  const levels = held<readonly IsoLevel[]>(props.levels, []);
  const histogram = held<Histogram | undefined>(props.histogram, undefined);
  const title = props.title ?? 'Levels';
  const ids = derive(
    levels,
    (ls) => ls.map((l) => l.id),
    (a, b) => a.length === b.length && a.every((x, i) => x === b[i]),
  );
  /** A level by id, as a state: the last one found (one removed keeps its last until its marker goes). */
  const levelOf = (id: string): ReadonlyState<IsoLevel> => {
    let last = levels.value.find((l) => l.id === id) as IsoLevel;
    return derive(levels, (ls) => (last = ls.find((l) => l.id === id) ?? last));
  };
  // The level a press or a key moves.
  let moving = '';
  const edit = fieldEdit<{ readonly id: string; readonly value: number | undefined }>({
    value: () => ({ id: moving, value: levels.value.find((l) => l.id === moving)?.value }),
    set: (v) => v.value !== undefined && props.onChange(v.id, v.value),
    equals: (a, b) => a.id === b.id && a.value === b.value,
    ...(props.gesture ? { gesture: props.gesture } : {}),
  });

  // Dragging (`editDrag`): the marker under the pointer, else the nearest, follows it, once a frame.
  const plotDrag = (el: HTMLElement) =>
    editDrag<string>(
      el,
      edit,
      {
        start: (e, at) => {
          const hit = (e.target as Element).closest?.<HTMLElement>('[data-level]')?.dataset.level;
          let nearest: IsoLevel | undefined;
          for (const l of levels.value) {
            if (!nearest || Math.abs(axis.at(l.value) - at.x) < Math.abs(axis.at(nearest.value) - at.x)) nearest = l;
          }
          const id = hit ?? nearest?.id;
          if (id === undefined) return undefined;
          for (const m of el.querySelectorAll<HTMLElement>('[data-level]')) {
            if (m.dataset.level === id) m.focus({ preventScroll: true });
          }
          // the marker takes the focus itself
          e.preventDefault();
          moving = id;
          return id;
        },
        move: (id, at) => void edit.change({ id, value: axis.valueAt(at.x) }),
      },
      { snap: true },
    );

  const keyUp = endKey(edit);
  const onKey = (id: string) => (e: KeyboardEvent) => {
    const at = levels.value.find((l) => l.id === id);
    // (a host that answers late: from the last level told)
    const last = edit.value();
    const level = at && last.id === id && last.value !== undefined ? { value: last.value } : at;
    if (!level || e.altKey || e.ctrlKey || e.metaKey) return;
    const small = (e.shiftKey ? BigStep : Step) * (stats.sigma || axis.span / 100);
    const big = BigStep * (stats.sigma || axis.span / 10);
    const to =
      e.key === 'ArrowRight' || e.key === 'ArrowUp'
        ? level.value + small
        : e.key === 'ArrowLeft' || e.key === 'ArrowDown'
          ? level.value - small
          : e.key === 'PageUp'
            ? level.value + big
            : e.key === 'PageDown'
              ? level.value - big
              : e.key === 'Home'
                ? stats.min
                : e.key === 'End'
                  ? stats.max
                  : undefined;
    if (to === undefined) return;
    e.preventDefault();
    if (!edit.by) moving = id;
    edit.begin('key');
    edit.change({ id, value: axis.clamp(to) });
  };

  const marker = (id: string) => {
    const level = levelOf(id);
    const inside = (<span class={classes.inside} aria-hidden="true" />) as HTMLElement;
    const handle = (
      <span
        class={classes.marker}
        data-level={id}
        role="slider"
        tabIndex={0}
        onKeyDown={onKey(id)}
        onKeyUp={keyUp}
        onBlur={() => keyUp()}
      />
    ) as HTMLElement;
    const track = (<span class={classes.track}>{handle}</span>) as HTMLElement;
    // The marker's own properties: one watch for the level and the unit.
    watch([level, unit], () => {
      const l = level.value;
      const u = unit.value;
      const x = axis.at(l.value);
      const color = l.color === undefined ? null : colorToHex(l.color);
      setStyle(track, 'transform', `translateX(${x * 100}%)`);
      // What the surface encloses: above the level, or below one under the mean (a difference map's negative level).
      setStyle(inside, 'transform', `translateX(${l.value >= stats.mean ? x * 100 : x * 100 - 100}%)`);
      setStyle(track, '--msui-level', color);
      setStyle(inside, '--msui-level', color);
      setClass(handle, classes.off, !!l.hidden);
      setClass(inside, classes.off, !!l.hidden);
      setAttr(handle, 'aria-label', `${l.label} iso value`);
      setAttr(handle, 'aria-valuemin', u.number(stats.min, stats));
      setAttr(handle, 'aria-valuemax', u.number(stats.max, stats));
      setAttr(handle, 'aria-valuenow', u.number(l.value, stats));
      setAttr(handle, 'aria-valuetext', u.text(l.value, stats));
    });
    return (
      <>
        {inside}
        {track}
      </>
    );
  };

  return (
    <section class={controlClass} aria-label={title}>
      <PlotHeader title={title}>
        <Show when={held(props.unitSwitch, true)}>{() => <UnitSwitch units={units} unit={unitId} />}</Show>
      </PlotHeader>
      <HistogramPlot
        stats={stats}
        axis={axis}
        histogram={histogram}
        class={classes.plot}
        data-tip="Drag to move a level"
        ref={plotDrag}
      >
        <For each={ids}>{(id) => marker(id)}</For>
      </HistogramPlot>
      <AxisLabels stats={stats} unit={unit} />
    </section>
  );
}

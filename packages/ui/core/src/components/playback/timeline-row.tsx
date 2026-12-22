/** @jsxImportSource @molstar/ui/dom */

/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

// The timeline row (playback §3): a file of its own, so a bundle whose start uses the playback bar alone does not
// carry the row (a bundler places a module whole in the chunk the start reaches).

import { derive, isState, State } from '@molstar/core/reactive';
import type { ReadonlyState } from '@molstar/core/reactive';
import { isRtl } from '../../dom/focus.js';
import {
  type Child,
  effect,
  For,
  observeResize,
  onCleanup,
  requestFrameCallback,
  rovingFocus,
  setStyle,
  Show,
  uniqueId,
  watch,
} from '../../dom/index.js';
import { held } from '../../state.js';
import { Button } from '../button/button.js';
import { fieldEdit, rangeEvents } from '../field/field-edit.js';
import { setValue } from '../field/number-input.js';
import { Icon, type IconName } from '../icon/icon.js';
import { Select } from '../select/select.js';
import { classes } from './_generated/playback.module.css.js';
import type { PlaybackLabels } from './labels.js';
import { Lead, labelsOf, None, PlayButton } from './playback-parts.js';
import {
  clamped,
  type LaneInstant,
  type LaneSpan,
  laneCount,
  laneMarks,
  type TimelineLane,
  type TimelineMark,
  type TimelineModel,
  type PositionFormat,
  formatPosition,
  timelineKind,
  timelinePosition,
  timelineShown,
  timelineValueText,
} from './timeline-model.js';

/** A timeline row's props. */
export interface TimelineRowProps {
  /** What it plays; none (no clock yet): one line, `labels.noClock`, in the row's place, no control that cannot act. */
  model: TimelineModel | undefined | ReadonlyState<TimelineModel | undefined>;
  /**
   * What it plays ("Spin", "Simulation"): the row's name, also shown at its start. Without one the row is named by
   * its kind (`labels.timeline`, `frames`, `durationless`) and shows no name.
   */
  label?: string | ReadonlyState<string>;
  icon?: IconName;
  /** Its leading icon (default shown); off where the host's row already has one in its slot (a tree row). */
  lead?: boolean;
  labels?: Partial<PlaybackLabels>;
  /**
   * How a position is written wherever the row shows or says one (default `formatPosition`: "1.2 s", the frame's
   * number); a state to switch it (the clock the readout shows), the row following it.
   */
  format?: PositionFormat | ReadonlyState<PositionFormat>;
  /** The host's own controls at the row's end, after the speed (a playback mode's menu, a periodic box's). */
  actions?: () => Child;
  /**
   * Times worth going to (timed and counted rows): ticks on the scrubber's track, each a button that seeks to its `at`,
   * its words in the tip; one Tab stop after the scrubber, the arrows between them (playback §3, timeline rows).
   */
  marks?: ReadonlyState<readonly TimelineMark[]> | readonly TimelineMark[];
  /**
   * Lanes under a timed or counted row: rows of spans and instants on the scrubber's edges, grouped as a tree (a group
   * folds to one lane of its lanes' marks and their count), one playhead across them (playback §3, timeline rows).
   */
  lanes?: ReadonlyState<readonly TimelineLane[]> | readonly TimelineLane[];
  /**
   * Whether the lanes show (default shown): a button after the speed shows and hides them (`aria-expanded`); the
   * host's state keeps it (across a session, a saved view), else the row's own.
   */
  lanesShown?: State<boolean>;
  /**
   * `own` (default): the row lays out its parts. `host`: its parts on the host's grid columns, named by their lines:
   * `names` (its icon and name), `track` (the scrubber), `readout` (where it is), `controls` (its buttons and the
   * host's `actions`); the row and its lanes are subgrids across them, so rows and lanes in one grid share the track's
   * edges (playback §3, timeline rows).
   */
  columns?: 'own' | 'host';
  /**
   * On the host's columns, how the controls cell lays out (playback §3, timeline rows): `centred` (default), play at the
   * column's centre, so every row's play is on one line down the grid; `start`, its parts at their widths from the
   * column's start (a host's wide `actions` after play then take their width once, not again before play).
   */
  controls?: 'centred' | 'start';
}

/** A part of the row in one of the host's columns (`columns: 'host'`); in its own layout, the parts as they are. */
type Cell = (name: 'names' | 'track' | 'readout' | 'controls', ...children: Child[]) => Child;

function cellsOf(props: TimelineRowProps): Cell {
  if (props.columns !== 'host') return (_, ...children) => children;
  return (name, ...children) => (
    <span class={classes.cell} data-cell={name}>
      {children}
    </span>
  );
}

/**
 * A timed, counted or durationless model's row (`timelineKind`). Timed and counted: where it is, a scrubber (said as
 * "1.2 s of 4.0 s", "frame 3 of 10"), previous and next frame (counted), play; shown while it has a length (timed) or
 * more than a frame (counted). Durationless: no scrubber (nothing to seek, no end): play, how long or how far it ran
 * (said as "running, 12 s", "paused at step 340"), one step while paused, restart. Any kind: a speed when it has
 * choices. Then the host's `actions`, last: the playback's own controls never move under the pointer.
 */
export function TimelineRow(props: TimelineRowProps) {
  const source = props.model;
  if (!isState(source)) return source ? <Clocked {...props} model={source} /> : <NoClock {...props} />;
  // A clock that comes and goes: the row and the line swap. The focus of a control the swap removes goes to the line
  // (the row's own group, named), never the page (dom §7): whether it was inside is read before the swap writes.
  const id = uniqueId('msui-timeline');
  let inside = false;
  effect(source, () => {
    inside = !!document.activeElement?.closest(`[data-timeline="${id}"]`);
  });
  return (
    <Show
      when={source}
      fallback={() => (
        <NoClock
          {...props}
          timeline={id}
          refocus={() => {
            const take = inside;
            inside = false;
            return take;
          }}
        />
      )}
    >
      {(model) => <Clocked {...props} model={model} timeline={id} />}
    </Show>
  );
}

/** A row over a clock: shown while the model has something to play. */
function Clocked(props: TimelineRowProps & { model: TimelineModel; timeline?: string }) {
  const { model } = props;
  const kind = timelineKind(model);
  const shown =
    kind === 'durationless'
      ? true
      : derive(kind === 'timed' ? model.duration! : model.count!, () => timelineShown(model));
  return (
    <Show when={shown}>
      {() =>
        kind === 'durationless' ? <Durationless {...props} model={model} /> : <Scrubbed {...props} model={model} />
      }
    </Show>
  );
}

/** A row with no clock: its leading icon and one muted line, the row's own height; the row stays a row of its deck. */
function NoClock(props: TimelineRowProps & { timeline?: string; refocus?: () => boolean }) {
  const labels = labelsOf(props.labels);
  const label = held(props.label, labels.timeline);
  const cell = cellsOf(props);
  return (
    <div
      class={classes.bar}
      role="group"
      aria-label={label}
      data-row=""
      data-timeline={props.timeline}
      data-columns={props.columns === 'host' ? 'host' : undefined}
      data-controls={props.columns === 'host' && props.controls === 'start' ? 'start' : undefined}
      tabIndex={-1}
      ref={(el: HTMLElement) => {
        // Where a removed control's focus goes (after it is in the page).
        if (props.refocus?.()) queueMicrotask(() => el.isConnected && el.focus());
      }}
    >
      {cell('names', props.lead === false ? null : <Lead icon={props.icon ?? 'film'} />)}
      <span class={classes.empty}>{labels.noClock}</span>
    </div>
  );
}

function Scrubbed(props: TimelineRowProps & { model: TimelineModel; timeline?: string }) {
  const { model } = props;
  const labels = labelsOf(props.labels);
  const timed = timelineKind(model) === 'timed';
  const at = (timed ? model.time : model.index) ?? new State(0);
  const length = (timed ? model.duration : model.count)!;
  const label = held(props.label, timed ? labels.timeline : labels.frames);
  const format = formatOf(props.format);
  const position = derive([at, length, format], () => timelinePosition(model, labels, format.value));
  const valueText = derive([at, length, format], () => timelineValueText(model, labels, format.value));
  const max = derive(length, (n) => String(timed ? n : Math.max(0, n - 1)));
  const end = derive(length, (n) => (timed ? n : n - 1));
  const fraction = derive([at, end], (a, e) => (e > 0 ? Math.min(a, e) / e : 0));
  const progress = derive(fraction, (f) => `${100 * f}%`);
  // A drag seeks once a frame, and Escape goes back to where it was (field §3).
  // (a model that seeks a file answers late: the knob stays where it was put, a step goes on from the last one)
  const seeking = fieldEdit<number>({
    value: () => at.value,
    set: (v) => model.seek?.(v),
    show: () => show(),
  });
  // One frame back or forth, past the end to the start when periodic.
  const step = (by: number) => {
    const n = length.value;
    if (n < 2) return;
    const i = seeking.value() + by;
    seeking.change(model.periodic ? ((i % n) + n) % n : Math.min(Math.max(i, 0), n - 1));
  };
  const scrubber: HTMLInputElement = (
    <input
      class={classes.scrubber}
      type="range"
      min="0"
      max={max}
      step={timed ? derive(model.step ?? None, (s) => (s && s > 0 ? String(s) : 'any')) : '1'}
      style={{ '--msui-progress': progress }}
      aria-label={timed ? labels.time : labels.frame}
      aria-valuetext={valueText}
      disabled={!model.seek}
      {...rangeEvents(seeking, () => Number(scrubber.value))}
    />
  ) as HTMLInputElement;
  const show = () => setValue(scrubber, String(seeking.value()));
  watch([at, end], show);
  // With marks, the scrubber and its marks over it take its place in the row (the Tab order: the scrubber, the marks).
  const track =
    props.marks === undefined ? (
      scrubber
    ) : (
      <span class={classes.track}>
        {scrubber}
        <Marks
          marks={held(props.marks, [])}
          model={model}
          end={end}
          at={fraction}
          timed={timed}
          labels={labels}
          format={format}
          scrubber={scrubber}
        />
      </span>
    );
  // the lanes and their button (playback §3, timeline rows): shown by default, the host's state when given
  const lanes = props.lanes === undefined ? undefined : held(props.lanes, []);
  const lanesShown = props.lanesShown ?? new State(true);
  const lanesId = uniqueId('msui-lanes');
  const lanesToggle =
    lanes === undefined ? null : (
      <Show when={derive(lanes, (l) => l.length > 0)}>
        {() => (
          <Button
            variant="ghost"
            size="sm"
            icon={<Icon name="chart-gantt" />}
            title={labels.lanes}
            aria-expanded={lanesShown}
            aria-controls={lanesId}
            data-lanes-toggle=""
            onClick={() => lanesShown.set(!lanesShown.value)}
          />
        )}
      </Show>
    );
  const cell = cellsOf(props);
  const bar = (
    <div
      class={classes.bar}
      role="group"
      aria-label={label}
      data-row=""
      data-timeline={props.timeline}
      data-kind={timed ? 'timed' : 'counted'}
      data-columns={props.columns === 'host' ? 'host' : undefined}
      data-controls={props.columns === 'host' && props.controls === 'start' ? 'start' : undefined}
    >
      {cell(
        'names',
        props.lead === false ? null : <Lead icon={props.icon ?? 'film'} />,
        props.label === undefined ? null : (
          <span class={classes.label} data-tip-overflow="">
            {label}
          </span>
        ),
      )}
      {cell(
        'readout',
        <span class={classes.counter} data-tip-overflow="">
          {position}
        </span>,
      )}
      {cell('track', track)}
      {cell(
        'controls',
        <span class={classes.controlsBefore}>
          {timed ? null : (
            <Button
              variant="ghost"
              size="sm"
              icon={<Icon name="chevron-left" />}
              title={labels.previousFrame}
              onClick={() => step(-1)}
            />
          )}
        </span>,
        <PlayButton playing={model.playing} labels={labels} onClick={() => model.togglePlay()} />,
        <span class={classes.controlsAfter}>
          {timed ? null : (
            <Button
              variant="ghost"
              size="sm"
              icon={<Icon name="chevron-right" />}
              title={labels.nextFrame}
              onClick={() => step(1)}
            />
          )}
          <Speed model={model} labels={labels} />
          {lanesToggle}
          {props.actions?.()}
        </span>,
      )}
    </div>
  );
  if (lanes === undefined) return bar;
  return (
    <>
      {bar}
      <Show when={derive([lanes, lanesShown], (l, shown) => l.length > 0 && shown)}>
        {() => (
          <TimelineLanes
            id={lanesId}
            lanes={lanes}
            timeline={props.timeline}
            end={end}
            at={fraction}
            timed={timed}
            labels={labels}
            format={format}
            scrubber={scrubber}
            host={props.columns === 'host'}
          />
        )}
      </Show>
    </>
  );
}

function Durationless(props: TimelineRowProps & { model: TimelineModel; timeline?: string }) {
  const { model } = props;
  const labels = labelsOf(props.labels);
  const label = held(props.label, labels.durationless);
  const sources = [model.playing, model.elapsed ?? None, model.steps ?? None] as const;
  const format = formatOf(props.format);
  const position = derive([...sources, format], () => timelinePosition(model, labels, format.value));
  const valueText = derive([...sources, format], () => timelineValueText(model, labels, format.value));
  const cell = cellsOf(props);
  return (
    <div
      class={classes.bar}
      role="group"
      aria-label={label}
      data-row=""
      data-timeline={props.timeline}
      data-kind="durationless"
      data-columns={props.columns === 'host' ? 'host' : undefined}
      data-controls={props.columns === 'host' && props.controls === 'start' ? 'start' : undefined}
    >
      {cell(
        'names',
        props.lead === false ? null : <Lead icon={props.icon ?? 'film'} />,
        props.label === undefined ? null : (
          <span class={classes.label} data-tip-overflow="">
            {label}
          </span>
        ),
      )}
      {/* Indeterminate progress (no end): its value said as text, not live (it changes every step). */}
      {cell(
        'readout',
        <span
          class={classes.status}
          role="progressbar"
          aria-label={derive(label, labels.status)}
          aria-valuetext={valueText}
          data-playing={model.playing}
          data-tip-overflow=""
        >
          {position}
        </span>,
      )}
      {cell(
        'controls',
        <span class={classes.controlsBefore} />,
        <PlayButton playing={model.playing} labels={labels} onClick={() => model.togglePlay()} />,
        <span class={classes.controlsAfter}>
          {model.stepOnce ? (
            <Button
              variant="ghost"
              size="sm"
              icon={<Icon name="step-forward" />}
              title={derive(model.playing, (p) => (p ? labels.stepOncePlaying : labels.stepOnce))}
              disabled={model.playing}
              onClick={() => model.stepOnce?.()}
            />
          ) : null}
          {model.restart ? (
            <Button
              variant="ghost"
              size="sm"
              icon={<Icon name="rotate-ccw" />}
              title={labels.restart}
              onClick={() => model.restart?.()}
            />
          ) : null}
          <Speed model={model} labels={labels} />
          {props.actions?.()}
        </span>,
      )}
    </div>
  );
}

/** Half the scrubber's knob (its CSS: 10 px), px: a place on the track is from the knob's centre at either end. */
const KnobHalf = 5;
/** How near the knob's centre a mark gives the pointer to the scrubber, px: the knob's half and a mark's half (4). */
const KnobReach = KnobHalf + 4;

/** A position on a row's track: a time as it is, a frame rounded as the model seeks it (`Timeline.seek`). */
function positionOf(timed: boolean, x: number): number {
  return timed ? x : Math.round(x);
}

/** The row's `format` as a state (a function is a value here, never a getter to follow). */
function formatOf(format: TimelineRowProps['format']): ReadonlyState<PositionFormat> {
  return isState(format) ? format : new State(format ?? formatPosition);
}

/** A speed choice, when the model has choices. */
function Speed(props: { model: TimelineModel; labels: PlaybackLabels }) {
  const { model, labels } = props;
  if (!model.speed || !model.speeds?.length || !model.setSpeed) return null;
  return (
    <span class={classes.speed}>
      <Select
        size="sm"
        aria-label={labels.speed}
        title={labels.speed}
        options={model.speeds.map((s) => [String(s), labels.speedValue(s)] as const)}
        value={derive(model.speed, String)}
        onChange={(v) => model.setSpeed?.(Number(v))}
      />
    </span>
  );
}

/**
 * A row's marks on its track (playback §3, timeline rows): a button each at its place, pressed to seek there, its words
 * in the tip; out of the track's range, none. One Tab stop, ← → between them (stopping at the ends), Home and End. A
 * mark removed with the focus gives it to the mark now in its place (else the last), and with none left to the scrubber.
 */
function Marks(props: {
  marks: ReadonlyState<readonly TimelineMark[]>;
  model: TimelineModel;
  /** The track's last position (a timed model's duration, a counted model's last frame). */
  end: ReadonlyState<number>;
  /** Where the knob is, 0 to 1. */
  at: ReadonlyState<number>;
  timed: boolean;
  labels: PlaybackLabels;
  format: ReadonlyState<PositionFormat>;
  scrubber: HTMLElement;
}) {
  const { model, labels, end } = props;
  const pos = (x: number) => positionOf(props.timed, x);
  const shown = derive([props.marks, end], (marks, e) => marks.filter((m) => pos(m.at) >= 0 && pos(m.at) <= e));
  // The knob stays the scrubber's for the pointer: a mark within its reach takes no press (the scrubber gets it; the
  // keyboard still reaches the mark). The track's width from its resizes, never read per frame.
  const width = new State(0);
  observeResize(props.scrubber, () => width.set(props.scrubber.getBoundingClientRect().width));
  let group: HTMLElement | undefined;
  // Read before the list changes (this effect is the list's elder): the focused mark's place, given back after.
  effect(shown, () => {
    const buttons = group ? [...group.querySelectorAll<HTMLElement>('button')] : [];
    const at = buttons.indexOf(document.activeElement as HTMLElement);
    if (at < 0) return;
    queueMicrotask(() => {
      if (!group?.isConnected || group.contains(document.activeElement)) return;
      const left = [...group.querySelectorAll<HTMLElement>('button')];
      (left[Math.min(at, left.length - 1)] ?? props.scrubber).focus();
    });
  });
  const fractionOf = (at: number, e: number) => (e > 0 ? pos(at) / e : 0);
  const place = (at: number) => derive(end, (e) => String(fractionOf(at, e)));
  const underKnob = (at: number) =>
    derive([props.at, end, width], (knob, e, w) =>
      w > 0 && Math.abs(fractionOf(at, e) - knob) * Math.max(0, w - 2 * KnobHalf) < KnobReach ? '' : undefined,
    );
  const said = (at: number, f: PositionFormat) =>
    props.timed ? clamped(f)(at, 'seconds') : clamped(f)(pos(at) + 1, 'frames');
  return (
    <span
      class={classes.marks}
      role="group"
      aria-label={labels.marks}
      ref={(el: HTMLElement) => {
        group = el;
        onCleanup(rovingFocus(el, { items: 'button', axis: 'horizontal', wrap: false }));
      }}
    >
      <For each={shown}>
        {(mark) => (
          <button
            type="button"
            class={classes.mark}
            data-glyph={mark.glyph ?? 'tick'}
            style={{ '--msui-at': place(mark.at) }}
            data-under-knob={underKnob(mark.at)}
            data-tip={mark.label}
            aria-label={derive(props.format, (f) => labels.mark(mark.label, said(mark.at, f)))}
            disabled={!model.seek}
            onClick={() => model.seek?.(pos(mark.at))}
          />
        )}
      </For>
    </span>
  );
}

// --- Lanes (playback §3, timeline rows): rows of spans and instants under the row, on its track's edges, grouped as a
// tree; one playhead across them. -----------------------------------------------------------------------------------

/** What every lane shares: the track's range, the words, the folds. */
interface Lanes {
  /** The track's last position (a timed model's duration, a counted model's last frame). */
  end: ReadonlyState<number>;
  timed: boolean;
  labels: PlaybackLabels;
  format: ReadonlyState<PositionFormat>;
  /** A group's fold the row was given (by a press), by its path; else the lane's own `folded`. */
  folds: State<ReadonlyMap<string, boolean>>;
  /** The lanes' layout changed: names fitted again, in the next frame. */
  laidOut(): void;
}

/**
 * The lanes under a row: a grid whose names column ends where the scrubber starts and whose track column is the
 * scrubber's (measured from it: `--msui-lanes-start`, `--msui-lanes-width`; on the host's columns, theirs), a lane 16 px
 * each; the playhead a 1 px line
 * in the accent across them at `at` (0 to 1).
 */
function TimelineLanes(props: {
  id: string;
  lanes: ReadonlyState<readonly TimelineLane[]>;
  end: ReadonlyState<number>;
  at: ReadonlyState<number>;
  timed: boolean;
  labels: PlaybackLabels;
  format: ReadonlyState<PositionFormat>;
  /** The scrubber whose edges the lanes take. */
  scrubber: HTMLElement;
  /** On the host's columns: the lanes a subgrid, nothing measured. */
  host: boolean;
  /** The row's own mark: a focus inside the lanes is the row's when its clock goes. */
  timeline?: string;
}) {
  let root: HTMLElement | undefined;
  let fitting = false;
  // A span's name shows only whole: one read of every name, then one write (no read after a write).
  const fit = () => {
    fitting = false;
    if (!root?.isConnected) return;
    const names = [...root.querySelectorAll<HTMLElement>(`.${classes.laneSpanName}`)];
    const cut = names.map((n) => n.scrollWidth > n.clientWidth);
    names.forEach((n, i) => n.toggleAttribute('data-cut', cut[i]));
  };
  // Reads first, then writes; the names fitted in the next frame, after the columns took the new widths.
  const measure = () => {
    if (!root) return;
    const box = root.getBoundingClientRect();
    const track = props.scrubber.getBoundingClientRect();
    const rtl = isRtl(root);
    const start = rtl ? box.right - track.right : track.left - box.left;
    setStyle(root, '--msui-lanes-start', `${Math.max(0, start)}px`);
    setStyle(root, '--msui-lanes-width', `${track.width}px`);
    ctx.laidOut();
  };
  const ctx: Lanes = {
    end: props.end,
    timed: props.timed,
    labels: props.labels,
    format: props.format,
    folds: new State<ReadonlyMap<string, boolean>>(new Map()),
    // One fit a frame for every lane drawn, whichever lane's scope asked (a lane gone before it runs cannot strand it).
    laidOut: () => {
      if (fitting) return;
      fitting = true;
      requestFrameCallback(fit);
    },
  };
  // A lanes' state that changes rebuilds them: a focused group's head is found again by its path, else the focus goes
  // to the lanes' group (never the page). Read before the rebuild (this effect is its elder).
  let refocus: string | undefined;
  effect(props.lanes, () => {
    const head = (document.activeElement as HTMLElement | null)?.closest<HTMLElement>('[data-lane]');
    refocus = head && root?.contains(head) ? head.dataset.lane : undefined;
    if (refocus === undefined) return;
    queueMicrotask(() => {
      const id = refocus;
      refocus = undefined;
      if (!root?.isConnected || root.contains(document.activeElement)) return;
      const again = [...root.querySelectorAll<HTMLElement>('button[data-lane]')].find((b) => b.dataset.lane === id);
      (again ?? root).focus();
    });
  });
  const playhead = derive(props.at, (a) => String(Math.min(1, Math.max(0, a))));
  return (
    <div
      id={props.id}
      class={classes.lanes}
      role="list"
      aria-label={props.labels.lanes}
      tabIndex={-1}
      data-columns={props.host ? 'host' : undefined}
      data-timeline={props.timeline}
      ref={(el: HTMLElement) => {
        root = el;
        // On its own columns the edges are the scrubber's, measured; on the host's they are its track column's, which
        // the scrubber fills: either way a change of the scrubber's width fits the names again.
        const observer = observeResize(el, props.host ? ctx.laidOut : measure);
        observer?.observe(props.scrubber);
        // The heads are one Tab stop, ↑ ↓ between them (stopping at the ends), Home, End.
        onCleanup(rovingFocus(el, { items: 'button[data-lane]', axis: 'vertical', wrap: false }));
      }}
    >
      <Show when={props.lanes}>{(lanes) => <LaneList lanes={lanes} depth={0} path={[]} ctx={ctx} />}</Show>
      <span class={classes.playhead} style={{ '--msui-at': playhead }} aria-hidden="true" />
    </div>
  );
}

function LaneList(props: { lanes: readonly TimelineLane[]; depth: number; path: readonly string[]; ctx: Lanes }) {
  return props.lanes.map((lane) => <Lane lane={lane} depth={props.depth} path={props.path} ctx={props.ctx} />);
}

/** A lane: its name (a group's a button that folds it), its marks on the track; a group's lanes under it while open. */
function Lane(props: { lane: TimelineLane; depth: number; path: readonly string[]; ctx: Lanes }) {
  const { lane, ctx } = props;
  // Its path's ids as a key no label can forge (a "/" in one is only a character of it).
  const steps = [...props.path, lane.id ?? lane.label];
  const path = JSON.stringify(steps);
  const depth = String(props.depth);
  // Its level in the tree, said with each lane (a flat list of levels: the heads its only controls).
  const level = String(props.depth + 1);
  if (!lane.lanes?.length) {
    return (
      <div class={classes.lane} role="listitem" aria-level={level} style={{ '--msui-depth': depth }}>
        <span class={classes.laneName} data-tip-overflow="">
          {lane.label}
        </span>
        <LaneTrack lane={lane} folded={false} ctx={ctx} />
      </div>
    );
  }
  const folded = derive(ctx.folds, (f) => f.get(path) ?? lane.folded ?? false);
  const open = derive(folded, (f) => !f);
  const count = laneCount(lane);
  return (
    <>
      <div
        class={classes.lane}
        role="listitem"
        aria-level={level}
        style={{ '--msui-depth': depth }}
        data-folded={folded}
      >
        <button
          type="button"
          class={classes.laneName}
          data-lane={path}
          aria-expanded={open}
          onClick={() => {
            const next = new Map(ctx.folds.value);
            next.set(path, !folded.value);
            ctx.folds.set(next);
          }}
        >
          <Icon name="chevron-right" />
          <span class={classes.laneLabel} data-tip-overflow="">
            {lane.label}
          </span>
        </button>
        <Show when={folded} fallback={() => <LaneTrack lane={lane} folded={false} ctx={ctx} />}>
          {() => (
            <>
              <LaneTrack lane={lane} folded ctx={ctx} />
              <span class={classes.laneCount} role="img" aria-label={ctx.labels.laneCount(count)}>
                {String(count)}
              </span>
            </>
          )}
        </Show>
      </div>
      <Show when={open}>{() => <LaneList lanes={lane.lanes!} depth={props.depth + 1} path={steps} ctx={ctx} />}</Show>
    </>
  );
}

/** A lane's marks on the track: spans as bars (their name inside where it fits whole), instants as ticks. */
function LaneTrack(props: { lane: TimelineLane; folded: boolean; ctx: Lanes }) {
  const { ctx } = props;
  const { spans, instants } = laneMarks(props.lane, props.folded);
  // A position held to the track (a frame rounded as the model seeks it): what is partly in is clamped to it.
  const inTrack = (x: number, e: number) => Math.min(Math.max(positionOf(ctx.timed, x), 0), Math.max(e, 0));
  const place = (x: number) => derive(ctx.end, (e) => String(e > 0 ? inTrack(x, e) / e : 0));
  const write = (x: number, e: number, f: PositionFormat) =>
    ctx.timed ? clamped(f)(inTrack(x, e), 'seconds') : clamped(f)(inTrack(x, e) + 1, 'frames');
  // Wholly out of the track: not there (as a mark out of range).
  const outside = (from: number, to: number) =>
    derive(ctx.end, (e) => positionOf(ctx.timed, to) < 0 || positionOf(ctx.timed, from) > e);
  const span = (s: LaneSpan) => {
    const [from, to] = s.from <= s.to ? [s.from, s.to] : [s.to, s.from];
    const said = derive([ctx.format, ctx.end], (f, e) =>
      ctx.labels.laneSpan(s.label, write(from, e, f), write(to, e, f)),
    );
    return (
      <span
        class={classes.laneSpan}
        role="img"
        aria-label={said}
        data-tip={said}
        hidden={outside(from, to)}
        style={{ '--msui-from': place(from), '--msui-to': place(to) }}
      >
        <span class={classes.laneSpanName} aria-hidden="true">
          {s.label}
        </span>
      </span>
    );
  };
  const instant = (i: LaneInstant) => {
    const said = derive([ctx.format, ctx.end], (f, e) => ctx.labels.mark(i.label, write(i.at, e, f)));
    return (
      <span
        class={classes.laneInstant}
        role="img"
        aria-label={said}
        data-tip={said}
        hidden={outside(i.at, i.at)}
        style={{ '--msui-at': place(i.at) }}
      />
    );
  };
  return (
    <span class={classes.laneTrack} ref={() => ctx.laidOut()}>
      {spans.map(span)}
      {instants.map(instant)}
    </span>
  );
}

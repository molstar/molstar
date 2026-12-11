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
import { type Child, effect, For, frameState, onCleanup, rovingFocus, Show, uniqueId } from '../../dom/index.js';
import { held } from '../../state.js';
import { Button } from '../button/button.js';
import { Icon, type IconName } from '../icon/icon.js';
import { Select } from '../select/select.js';
import { classes } from './_generated/playback.module.css.js';
import type { PlaybackLabels } from './labels.js';
import { Lead, labelsOf, None, PlayButton } from './playback.js';
import {
  clamped,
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
  return (
    <div
      class={classes.bar}
      role="group"
      aria-label={label}
      data-row=""
      data-timeline={props.timeline}
      tabIndex={-1}
      ref={(el: HTMLElement) => {
        // Where a removed control's focus goes (after it is in the page).
        if (props.refocus?.()) queueMicrotask(() => el.isConnected && el.focus());
      }}
    >
      {props.lead === false ? null : <Lead icon={props.icon ?? 'film'} />}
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
  const progress = derive([at, length], (a, n) => {
    const end = timed ? n : n - 1;
    return `${end > 0 ? (100 * Math.min(a, end)) / end : 0}%`;
  });
  // Pointer-rate input (dom §3): the scrubber's value is offered at each input and seeks once a frame. Never equal, so
  // a pick of the value it last sought seeks again after the model moved on.
  const seeking = frameState<number | undefined>(undefined, () => false);
  effect(seeking, (v) => {
    if (v !== undefined) model.seek?.(v);
  });
  // One frame back or forth, past the end to the start when periodic.
  const step = (by: number) => {
    const n = length.value;
    if (n < 2) return;
    const i = at.value + by;
    model.seek?.(model.periodic ? ((i % n) + n) % n : Math.min(Math.max(i, 0), n - 1));
  };
  const scrubber = (
    <input
      class={classes.scrubber}
      type="range"
      min="0"
      max={max}
      step={timed ? derive(model.step ?? None, (s) => (s && s > 0 ? String(s) : 'any')) : '1'}
      value={derive(at, String)}
      style={{ '--msui-progress': progress }}
      aria-label={timed ? labels.time : labels.frame}
      aria-valuetext={valueText}
      disabled={!model.seek}
      onInput={(e: Event) => seeking.offer(Number((e.currentTarget as HTMLInputElement).value))}
    />
  ) as HTMLInputElement;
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
          end={derive(length, (n) => (timed ? n : n - 1))}
          timed={timed}
          labels={labels}
          format={format}
          scrubber={scrubber}
        />
      </span>
    );
  return (
    <div
      class={classes.bar}
      role="group"
      aria-label={label}
      data-row=""
      data-timeline={props.timeline}
      data-kind={timed ? 'timed' : 'counted'}
    >
      {props.lead === false ? null : <Lead icon={props.icon ?? 'film'} />}
      {props.label === undefined ? null : (
        <span class={classes.label} data-tip-overflow="">
          {label}
        </span>
      )}
      <span class={classes.counter} data-tip-overflow="">
        {position}
      </span>
      {track}
      {timed ? null : (
        <Button
          variant="ghost"
          size="sm"
          icon={<Icon name="chevron-left" />}
          title={labels.previousFrame}
          onClick={() => step(-1)}
        />
      )}
      <PlayButton playing={model.playing} labels={labels} onClick={() => model.togglePlay()} />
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
      {props.actions?.()}
    </div>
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
  return (
    <div
      class={classes.bar}
      role="group"
      aria-label={label}
      data-row=""
      data-timeline={props.timeline}
      data-kind="durationless"
    >
      {props.lead === false ? null : <Lead icon={props.icon ?? 'film'} />}
      {props.label === undefined ? null : (
        <span class={classes.label} data-tip-overflow="">
          {label}
        </span>
      )}
      {/* Indeterminate progress (no end): its value said as text, not live (it changes every step). */}
      <span
        class={classes.status}
        role="progressbar"
        aria-label={derive(label, labels.status)}
        aria-valuetext={valueText}
        data-playing={model.playing}
        data-tip-overflow=""
      >
        {position}
      </span>
      <PlayButton playing={model.playing} labels={labels} onClick={() => model.togglePlay()} />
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
    </div>
  );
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
  timed: boolean;
  labels: PlaybackLabels;
  format: ReadonlyState<PositionFormat>;
  scrubber: HTMLElement;
}) {
  const { model, labels, end } = props;
  const shown = derive([props.marks, end], (marks, e) => marks.filter((m) => m.at >= 0 && m.at <= e));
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
  const place = (at: number) => derive(end, (e) => String(e > 0 ? at / e : 0));
  const said = (at: number, f: PositionFormat) =>
    props.timed ? clamped(f)(at, 'seconds') : clamped(f)(at + 1, 'frames');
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
            data-tip={mark.label}
            aria-label={derive(props.format, (f) => labels.mark(mark.label, said(mark.at, f)))}
            disabled={!model.seek}
            onClick={() => model.seek?.(mark.at)}
          />
        )}
      </For>
    </span>
  );
}

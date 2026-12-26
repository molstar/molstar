/** @jsxImportSource @molstar/ui/dom */

/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

// The playback bar (playback §4): one line over a sequence and its clip.

import { derive, isState, type ReadonlyState, State } from '@molstar/core/reactive';
import {
  announce,
  type Child,
  effect,
  follow,
  type MaybeReactive,
  requireScope,
  Show,
  toStream,
  uniqueId,
  watch,
} from '../../dom/index.js';
import { held, state } from '../../state.js';
import { Button } from '../button/button.js';
import { fieldEdit, rangeEvents } from '../field/field-edit.js';
import { setValue } from '../field/number-input.js';
import { Icon } from '../icon/icon.js';
import { lucideChevronDown } from '../icon/_generated/lucide/chevron-down.js';
import { Popover } from '../popover/popover.js';
import { captionName } from '../toolbar/caption-name.js';
import { classes } from './_generated/bar.module.css.js';
import { classes as scrubberClasses } from './_generated/scrubber.module.css.js';
import {
  type ClipModel,
  clipAction,
  clipShown,
  type PlaybackSequenceModel,
  playbackBarShown,
  pressClip,
} from './bar-model.js';
import { type PlaybackLabels } from './labels.js';
import { StepList } from './step-list.js';
import { clamped, formatPosition, type PositionFormat } from './timeline-model.js';
import { None, labelsOf } from './playback-parts.js';

export type PlaybackBarLayout = 'full' | 'compact';

export interface PlaybackBarProps {
  /** The steps (a story) or the frames (`frames`: a trajectory, a particle list's). */
  sequence: PlaybackSequenceModel;
  /** The scrubber goes over the sequence's frames; no clip. */
  frames?: boolean;
  /** The current step's clip (steps only). */
  clip?: ClipModel;
  /** `full` (default): every part; `compact`: no time, no loop mark (the scrubber says them). */
  layout?: MaybeReactive<PlaybackBarLayout>;
  /**
   * The clip's part folds behind the animation's control (playback §4): folded, the bar is its step controls and that
   * control. With one step there is nothing to fold beside: the part shows, no control.
   */
  foldable?: boolean;
  /**
   * Unfolded, as `Expandable`'s `open`: a `State` is set by the control (the host keeps it, e.g. to remember it); a
   * plain value is how it starts; a read-only state or a stream is followed (`onExpand` updates its source). Default folded.
   */
  expanded?: State<boolean> | MaybeReactive<boolean>;
  /** Told the new state when the control is pressed: `true` unfolded. */
  onExpand?(expanded: boolean): void;
  /** `floating` (default): a pill over a canvas; `inline`: a row in a surface (a card's step row), no surface of its own. */
  variant?: 'floating' | 'inline';
  /** The buttons' size: `sm` (default), a row's; `lg`, a finger's 44 px (a phone, a page whose one control it is). */
  size?: MaybeReactive<'sm' | 'lg'>;
  /** `false`: Previous is off at the first step and Next at the last, with why. Default `true`: they go round. */
  wrap?: boolean;
  /** The bar's name (default `labels.bar`). */
  label?: string | ReadonlyState<string>;
  labels?: Partial<PlaybackLabels>;
  /** How a time is written wherever the bar shows or says one (default `formatPosition`: "1.2 s"). */
  format?: PositionFormat;
  /** A host's own buttons at the bar's end. */
  actions?: () => Child;
  class?: string;
}

/** The bar, while there is something to play: more than a step or a frame, or a clip's part (`playbackBarShown`). */
export function PlaybackBar(props: PlaybackBarProps) {
  const { sequence, clip } = props;
  const labels = labelsOf(props.labels);
  const label = held(props.label, labels.bar);
  const layout = held<PlaybackBarLayout>(props.layout, 'full');
  const sources = clip ? [sequence.count, clip.duration, clip.reserve ?? new State(false)] : [sequence.count];
  const shown = derive(sources, () => playbackBarShown(sequence, clip));
  const fold = props.foldable && clip ? foldOf(props, sequence) : undefined;
  return (
    <Show when={shown}>
      {() => (
        <section
          class={props.class ? `${classes.playbackBar} ${props.class}` : classes.playbackBar}
          aria-label={label}
          data-layout={layout}
          data-variant={props.variant ?? 'floating'}
          data-size={props.size}
        >
          <Show when={derive(sequence.count, (n) => n > 1)}>{() => <SequenceGroup {...props} labels={labels} />}</Show>
          {props.frames ? (
            <FrameScrubber sequence={sequence} labels={labels} format={clamped(props.format ?? formatPosition)} />
          ) : clip ? (
            <Show when={derive(sources, () => clipShown(clip))}>
              {() => (
                <ClipGroup
                  clip={clip}
                  title={sequence.title}
                  beside={derive(sequence.count, (n) => n > 1)}
                  labels={labels}
                  layout={layout}
                  fold={fold}
                  format={clamped(props.format ?? formatPosition)}
                />
              )}
            </Show>
          ) : null}
          {props.actions?.()}
        </section>
      )}
    </Show>
  );
}

/** The clip's fold: whether it is unfolded now, and the control's press. */
interface Fold {
  /** The control shows (more than one step: the step controls beside it). */
  readonly folds: ReadonlyState<boolean>;
  /** The part shows: unfolded, or nothing to fold beside. */
  readonly open: ReadonlyState<boolean>;
  readonly expanded: ReadonlyState<boolean>;
  toggle(): void;
  readonly id: string;
}

/** The fold's state, as `Expandable`'s: a writable state or a plain value takes the press; a read-only one is followed. */
function foldOf(props: PlaybackBarProps, sequence: PlaybackSequenceModel): Fold {
  const v = props.expanded;
  const own = v instanceof State ? (v as State<boolean>) : !isState(v) && !toStream(v) ? new State(!!v) : undefined;
  const source: ReadonlyState<boolean> = own ?? held<boolean>(v as MaybeReactive<boolean>, false);
  // What the control says now: a press turns it at once, ahead of a host whose state follows later (a command), so two
  // quick presses fold back; a change of the source wins.
  const expanded = new State(source.value);
  effect(source, (e) => expanded.set(e));
  const folds = derive(sequence.count, (n) => n > 1);
  return {
    folds,
    open: derive([folds, expanded], (f, e) => !f || e),
    expanded,
    toggle: () => {
      const next = !expanded.value;
      expanded.set(next);
      own?.set(next);
      props.onExpand?.(next);
    },
    id: uniqueId('msui-playback-clip'),
  };
}

/** Previous, play, next, where it is (the step's title in the tooltip). With the titles, the arrows say where they go. */
function SequenceGroup(props: PlaybackBarProps & { labels: PlaybackLabels }) {
  const { sequence, labels } = props;
  const isAt = (end: (index: number, count: number) => boolean, why: string) =>
    props.wrap === false
      ? { reason: derive([sequence.index, sequence.count], (i, n) => (end(i, n) ? why : undefined)) }
      : {};
  const { titles } = sequence;
  const to = (by: -1 | 1, plain: string, named: (title: string) => string) =>
    titles && !props.frames
      ? derive([titles, sequence.index, sequence.count], (all, i, n) => {
          const at = i < 0 ? (by > 0 ? 0 : n - 1) : i + by;
          const title = props.wrap === false ? all[at] : all[(at + n) % n];
          return title ? named(title) : plain;
        })
      : plain;
  return (
    <div class={classes.barGroup} role="group" aria-label={props.frames ? labels.frames : labels.steps}>
      <Button
        variant="ghost"
        icon={<Icon name="chevron-left" />}
        title={props.frames ? labels.previousFrame : to(-1, labels.previous, labels.previousStep)}
        onClick={() => sequence.previous()}
        {...isAt((i) => i === 0, props.frames ? labels.atFirstFrame : labels.atFirst)}
      />
      <Button
        variant="ghost"
        icon={
          <Show when={sequence.playing} fallback={() => <Icon name="play" />}>
            {() => <Icon name="pause" />}
          </Show>
        }
        title={derive(sequence.playing, (p) => (p ? labels.pause : labels.play))}
        onClick={() => sequence.togglePlay()}
      />
      <Button
        variant="ghost"
        icon={<Icon name="chevron-right" />}
        title={props.frames ? labels.nextFrame : to(1, labels.next, labels.nextStep)}
        onClick={() => sequence.next()}
        {...isAt((i, n) => i === n - 1, props.frames ? labels.atLastFrame : labels.atLast)}
      />
      {props.frames ? null : <BarPosition {...props} />}
    </div>
  );
}

/**
 * Where it is ("3 / 48"): focusable, so its tooltip (the step's title) shows by keyboard too; a polite live region, so a
 * screen reader hears each move ("Step 3 of 8: Detail"), its title included. With the steps' titles it is a button that
 * opens their list in a popover, to go straight to any step, and the announcer says each move (dom §7).
 */
function BarPosition(props: PlaybackBarProps & { labels: PlaybackLabels }) {
  const { sequence, labels } = props;
  const position = derive([sequence.index, sequence.count], (i, n) => labels.barPosition(i + 1, n));
  const tip = derive([sequence.title ?? None, position], (t, p) => t ?? p);
  const titles = sequence.titles;
  if (!titles)
    return (
      <span class={classes.barPosition} tabIndex={0} role="status" data-tip={tip}>
        <span aria-hidden="true">{position}</span>
        <span class={classes.barSr}>
          {derive([sequence.index, sequence.count, sequence.title ?? None], (i, n, t) =>
            labels.barPositionSaid(i + 1, n, t),
          )}
        </span>
      </span>
    );
  const open = state(false);
  const named = props.label;
  const label: ReadonlyState<string> =
    named === undefined ? new State(labels.steps) : typeof named === 'string' ? new State(named) : named;
  const close = (refocus?: boolean) => {
    open.set(false);
    if (refocus !== false) anchor.focus();
  };
  // ui's button (its look and tooltip), named for what it opens
  const anchor = (
    <Button
      variant="ghost"
      class={classes.barPosition}
      aria-expanded={open}
      // the words it shows, then what a press does (styles §10, a name holds the visible words)
      aria-label={derive([tip, position], (t, p) => captionName(labels.goToStep(t), p).name)}
      title={tip}
      onClick={() => open.set(!open.value)}
    >
      <span aria-hidden="true">{position}</span>
      <span class={classes.barOpens} aria-hidden="true">
        <Icon name={lucideChevronDown} />
      </span>
    </Button>
  ) as HTMLElement;
  anchor.setAttribute('aria-haspopup', 'dialog');
  anchor.dataset.positionList = '';
  // a button is no live region: each move said by the announcer (dom §7)
  const owner = requireScope('BarPosition');
  follow(
    derive([sequence.index, sequence.count, sequence.title ?? None], (i, n, t) => labels.barPositionSaid(i + 1, n, t)),
    (t, first) => !first && announce(t, { scope: owner, from: anchor }),
  );
  return (
    <>
      {anchor}
      <Show when={open}>
        {() => (
          <Popover anchor={anchor} column={null} aria-label={label.value} onClose={(r) => close(r ?? false)}>
            <StepList
              model={{ count: sequence.count, index: sequence.index, titles, goTo: (i) => sequence.goTo(i) }}
              label={label}
              labels={labels}
              onClose={() => close(true)}
            />
          </Popover>
        )}
      </Show>
    </>
  );
}

/** A range over the frames: a pixel a fraction for long ones, the label exact; a scrub seeks once a frame. */
function FrameScrubber(props: { sequence: PlaybackSequenceModel; labels: PlaybackLabels; format: PositionFormat }) {
  const { sequence, labels, format } = props;
  const index = () => Math.max(0, sequence.index.value);
  // A drag seeks once a frame, and Escape goes back to where it was (field §3).
  const seeking = fieldEdit<number>({
    value: index,
    show: () => show(),
    // A drag takes over: what plays stops first (the stepper's `goTo` would only restart its interval).
    set: (v) => {
      if (sequence.playing.value) sequence.togglePlay();
      sequence.goTo(v);
    },
  });
  let scrubber!: HTMLInputElement;
  const said = derive([sequence.index, sequence.count], (i, n) =>
    labels.countedValue(format(i + 1, 'frames'), format(n, 'frames')),
  );
  const progress = derive(
    [sequence.index, sequence.count],
    (i, n) => `${n > 1 ? (100 * Math.max(0, i)) / (n - 1) : 0}%`,
  );
  const show = () => setValue(scrubber, String(seeking.value()));
  return (
    <div class={classes.barGroup} data-grow="">
      <input
        class={scrubberClasses.range}
        type="range"
        min="0"
        max={derive(sequence.count, (n) => String(Math.max(0, n - 1)))}
        step="1"
        style={{ '--msui-progress': progress }}
        aria-label={labels.frame}
        aria-valuetext={said}
        data-tip={said}
        ref={(el: HTMLInputElement) => {
          scrubber = el;
          watch([sequence.index, sequence.count], show);
        }}
        {...rangeEvents(seeking, () => Number(scrubber.value))}
      />
    </div>
  );
}

/** The clip: loop (a toggle, or a mark while it loops), the scrubber, the time, play / pause / replay. */
function ClipGroup(props: {
  clip: ClipModel;
  title?: ReadonlyState<string | undefined>;
  /** The sequence's own ▶ is in the bar too. */
  beside: ReadonlyState<boolean>;
  labels: PlaybackLabels;
  layout: ReadonlyState<PlaybackBarLayout>;
  fold?: Fold;
  format: PositionFormat;
}) {
  const { clip, labels, fold, format } = props;
  const none = derive(clip.duration, (d) => !(d > 0));
  // disabled with why (playback §4): each control's tip and description the group's reason, never its enabled tip
  const why = derive(none, (n) => (n ? labels.noAnimation : undefined));
  const action = derive([clip.playing, clip.time, clip.duration, clip.loop], () => clipAction(clip));
  const progress = derive([clip.time, clip.duration], (t, d) => `${d > 0 ? (100 * Math.min(t, d)) / d : 0}%`);
  const full = derive(props.layout, (l) => l === 'full');
  const seeking = fieldEdit<number>({
    value: () => clip.time.value,
    set: (v) => clip.seek(v),
    show: () => show(),
  });
  const show = () => setValue(scrubber, String(seeking.value()));
  let scrubber!: HTMLInputElement;
  const open = fold?.open ?? new State(true);
  const part = () => (
    <>
      {clip.setLoop ? (
        <Button
          variant="ghost"
          icon={<Icon name="repeat" />}
          title={labels.loop}
          pressed={clip.loop}
          reason={why}
          onClick={() => clip.setLoop?.(!clip.loop.value)}
        />
      ) : (
        <Show when={derive([clip.loop, full], (l, f) => l && f)}>
          {() => (
            <span class={classes.barMark} data-tip={labels.looping} role="img" aria-label={labels.looping}>
              <Icon name="repeat" />
            </span>
          )}
        </Show>
      )}
      <input
        class={scrubberClasses.range}
        type="range"
        min="0"
        max={derive(clip.duration, (d) => String(Math.max(0, d)))}
        step={derive(clip.step ?? new State(0), (s) => (s > 0 ? String(s) : 'any'))}
        style={{ '--msui-progress': progress }}
        aria-label={labels.time}
        aria-valuetext={derive([clip.time, clip.duration, clip.loop], (t, d, l) => {
          const v = labels.timedValue(format(t, 'seconds'), format(d, 'seconds'));
          return l ? labels.loopingValue(v) : v;
        })}
        data-tip={derive(
          [props.layout, props.title ?? None, clip.time, clip.duration, clip.loop, why],
          (layout, title, t, d, l, reason) => {
            if (reason) return reason;
            // Full: the step's title (the time is beside it); compact: the time and the loop the bar does not show.
            if (layout === 'full') return title;
            const at = labels.position(format(t, 'seconds'), format(d, 'seconds'));
            return l ? labels.loopingValue(at) : at;
          },
        )}
        aria-description={why}
        disabled={none}
        ref={(el: HTMLInputElement) => {
          scrubber = el;
          watch([clip.time, clip.duration], show);
        }}
        {...rangeEvents(seeking, () => Number(scrubber.value))}
      />
      <Show when={full}>
        {() => (
          <span class={classes.barTime}>
            {derive([clip.time, clip.duration], (t, d) => labels.position(format(t, 'seconds'), format(d, 'seconds')))}
          </span>
        )}
      </Show>
      <Button
        variant="ghost"
        icon={
          // ▶ to start or go on, the turned arrow at its end only; in a circle beside the story's own ▶ (playback §4)
          <Show
            when={derive([action, props.beside], (a, beside) =>
              a === 'pause' ? 'pause' : a === 'replay' ? 'rotate-ccw' : beside ? 'circle-play' : 'play',
            )}
          >
            {(name) => <Icon name={name} />}
          </Show>
        }
        title={derive(action, (a) =>
          a === 'pause' ? labels.pauseAnimation : a === 'replay' ? labels.replay : labels.playAnimation,
        )}
        reason={why}
        onClick={() => pressClip(clip)}
      />
    </>
  );
  return (
    <div
      class={classes.barGroup}
      role="group"
      aria-label={labels.animation}
      aria-disabled={derive(none, (n) => (n ? 'true' : undefined))}
      data-tip={derive(none, (n) => (n ? labels.noAnimation : undefined))}
      data-grow={derive(open, (o) => (o ? '' : undefined))}
    >
      {fold ? (
        <Show when={fold.folds}>
          {() => (
            // The animation's control: unfolds its part; folded while it plays, its progress a hairline under it.
            <span
              class={classes.barFold}
              data-playing={derive([clip.playing, fold.expanded], (p, e) => (p && !e ? '' : undefined))}
              style={{ '--msui-progress': progress }}
            >
              <Button
                variant="ghost"
                icon={<Icon name="film" />}
                title={derive(fold.expanded, (e) => (e ? labels.hideAnimation : labels.showAnimation))}
                aria-label={labels.animationScrubber}
                aria-expanded={fold.expanded}
                aria-controls={fold.id}
                reason={why}
                onClick={() => fold.toggle()}
              />
            </span>
          )}
        </Show>
      ) : null}
      {/* the fold opens as a disclosure does (sideways; the tokens are 0 under reduced motion) */}
      <Show when={open} reveal={fold ? 'side' : false}>
        {() => (
          <span class={classes.barClip} id={fold?.id}>
            {part()}
          </span>
        )}
      </Show>
    </div>
  );
}

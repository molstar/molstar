/** @jsxImportSource @molstar/ui/dom */

/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

// The playback views (playback §3, §4): rows over the DOM-free models, a deck holding them, a step's card, the playback
// bar. Views render the models' state; the ticking is the models' (or the app's).

import { derive, isState, KeyedSelector, type ReadonlyState, State } from '@molstar/core/reactive';
import { type Child, effect, For, frameState, type MaybeReactive, Show, toStream, uniqueId } from '../../dom/index.js';
import { held, state } from '../../state.js';
import { Button } from '../button/button.js';
import { Icon, type IconName } from '../icon/icon.js';
import { Markdown } from '../markdown/markdown.js';
import { ScrollArea } from '../scroll-area/scroll-area.js';
import { Select } from '../select/select.js';
import { TextInput } from '../text-input/text-input.js';
import { classes } from './_generated/playback.module.css.js';
import {
  type ClipModel,
  clipAction,
  clipShown,
  type PlaybackSequenceModel,
  playbackBarShown,
  pressClip,
} from './bar-model.js';
import { DefaultPlaybackLabels, type PlaybackLabels } from './labels.js';
import { headingRepeatsTitle, type StepperModel } from './stepper-model.js';
import {
  type TimelineModel,
  timelineKind,
  timelinePosition,
  timelineShown,
  formatSeconds,
  timelineValueText,
} from './timeline-model.js';

/** Up to this many steps, the position is dots; past it, "i / N" opening the list of their titles. */
export const MaxDots = 7;
/** From this many steps, the list has a filter. */
const FilterFrom = 12;

const None: ReadonlyState<undefined> = new State(undefined);

/** The labels given over the defaults. */
const labelsOf = (labels: Partial<PlaybackLabels> | undefined): PlaybackLabels =>
  labels ? { ...DefaultPlaybackLabels, ...labels } : DefaultPlaybackLabels;

/**
 * The playback controls in one surface, a row each (`StepperRow`, `TimelineRow`, rows of the app's own with
 * `data-row`), a hairline between them; named `labels.deck`. With no row to show, it is not there.
 */
export function PlaybackDeck(props: { children?: Child; labels?: Partial<PlaybackLabels>; class?: string }) {
  return (
    <section
      class={props.class ? `${classes.deck} ${props.class}` : classes.deck}
      aria-label={labelsOf(props.labels).deck}
    >
      {props.children}
    </section>
  );
}

/**
 * A stepped model's row (from two steps on): where it is (a dot a step, up to `MaxDots`; past it "i / N", which opens
 * a filterable list of the titles), previous, play, next, then `actions` (a mute).
 */
export function StepperRow(props: {
  model: StepperModel;
  /** What the steps are ("Scenes"): the row's name (default `labels.steps`). */
  label?: string | ReadonlyState<string>;
  icon?: IconName;
  /** At the row's end, after next. */
  actions?: () => Child;
  labels?: Partial<PlaybackLabels>;
}) {
  return (
    <Show when={derive(props.model.count, (c) => c > 1)}>
      {() => (
        <div class={classes.rowWrap} data-row="">
          <StepperBar {...props} lead />
        </div>
      )}
    </Show>
  );
}

/**
 * A step's card (playback §4): its title, where it is and the controls (from two steps on), then its description. Its
 * slots: `step`, a row of the host's own in place of the controls under the title (a playback bar); `footer`, a row
 * under the description (an audio bar). `title: false` leaves the title to the card's frame (a shell card's header).
 */
export function StepCard(props: {
  model: StepperModel;
  /** What the steps are ("Tour"): the card's name (default `labels.steps`). */
  label?: string | ReadonlyState<string>;
  labels?: Partial<PlaybackLabels>;
  /** In a surface already (a card's): no surface of its own. */
  bare?: boolean;
  class?: string;
  /** The title in the card (default); off: the frame around it says it. */
  title?: boolean;
  /** The host's step row in place of the card's controls (a playback bar), under the title. */
  step?: () => Child;
  /** The host's row under the description (an audio bar). */
  footer?: () => Child;
  /** The description's images at most this high (px), a click to see one whole (`Markdown`'s `maxImageHeight`). */
  maxImageHeight?: number;
}) {
  const { model } = props;
  const label = held(props.label, labelsOf(props.labels).steps);
  const description = model.description ?? None;
  // A first heading that repeats the title: the title goes, the heading stays (the description's words).
  const repeated = derive([description, model.title], headingRepeatsTitle);
  const titled = props.title !== false;
  return (
    <Show when={derive(model.count, (c) => c > 0)}>
      {() => (
        <section
          class={[props.bare ? classes.bare : classes.card, props.class ?? ''].join(' ').trim()}
          aria-label={label}
        >
          {props.step ? (
            <>
              {titled ? (
                <div class={classes.bar}>
                  <span class={classes.title}>{derive([model.title, repeated], (t, r) => (r ? '' : (t ?? '')))}</span>
                </div>
              ) : null}
              <div class={classes.stepRow} data-step-row="">
                {props.step()}
              </div>
            </>
          ) : (
            <StepperBar model={model} label={label} labels={props.labels} title={titled} repeated={repeated} />
          )}
          <Show when={description}>
            {(source) => (
              <ScrollArea class={classes.description} contentClass={classes.descriptionContent}>
                <Show
                  when={model.plainText ?? false}
                  fallback={() => (
                    <Markdown
                      source={source}
                      onLink={(href) => model.openLink?.(href)}
                      host={model.markdown}
                      {...(props.maxImageHeight ? { maxImageHeight: props.maxImageHeight } : {})}
                    />
                  )}
                >
                  {() => <p class={classes.plain}>{source}</p>}
                </Show>
              </ScrollArea>
            )}
          </Show>
          {props.footer ? (
            <div class={classes.stepFooter} data-step-footer="">
              {props.footer()}
            </div>
          ) : null}
        </section>
      )}
    </Show>
  );
}

/** The stepper's bar: a lead icon or the title, the position, the buttons; the list under it when open. */
function StepperBar(props: {
  model: StepperModel;
  label?: string | ReadonlyState<string>;
  icon?: IconName;
  actions?: () => Child;
  labels?: Partial<PlaybackLabels>;
  /** The current title at its start (a card), else a lead icon (a row). */
  title?: boolean;
  /** The description's heading repeats the title: the title's place stays, empty. */
  repeated?: ReadonlyState<boolean>;
  lead?: boolean;
}) {
  const { model } = props;
  const labels = labelsOf(props.labels);
  const label = held(props.label, labels.steps);
  const listOpen = state(false);
  let position: HTMLElement | undefined;
  const close = () => {
    listOpen.set(false);
    position?.focus();
  };
  const several = derive(model.count, (c) => c > 1);
  return (
    <>
      <div class={classes.bar} role="group" aria-label={label}>
        {props.lead ? <Lead icon={props.icon ?? 'list'} /> : null}
        {props.title ? (
          <span class={classes.title}>
            {props.repeated ? derive([model.title, props.repeated], (t, r) => (r ? '' : (t ?? ''))) : model.title}
          </span>
        ) : null}
        <Show when={several}>
          {() => (
            <>
              <Show
                when={derive(model.count, (c) => c > MaxDots)}
                fallback={() => <Dots model={model} label={label} />}
              >
                {() => (
                  <button
                    type="button"
                    class={classes.position}
                    aria-expanded={listOpen}
                    aria-label={derive([label, model.title], labels.stepPosition)}
                    data-tip={derive([label, model.title], (l, t) => t ?? labels.noStep(l))}
                    ref={(el: HTMLElement) => {
                      position = el;
                    }}
                    onClick={() => listOpen.set(!listOpen.value)}
                  >
                    {derive([model.index, model.count], (i, c) => `${i < 0 ? '–' : i + 1} / ${c}`)}
                  </button>
                )}
              </Show>
              <Button
                variant="ghost"
                size="sm"
                icon={<Icon name="chevron-left" />}
                title={labels.previous}
                onClick={() => model.previous()}
              />
              <PlayButton playing={model.playing} labels={labels} onClick={() => model.togglePlay()} />
              <Button
                variant="ghost"
                size="sm"
                icon={<Icon name="chevron-right" />}
                title={labels.next}
                onClick={() => model.next()}
              />
              {props.actions?.()}
            </>
          )}
        </Show>
      </div>
      <Show when={listOpen}>{() => <StepList model={model} label={label} labels={labels} onClose={close} />}</Show>
    </>
  );
}

/** One dot a step, the current one filled (`aria-current`); each goes to its step, its title its name. */
function Dots(props: { model: StepperModel; label: ReadonlyState<string> }) {
  const { model } = props;
  const current = new KeyedSelector(model.index);
  const dots = derive(model.titles, (titles) => titles.map((title, index) => ({ title, index })));
  return (
    <span class={classes.dots} role="group" aria-label={props.label}>
      <For each={dots} by={(d) => d.index}>
        {(d) => (
          <button
            type="button"
            class={classes.dot}
            data-tip={d.title}
            aria-label={d.title}
            aria-current={derive(current.key(d.index), (c) => (c ? 'step' : undefined))}
            onClick={() => model.goTo(d.index)}
          />
        )}
      </For>
    </span>
  );
}

/** Many steps: their titles under the bar, filterable when long, the current one marked; a pick or Esc closes it. */
function StepList(props: {
  model: StepperModel;
  label: ReadonlyState<string>;
  labels: PlaybackLabels;
  onClose(): void;
}) {
  const { model, labels } = props;
  const filter = state('');
  const rows = derive([model.titles, filter], (titles, f) => {
    const q = f.trim().toLowerCase();
    const out: { title: string; index: number }[] = [];
    for (let index = 0; index < titles.length; index++)
      if (!q || titles[index].toLowerCase().includes(q)) out.push({ title: titles[index], index });
    return out;
  });
  const current = new KeyedSelector(model.index);
  let first: HTMLElement | undefined;
  queueMicrotask(() => first?.focus());
  return (
    <div
      class={classes.list}
      onKeyDown={(e: KeyboardEvent) => {
        if (e.key !== 'Escape' || e.defaultPrevented) return;
        e.preventDefault();
        e.stopPropagation();
        props.onClose();
      }}
    >
      <Show when={derive(model.count, (c) => c >= FilterFrom)}>
        {() => (
          <span
            ref={(el: HTMLElement) => {
              first = el.querySelector('input') ?? undefined;
            }}
          >
            <TextInput
              search
              size="sm"
              aria-label={labels.filterSteps(props.label.value)}
              placeholder={labels.filter}
              value={filter}
              onInput={(v) => filter.set(v)}
            />
          </span>
        )}
      </Show>
      <ScrollArea class={classes.listRows} contentClass={classes.listRowsContent}>
        <ul class={classes.listItems} aria-label={props.label}>
          <For each={rows} by={(r) => r.index}>
            {(r) => (
              <li>
                <button
                  type="button"
                  class={classes.listRow}
                  aria-current={derive(current.key(r.index), (c) => (c ? 'step' : undefined))}
                  ref={(el: HTMLElement) => {
                    if (!first && r.index === Math.max(0, model.index.value)) first = el;
                  }}
                  onClick={() => {
                    model.goTo(r.index);
                    props.onClose();
                  }}
                >
                  <span class={classes.listIndex}>{String(r.index + 1)}</span>
                  <span class={classes.listTitle}>{r.title}</span>
                </button>
              </li>
            )}
          </For>
        </ul>
      </ScrollArea>
    </div>
  );
}

/** A timeline row's props. */
export interface TimelineRowProps {
  model: TimelineModel;
  /**
   * What it plays ("Spin", "Simulation"): the row's name, also shown at its start. Without one the row is named by
   * its kind (`labels.timeline`, `frames`, `durationless`) and shows no name.
   */
  label?: string | ReadonlyState<string>;
  icon?: IconName;
  /** Its leading icon (default shown); off where the host's row already has one in its slot (a tree row). */
  lead?: boolean;
  labels?: Partial<PlaybackLabels>;
  /** The host's own controls at the row's end, after the speed (a playback mode's menu, a periodic box's). */
  actions?: () => Child;
}

/**
 * A timed, counted or durationless model's row (`timelineKind`). Timed and counted: where it is, a scrubber (said as
 * "1.2 s of 4.0 s", "frame 3 of 10"), previous and next frame (counted), play; shown while it has a length (timed) or
 * more than a frame (counted). Durationless: no scrubber (nothing to seek, no end): play, how long or how far it ran
 * (said as "running, 12 s", "paused at step 340"), one step while paused, restart. Any kind: a speed when it has
 * choices. Then the host's `actions`, last: the playback's own controls never move under the pointer.
 */
export function TimelineRow(props: TimelineRowProps) {
  const { model } = props;
  const kind = timelineKind(model);
  const shown =
    kind === 'durationless'
      ? true
      : derive(kind === 'timed' ? model.duration! : model.count!, () => timelineShown(model));
  return (
    <Show when={shown}>{() => (kind === 'durationless' ? <Durationless {...props} /> : <Scrubbed {...props} />)}</Show>
  );
}

function Scrubbed(props: TimelineRowProps) {
  const { model } = props;
  const labels = labelsOf(props.labels);
  const timed = timelineKind(model) === 'timed';
  const at = (timed ? model.time : model.index) ?? new State(0);
  const length = (timed ? model.duration : model.count)!;
  const label = held(props.label, timed ? labels.timeline : labels.frames);
  const position = derive([at, length], () => timelinePosition(model, labels));
  const valueText = derive([at, length], () => timelineValueText(model, labels));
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
  return (
    <div class={classes.bar} role="group" aria-label={label} data-row="">
      {props.lead === false ? null : <Lead icon={props.icon ?? 'film'} />}
      {props.label === undefined ? null : <span class={classes.label}>{label}</span>}
      <span class={classes.counter}>{position}</span>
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

function Durationless(props: TimelineRowProps) {
  const { model } = props;
  const labels = labelsOf(props.labels);
  const label = held(props.label, labels.durationless);
  const sources = [model.playing, model.elapsed ?? None, model.steps ?? None] as const;
  const position = derive(sources, () => timelinePosition(model, labels));
  const valueText = derive(sources, () => timelineValueText(model, labels));
  return (
    <div class={classes.bar} role="group" aria-label={label} data-row="">
      {props.lead === false ? null : <Lead icon={props.icon ?? 'film'} />}
      {props.label === undefined ? null : <span class={classes.label}>{label}</span>}
      {/* Indeterminate progress (no end): its value said as text, not live (it changes every step). */}
      <span
        class={classes.status}
        role="progressbar"
        aria-label={derive(label, labels.status)}
        aria-valuetext={valueText}
        data-playing={model.playing}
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

/** A mute button: the speaker, struck through while muted (pressed). */
export function MuteButton(props: {
  muted: ReadonlyState<boolean>;
  onClick(): void;
  labels?: Partial<PlaybackLabels>;
}) {
  return (
    <Button
      variant="ghost"
      size="sm"
      icon={
        <Show when={props.muted} fallback={() => <Icon name="volume-2" />}>
          {() => <Icon name="volume-x" />}
        </Show>
      }
      title={labelsOf(props.labels).mute}
      pressed={props.muted}
      onClick={() => props.onClick()}
    />
  );
}

/** Play and pause in one button: its name says what a press does. */
function PlayButton(props: { playing: ReadonlyState<boolean>; labels: PlaybackLabels; onClick(): void }) {
  const { labels } = props;
  return (
    <Button
      variant="ghost"
      size="sm"
      icon={
        <Show when={props.playing} fallback={() => <Icon name="play" />}>
          {() => <Icon name="pause" />}
        </Show>
      }
      title={derive(props.playing, (p) => (p ? labels.pause : labels.play))}
      onClick={() => props.onClick()}
    />
  );
}

/** A row's leading icon, in a button's slot. */
function Lead(props: { icon: IconName }) {
  return (
    <span class={classes.lead} aria-hidden="true">
      <Icon name={props.icon} />
    </span>
  );
}

// --- The playback bar (playback §4) -------------------------------------------------------------------------------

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
  /** The bar's name (default `labels.bar`). */
  label?: string | ReadonlyState<string>;
  labels?: Partial<PlaybackLabels>;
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
        >
          <Show when={derive(sequence.count, (n) => n > 1)}>{() => <SequenceGroup {...props} labels={labels} />}</Show>
          {props.frames ? (
            <FrameScrubber sequence={sequence} labels={labels} />
          ) : clip ? (
            <Show when={derive(sources, () => clipShown(clip))}>
              {() => <ClipGroup clip={clip} title={sequence.title} labels={labels} layout={layout} fold={fold} />}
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

/** Previous, play, next, where it is (the step's title in the tooltip). */
function SequenceGroup(props: PlaybackBarProps & { labels: PlaybackLabels }) {
  const { sequence, labels } = props;
  const position = derive([sequence.index, sequence.count], (i, n) => labels.barPosition(i + 1, n));
  return (
    <div class={classes.barGroup} role="group" aria-label={props.frames ? labels.frames : labels.steps}>
      <Button
        variant="ghost"
        icon={<Icon name="chevron-left" />}
        title={props.frames ? labels.previousFrame : labels.previous}
        onClick={() => sequence.previous()}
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
        title={props.frames ? labels.nextFrame : labels.next}
        onClick={() => sequence.next()}
      />
      {props.frames ? null : (
        // Where it is: focusable, so its tooltip (the step's title) shows by keyboard too; a polite live region, so a
        // screen reader hears each move ("Step 3 of 8: Ligand"), its title included.
        <span
          class={classes.barPosition}
          tabIndex={0}
          role="status"
          data-tip={derive([sequence.title ?? None, position], (t, p) => t ?? p)}
        >
          <span aria-hidden="true">{position}</span>
          <span class={classes.barSr}>
            {derive([sequence.index, sequence.count, sequence.title ?? None], (i, n, t) =>
              labels.barPositionSaid(i + 1, n, t),
            )}
          </span>
        </span>
      )}
    </div>
  );
}

/** A range over the frames: a pixel a fraction for long ones, the label exact; a scrub seeks once a frame. */
function FrameScrubber(props: { sequence: PlaybackSequenceModel; labels: PlaybackLabels }) {
  const { sequence, labels } = props;
  const seeking = frameState<number | undefined>(undefined, () => false);
  // A drag takes over: what plays stops first (the stepper's `goTo` would only restart its interval).
  effect(seeking, (v) => {
    if (v === undefined) return;
    if (sequence.playing.value) sequence.togglePlay();
    sequence.goTo(v);
  });
  const said = derive([sequence.index, sequence.count], (i, n) => labels.countedValue(i + 1, n));
  const progress = derive(
    [sequence.index, sequence.count],
    (i, n) => `${n > 1 ? (100 * Math.max(0, i)) / (n - 1) : 0}%`,
  );
  return (
    <div class={classes.barGroup} data-grow="">
      <input
        class={classes.scrubber}
        type="range"
        min="0"
        max={derive(sequence.count, (n) => String(Math.max(0, n - 1)))}
        step="1"
        value={derive(sequence.index, (i) => String(Math.max(0, i)))}
        style={{ '--msui-progress': progress }}
        aria-label={labels.frame}
        aria-valuetext={said}
        data-tip={said}
        onInput={(e: Event) => seeking.offer(Number((e.currentTarget as HTMLInputElement).value))}
      />
    </div>
  );
}

/** The clip: loop (a toggle, or a mark while it loops), the scrubber, the time, play / pause / replay. */
function ClipGroup(props: {
  clip: ClipModel;
  title?: ReadonlyState<string | undefined>;
  labels: PlaybackLabels;
  layout: ReadonlyState<PlaybackBarLayout>;
  fold?: Fold;
}) {
  const { clip, labels, fold } = props;
  const none = derive(clip.duration, (d) => !(d > 0));
  const action = derive([clip.playing, clip.time, clip.duration, clip.loop], () => clipAction(clip));
  const progress = derive([clip.time, clip.duration], (t, d) => `${d > 0 ? (100 * Math.min(t, d)) / d : 0}%`);
  const full = derive(props.layout, (l) => l === 'full');
  const seeking = frameState<number | undefined>(undefined, () => false);
  effect(seeking, (v) => {
    if (v !== undefined) clip.seek(v);
  });
  const open = fold?.open ?? new State(true);
  const part = () => (
    <>
      {clip.setLoop ? (
        <Button
          variant="ghost"
          icon={<Icon name="repeat" />}
          title={labels.loop}
          pressed={clip.loop}
          disabled={none}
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
        class={classes.scrubber}
        type="range"
        min="0"
        max={derive(clip.duration, (d) => String(Math.max(0, d)))}
        step={derive(clip.step ?? new State(0), (s) => (s > 0 ? String(s) : 'any'))}
        value={derive(clip.time, String)}
        style={{ '--msui-progress': progress }}
        aria-label={labels.time}
        aria-valuetext={derive([clip.time, clip.duration, clip.loop], (t, d, l) => {
          const v = labels.timedValue(formatSeconds(t), formatSeconds(d));
          return l ? labels.loopingValue(v) : v;
        })}
        data-tip={derive(
          [props.layout, props.title ?? None, clip.time, clip.duration, clip.loop],
          (layout, title, t, d, l) => {
            // Full: the step's title (the time is beside it); compact: the time and the loop the bar does not show.
            if (layout === 'full') return title;
            const at = labels.timedPosition(formatSeconds(t), formatSeconds(d));
            return l ? labels.loopingValue(at) : at;
          },
        )}
        disabled={none}
        onInput={(e: Event) => seeking.offer(Number((e.currentTarget as HTMLInputElement).value))}
      />
      <Show when={full}>
        {() => (
          <span class={classes.barTime}>
            {derive([clip.time, clip.duration], (t, d) => labels.timedPosition(formatSeconds(t), formatSeconds(d)))}
          </span>
        )}
      </Show>
      <Button
        variant="ghost"
        icon={
          // a replay glyph, never the story's ▶: two plays told apart by their glyphs (playback §4)
          <Show when={derive(action, (a) => a === 'pause')} fallback={() => <Icon name="rotate-ccw" />}>
            {() => <Icon name="pause" />}
          </Show>
        }
        title={derive(action, (a) =>
          a === 'pause' ? labels.pauseAnimation : a === 'replay' ? labels.replay : labels.playAnimation,
        )}
        disabled={none}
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
                disabled={none}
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

/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

// The playback bar's models (playback §4): a sequence (steps or frames) and, for steps, the current one's clip (an
// animation with a length). What the bar shows and what its buttons do are pure functions of these, so a headless host
// and the bar agree. A small reference model for stories, tests and a headless host. DOM-free.

import { derive, type ReadonlyState, State } from '@molstar/core/reactive';
import { type PlaybackClock, TimerClock } from './clock.js';
import type { StepperModel } from './stepper-model.js';

/** What the bar's sequence group reads and does: a stepper's moves (`StepperModel` is one). */
export type PlaybackSequenceModel = Pick<
  StepperModel,
  'count' | 'index' | 'playing' | 'previous' | 'next' | 'goTo' | 'togglePlay'
> & {
  /** The current step's title (the position's tooltip). */
  readonly title?: ReadonlyState<string | undefined>;
  /**
   * Every step's title: the position opens their list, to go straight to one (filterable when long, or by number), and
   * Previous and Next say the one they go to.
   */
  readonly titles?: ReadonlyState<readonly string[]>;
};

/** The current step's clip: an animation with a length, played, paused, sought; it may loop. */
export interface ClipModel {
  /** Seconds; 0: the current step has none. */
  readonly duration: ReadonlyState<number>;
  /** Seconds. */
  readonly time: ReadonlyState<number>;
  readonly playing: ReadonlyState<boolean>;
  readonly loop: ReadonlyState<boolean>;
  /** The scrubber's step (s; its arrows), default any. */
  readonly step?: ReadonlyState<number>;
  /** Another step has a clip: the clip's part stays (disabled) while this one has none, so the bar keeps its width. */
  readonly reserve?: ReadonlyState<boolean>;
  /** To a time (s); what plays stops (a scrub took over). */
  seek(time: number): void;
  /** From where it is; at the end of one that does not loop, from the start (a replay). */
  play(): void;
  pause(): void;
  /** Turns looping on or off: a toggle in the bar; without it the loop is a mark while it loops. */
  setLoop?(loop: boolean): void;
}

/** What the clip's button does: play from here, pause, or replay from the start (at the end, not looping). */
export type ClipAction = 'play' | 'pause' | 'replay';

export function clipAction(clip: ClipModel): ClipAction {
  if (clip.playing.value) return 'pause';
  const d = clip.duration.value;
  return !clip.loop.value && d > 0 && clip.time.value >= d ? 'replay' : 'play';
}

/** Does the clip's part show (a clip now, or one elsewhere in the sequence: `reserve`)? */
export function clipShown(clip: ClipModel | undefined): boolean {
  return !!clip && (clip.duration.value > 0 || !!clip.reserve?.value);
}

/** Does the bar show: more than one step or frame, or a clip's part? */
export function playbackBarShown(sequence: PlaybackSequenceModel, clip?: ClipModel): boolean {
  return sequence.count.value > 1 || clipShown(clip);
}

/** The clip's button, pressed. */
export function pressClip(clip: ClipModel): void {
  if (clipAction(clip) === 'pause') clip.pause();
  else clip.play();
}

// --- Reference model ----------------------------------------------------------------------------------------------

/** A step of the reference story: its title and, optionally, a clip. */
export interface StoryStep {
  readonly title: string;
  /** The clip's length in seconds (none: no clip). */
  readonly clip?: number;
  readonly loop?: boolean;
  /** The clip plays when the step shows (default true). */
  readonly autoplay?: boolean;
}

export interface StoryOptions {
  readonly steps: readonly StoryStep[];
  readonly index?: number;
  /** Ms a step shows while the story plays (default 4000). */
  readonly intervalMs?: number;
  /** Clip ticks a second (default 30). */
  readonly fps?: number;
  /** The loop is a toggle (default: the step's, a mark). */
  readonly loopToggle?: boolean;
  /** A step without a clip keeps the clip's part, disabled, while another step has one (`reserve`; default off). */
  readonly keepClip?: boolean;
  readonly clock?: PlaybackClock;
}

/**
 * A story of steps, each with an optional clip, for stories, tests and a headless host: previous and next wrap, the
 * story's playing steps on every `intervalMs`, a step's clip plays when it shows (`autoplay`), a scrub pauses it. Ticks
 * only while something plays.
 */
export class ReferenceStory {
  readonly #steps: readonly StoryStep[];
  readonly #options: StoryOptions;
  readonly #index: State<number>;
  readonly #playing = new State(false);
  readonly #clipPlaying = new State(false);
  readonly #time = new State(0);
  readonly #loop = new State(false);
  #stopStory: (() => void) | undefined;
  #stopClip: (() => void) | undefined;

  readonly sequence: PlaybackSequenceModel;
  readonly clip: ClipModel;

  constructor(options: StoryOptions) {
    this.#options = options;
    this.#steps = options.steps;
    this.#index = new State(Math.min(options.index ?? 0, options.steps.length - 1));
    const count = new State(options.steps.length).asReadonly;
    const index = this.#index.asReadonly;
    const story = this;
    this.sequence = {
      count,
      index,
      playing: this.#playing.asReadonly,
      title: derive(index, (i) => options.steps[i]?.title),
      previous: () => this.goTo(this.#wrap(this.#index.value - 1)),
      next: () => this.goTo(this.#wrap(this.#index.value + 1)),
      goTo: (i) => this.goTo(i),
      togglePlay: () => (this.#playing.value ? this.stop() : this.play()),
    };
    const anyClip = options.steps.some((s) => (s.clip ?? 0) > 0);
    this.clip = {
      duration: derive(index, (i) => options.steps[i]?.clip ?? 0),
      time: this.#time.asReadonly,
      playing: this.#clipPlaying.asReadonly,
      loop: this.#loop.asReadonly,
      step: new State(1 / (options.fps ?? 30)).asReadonly,
      reserve: new State(!!options.keepClip && anyClip).asReadonly,
      seek: (t) => this.seek(t),
      play: () => this.playClip(),
      pause: () => this.stop(),
      ...(options.loopToggle ? { setLoop: (on: boolean) => story.#loop.set(on) } : {}),
    };
    this.#show(this.#index.value);
  }

  #wrap(i: number): number {
    const n = this.#steps.length;
    return ((i % n) + n) % n;
  }

  /** To a step (held to the steps): its clip from the start, playing if it autoplays. */
  goTo(index: number): void {
    if (!this.#steps.length || Number.isNaN(index)) return;
    this.#show(Math.min(Math.max(Math.trunc(index), 0), this.#steps.length - 1));
  }

  #show(i: number) {
    this.#pauseClip();
    this.#index.set(i);
    const step = this.#steps[i];
    this.#time.set(0);
    this.#loop.set(!!step?.loop);
    if ((step?.clip ?? 0) > 0 && step.autoplay !== false) this.#startClip();
  }

  play(): void {
    if (this.#playing.value || this.#steps.length < 2) return;
    this.#playing.set(true);
    const clock = this.#options.clock ?? TimerClock;
    this.#stopStory = clock.every(this.#options.intervalMs ?? 4000, () =>
      this.#show(this.#wrap(this.#index.value + 1)),
    );
  }

  /** Stops what plays: the story and the clip. */
  stop(): void {
    this.#stopStory?.();
    this.#stopStory = undefined;
    this.#playing.set(false);
    this.#pauseClip();
  }

  seek(t: number): void {
    if (Number.isNaN(t)) return;
    this.stop();
    this.#time.set(Math.min(Math.max(t, 0), this.clip.duration.value));
  }

  /** The clip from where it is; at its end (not looping) from the start. Stops the story (the person took over). */
  playClip(): void {
    const d = this.clip.duration.value;
    if (!(d > 0)) return;
    this.stop();
    if (!this.#loop.value && this.#time.value >= d) this.#time.set(0);
    this.#startClip();
  }

  #startClip() {
    this.#stopClip?.();
    this.#clipPlaying.set(true);
    const fps = this.#options.fps ?? 30;
    const clock = this.#options.clock ?? TimerClock;
    this.#stopClip = clock.every(1000 / fps, () => {
      const d = this.clip.duration.value;
      const t = this.#time.value + 1 / fps;
      if (t < d) return this.#time.set(t);
      if (this.#loop.value) return this.#time.set(t - d);
      this.#time.set(d);
      this.#pauseClip();
    });
  }

  #pauseClip() {
    this.#stopClip?.();
    this.#stopClip = undefined;
    this.#clipPlaying.set(false);
  }

  dispose(): void {
    this.stop();
  }
}

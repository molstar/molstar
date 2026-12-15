/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

import { batch, derive, type ReadonlyState, State } from '@molstar/core/reactive';
import { type CanvasInk, inkForColor } from './canvas-ink.js';

// The stage's state (stage §1): DOM-free, on core's states. The views (`Stage`, `EmptyStage`, `HoverLabel`) read it
// and write what they measure (`setTopInset`, `setSize`); an app, a script or an agent drives the same methods with no
// document. Its one wait (the empty mark's) runs on injectable timers.

/** A run of a formatted hover line: text only (shown by `textContent`, never as markup). */
export interface HoverRun {
  readonly text: string;
  readonly bold?: boolean;
  readonly italic?: boolean;
  readonly small?: boolean;
  readonly code?: boolean;
  readonly sub?: boolean;
  readonly sup?: boolean;
  /** Link text: shown as a link, not followed (a label takes no pointer). */
  readonly link?: boolean;
}

/** A formatted line: its runs; `item`, a list item (indented). */
export interface HoverRichLine {
  readonly runs: readonly HoverRun[];
  readonly item?: boolean;
}

/** A hover label's line: plain text or formatted runs. The first line, whichever, is the title (stage §3.1). */
export type HoverLine = string | HoverRichLine;

/** What a hover label shows: its lines, empty when nothing is hovered. */
export interface HoverLabelModel {
  readonly lines: ReadonlyState<readonly HoverLine[]>;
}

/**
 * Where the hover label shows: `corner`, the stage's bottom right, above the toolbar; `top-right`, below the band;
 * beside the pointer (`cursor`); or `auto` (the default): the corner on a roomy stage, beside the pointer on a narrow or
 * short one (a small pane, a window), where a corner label would sit on the canvas's middle or be squeezed.
 */
export type HoverPlacement = 'auto' | 'corner' | 'top-right' | 'cursor';

/** Where the label is now (`auto` decided by the stage's size). */
export type HoverAt = 'corner' | 'top-right' | 'cursor';

/**
 * The empty mark's phase: `gone`, `in` (the stage has been empty and idle a while: the wordmark is up), `out` (fading
 * out as something came, only after it showed).
 */
export type StageMarkPhase = 'gone' | 'in' | 'out';

/** The stage's size in px; 0 while unknown (headless, not yet measured). */
export interface StageSize {
  readonly width: number;
  readonly height: number;
}

/** The timers the empty mark's wait runs on (the globals by default, read at each call: fake timers drive them). */
export interface StageTimers {
  setTimeout(fn: () => void, ms: number): unknown;
  clearTimeout(id: unknown): void;
}

const GlobalTimers: StageTimers = {
  setTimeout: (fn, ms) => setTimeout(fn, ms),
  clearTimeout: (id) => clearTimeout(id as ReturnType<typeof setTimeout>),
};

/**
 * How long the stage stays empty and idle before the mark shows (ms): clearing a scene to load the next never flashes
 * it, and work restarts the wait (a long load shows nothing meanwhile).
 */
export const StageEmptyDelayMs = 700;
/** How long the mark takes to fade out when something comes (faster than it came). */
export const StageMarkFadeOutMs = 250;
/**
 * Below this width (px) the stage is compact (`StageModelOptions.compactWidth`'s default): its toolbar folds into one
 * button (`collapsed: 'auto'`), its status takes a row of its own.
 */
export const StageCompactWidth = 480;
/**
 * Below this height (px) the stage is short (`StageModelOptions.shortHeight`'s default): an `auto` hover label follows
 * the pointer.
 */
export const StageShortHeight = 360;

/** How long nothing happens over the stage before its chrome goes idle (ms, `StageModelOptions.idleMs`'s default). */
export const StageIdleMs = 3000;

/**
 * The idle wait's ticks: a quarter of `idleMs` each; idle after this many with nothing, so between `idleMs` and a
 * quarter more after the last. Why ticks: a move then writes a flag, never reads a clock (a number boxed a move).
 */
const IdleTicks = 4;

/** Nothing keeps the chrome awake. */
const Asleep = () => false;

export interface StageModelOptions {
  /** The canvas's background, a CSS color (default white). */
  background?: string;
  /** Nothing drawn yet (default true: a stage starts empty, and quiet). */
  empty?: boolean;
  /** The mark on an empty, idle stage (default true); off, the stage never goes quiet. */
  mark?: boolean;
  hoverPlacement?: HoverPlacement;
  /** Below this width (px) the stage is compact (default `StageCompactWidth`, 480). */
  compactWidth?: number;
  /** Below this height (px) the stage is short (default `StageShortHeight`, 360). */
  shortHeight?: number;
  emptyDelayMs?: number;
  markFadeOutMs?: number;
  /** How long nothing happens before the chrome goes idle while it may (default `StageIdleMs`, 3 s). */
  idleMs?: number;
  timers?: StageTimers;
}

/** Shallow equality of two line lists (an equal list set anew changes nothing). */
function sameLines(a: readonly HoverLine[], b: readonly HoverLine[]): boolean {
  if (a === b) return true;
  if (a.length !== b.length) return false;
  for (let i = 0; i < a.length; i++) if (a[i] !== b[i]) return false;
  return true;
}

/**
 * The stage (stage §1): the app's canvas and the chrome over it. Its background and the ink derived from it, whether
 * anything is drawn (`empty`) or work is under way (`busy`), the hover label's lines, the band's height (`topInset`:
 * the app frames its scene below it) and the stage's size, and the empty mark's phase with the canvas's `quiet`.
 */
export class StageModel {
  readonly #background: State<string>;
  readonly #empty: State<boolean>;
  readonly #busy = new State(false);
  readonly #lines = new State<readonly HoverLine[]>([], sameLines);
  readonly #placement: State<HoverPlacement>;
  readonly #topInset = new State(0);
  readonly #band = new State(true);
  readonly #size = new State<StageSize>(
    { width: 0, height: 0 },
    (a, b) => a.width === b.width && a.height === b.height,
  );
  readonly #mark = new State<StageMarkPhase>('gone');
  readonly #row = new State<readonly string[]>([]);
  /** Whether the canvas shows: false while the mark is up, and before anything was drawn. */
  readonly #shown: State<boolean>;

  /** The canvas's background (a CSS color). */
  readonly background: ReadonlyState<string>;
  /** The chrome's theme and color on the background (`inkForColor`). */
  readonly ink: ReadonlyState<CanvasInk>;
  readonly empty: ReadonlyState<boolean>;
  readonly busy: ReadonlyState<boolean>;
  /** The hover label's model: its lines. */
  readonly hover: HoverLabelModel;
  readonly hoverPlacement: ReadonlyState<HoverPlacement>;
  /**
   * Where the hover label is (stage §3.1): `hoverPlacement`, with `auto` decided by the size: beside the pointer while
   * the stage is narrower than `compactWidth` or shorter than `shortHeight`, else the corner (the corner too while the
   * size is unknown: headless).
   */
  readonly hoverAt: ReadonlyState<HoverAt>;
  /** The band's height (px) over the canvas, its fade not counted; 0 without one or headless. */
  readonly topInset: ReadonlyState<number>;
  /** Whether the band (the `top` slot) shows. */
  readonly band: ReadonlyState<boolean>;
  readonly size: ReadonlyState<StageSize>;
  /** Narrower than `compactWidth` (false while the width is unknown): the size's width, the room the chrome has. */
  readonly compact: ReadonlyState<boolean>;
  /** Below this width (px) the stage is compact (`StageModelOptions.compactWidth`). */
  readonly compactWidth: number;
  /** Below this height (px) the stage is short (`StageModelOptions.shortHeight`). */
  readonly shortHeight: number;
  readonly mark: ReadonlyState<StageMarkPhase>;
  /** The canvas is faded out: empty, under the mark (or never drawn yet). */
  readonly quiet: ReadonlyState<boolean>;
  /**
   * The bottom row's slots that show (stage §2: a selection bar, a trajectory's chip), in the order they came: the
   * newest last, nearest the toolbar. One slot each, side by side; what comes never moves what is there.
   */
  readonly row: ReadonlyState<readonly string[]>;
  /**
   * The chrome is idle (stage §2, Idle): nothing over the stage for `idleMs` while the app lets it (`setMayIdle`), and
   * nothing keeps it awake (`setAwake`). The view fades the line, the lead, the bottom row and the corner.
   */
  readonly idle: ReadonlyState<boolean>;
  /** The app lets the chrome go idle (a playback, a presentation). */
  readonly mayIdle: ReadonlyState<boolean>;

  /** How long the mark fades out (ms, `StageMarkFadeOutMs` by default): the view's transition takes it. */
  readonly markFadeOutMs: number;

  readonly #markOn: boolean;
  readonly #delay: number;
  readonly #fadeOut: number;
  readonly #timers: StageTimers;
  #timer: unknown;
  #pending: StageMarkPhase = 'gone';
  #disposed = false;
  readonly #idle = new State(false);
  readonly #mayIdle = new State(false);
  readonly #idleMs: number;
  /** Something happened since the last tick. */
  #moved = false;
  /** Ticks with nothing. */
  #quiet = 0;
  #idleTimer: unknown;
  #reduced = false;
  #awake: () => boolean = Asleep;
  readonly #tick = () => this.#wake();

  constructor(options: StageModelOptions = {}) {
    const empty = options.empty ?? true;
    this.#background = new State(options.background ?? '#ffffff');
    this.#empty = new State(empty);
    this.#markOn = options.mark ?? true;
    this.#shown = new State(!empty || !this.#markOn);
    this.#placement = new State(options.hoverPlacement ?? 'auto');
    this.#delay = options.emptyDelayMs ?? StageEmptyDelayMs;
    this.#fadeOut = options.markFadeOutMs ?? StageMarkFadeOutMs;
    this.markFadeOutMs = this.#fadeOut;
    const compactWidth = (this.compactWidth = options.compactWidth ?? StageCompactWidth);
    const shortHeight = (this.shortHeight = options.shortHeight ?? StageShortHeight);
    this.#timers = options.timers ?? GlobalTimers;

    this.background = this.#background;
    this.ink = derive(
      this.#background,
      inkForColor,
      (a, b) => a.theme === b.theme && a.color === b.color && a.resolved === b.resolved,
    );
    this.empty = this.#empty;
    this.busy = this.#busy;
    this.hover = { lines: this.#lines };
    this.hoverPlacement = this.#placement;
    this.hoverAt = derive([this.#placement, this.#size], (p, s): HoverAt => {
      if (p !== 'auto') return p;
      const small = (s.width > 0 && s.width < compactWidth) || (s.height > 0 && s.height < shortHeight);
      return small ? 'cursor' : 'corner';
    });
    this.topInset = this.#topInset;
    this.band = this.#band;
    this.size = this.#size;
    this.compact = derive(this.#size, (s) => s.width > 0 && s.width < compactWidth);
    this.mark = this.#mark;
    this.quiet = derive(this.#shown, (s) => !s);
    this.row = this.#row;
    this.idle = this.#idle;
    this.mayIdle = this.#mayIdle;
    this.#idleMs = options.idleMs ?? StageIdleMs;
    this.#decide();
  }

  /** The app lets the chrome go idle, or not (off: it shows at once). The wait starts at it. */
  setMayIdle(on: boolean): void {
    if (this.#mayIdle.value === on) return;
    this.#mayIdle.set(on);
    if (on) this.activity();
    else this.#stopIdle();
  }

  /**
   * A pointer move, a press, a key or a focus over the stage: the chrome shows, and the wait starts over (at the next
   * tick). A move writes a flag, the timer runs on: nothing is made a move.
   */
  activity(): void {
    if (!this.#mayIdle.value || this.#idleMs <= 0 || this.#disposed) return;
    this.#moved = true;
    if (this.#idle.value) this.#idle.set(false);
    if (this.#idleTimer === undefined && !this.#reduced) this.#nextTick();
  }

  /** Reduced motion: the chrome never goes idle (it shows at once, the wait stops). */
  setReducedMotion(on: boolean): void {
    this.#reduced = on;
    if (on) this.#stopIdle();
    else this.activity();
  }

  /**
   * What keeps the chrome awake, asked as the wait ends (the view's: a held press, the pointer on the chrome, a menu
   * open, the keyboard's focus in the chrome, a notice with an action): true, the wait starts over. Undefined: nothing
   * (the view gone), so the model holds no view.
   */
  setAwake(awake: (() => boolean) | undefined): void {
    this.#awake = awake ?? Asleep;
  }

  #stopIdle(): void {
    if (this.#idleTimer !== undefined) this.#timers.clearTimeout(this.#idleTimer);
    this.#idleTimer = undefined;
    this.#quiet = 0;
    if (this.#idle.value) this.#idle.set(false);
  }

  #nextTick(): void {
    this.#idleTimer = this.#timers.setTimeout(this.#tick, this.#idleMs / IdleTicks);
  }

  /** A tick: anything since the last starts the count over; `IdleTicks` quiet ones, idle (and no timer till the next). */
  #wake(): void {
    this.#idleTimer = undefined;
    if (this.#disposed || this.#reduced || !this.#mayIdle.value) return;
    if (this.#moved) {
      this.#moved = false;
      this.#quiet = 0;
    } else this.#quiet++;
    if (this.#quiet >= IdleTicks && this.#awake()) this.#quiet = 0;
    if (this.#quiet >= IdleTicks) this.#idle.set(true);
    else this.#nextTick();
  }

  /** Shows or hides a bottom-row slot (stage §2): shown again, it comes last (the newest nearest the toolbar). */
  showInRow(id: string, shown: boolean): void {
    const row = this.#row.value;
    const at = row.indexOf(id);
    if (shown === at >= 0) return;
    this.#row.set(shown ? [...row, id] : row.filter((x) => x !== id));
  }

  /** The canvas's background, a CSS color: the chrome follows it (`ink`). */
  setBackground(color: string): void {
    this.#background.set(color);
  }

  /** Whether anything is drawn: empty and idle a while, the mark shows; something drawn, the canvas shows. */
  setEmpty(empty: boolean): void {
    if (this.#empty.value === empty) return;
    batch(() => {
      this.#empty.set(empty);
      if (!empty) this.#shown.set(true);
    });
    this.#decide();
  }

  /** Work under way (a load, a task): an empty stage's wait for the mark starts over when it ends. */
  setBusy(busy: boolean): void {
    if (this.#busy.value === busy) return;
    this.#busy.set(busy);
    this.#decide();
  }

  /** The hover label's lines (empty, `[]`: nothing hovered; an equal list set anew changes nothing). */
  setHover(lines: readonly HoverLine[]): void {
    this.#lines.set(lines);
  }

  setHoverPlacement(placement: HoverPlacement): void {
    this.#placement.set(placement);
  }

  /** The band's height (px, its fade not counted), as measured by the view. */
  setTopInset(px: number): void {
    this.#topInset.set(Math.max(0, Math.round(px)));
  }

  /** Shows or hides the band (the `top` slot): hidden, it is paused and inert, and `topInset` is 0. */
  showBand(on: boolean): void {
    this.#band.set(on);
    if (!on) this.#topInset.set(0);
  }

  /**
   * The stage's size (px), as measured by the view (stage §1): its box, the width less what covers its left and right
   * edges (its `insets`).
   */
  setSize(width: number, height: number): void {
    this.#size.set({ width: Math.round(width), height: Math.round(height) });
  }

  /** Stops the mark's wait and the idle one. */
  dispose(): void {
    this.#disposed = true;
    this.#cancel();
    this.#stopIdle();
  }

  #cancel(): void {
    if (this.#timer !== undefined) this.#timers.clearTimeout(this.#timer);
    this.#timer = undefined;
  }

  #after(ms: number, next: StageMarkPhase): void {
    this.#cancel();
    this.#pending = next;
    this.#timer = this.#timers.setTimeout(() => {
      this.#timer = undefined;
      this.#step(this.#pending);
      // Gone after the fade: the next wait (an empty stage's mark) starts now (stage §1).
      if (this.#pending === 'gone') this.#decide();
    }, ms);
  }

  /** Fading out only what showed; the mark up quiets the canvas, going out shows it. */
  #step(next: StageMarkPhase): void {
    const prev = this.#mark.value;
    const phase = next === 'out' && prev !== 'in' ? 'gone' : next;
    if (phase === prev) return;
    batch(() => {
      this.#mark.set(phase);
      if (phase === 'in') this.#shown.set(false);
      else if (phase === 'out') this.#shown.set(true);
    });
  }

  /**
   * One wait at a time (the next phase): drawn, the mark fades out; empty and idle, it comes after the delay; busy,
   * nothing changes (a mark up stays, one not yet up waits) and the wait starts over after. A fade out under way always
   * ends in `gone` (whatever comes meanwhile: the view sees the mark go, and a splash assembles again when it comes back).
   */
  #decide(): void {
    if (this.#mark.value === 'out' && this.#timer !== undefined && !this.#disposed) return;
    this.#cancel();
    if (this.#disposed || !this.#markOn) return;
    if (!this.#empty.value) {
      this.#step('out');
      if (this.#mark.value === 'out') this.#after(this.#fadeOut, 'gone');
    } else if (!this.#busy.value && this.#mark.value !== 'in') this.#after(this.#delay, 'in');
  }
}

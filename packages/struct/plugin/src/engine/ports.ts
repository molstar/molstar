/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

import { type AssetManager, DefaultAssetManager } from '@molstar/core/util/assets';

/**
 * The plugin's Node-safe ports (plugin › Ports): the defaults a plugin gets when the host passes none. Nothing here
 * imports the DOM; the DOM ports are the viewer's.
 */

// --- clock --------------------------------------------------------------------------------------------------------

/** `options.clock`: time and frames. */
export interface StructClock {
  now(): number;
  /** Asks for one frame; `fn` gets the frame's time. Returns the cancel. */
  requestFrame(fn: (time: number) => void): () => void;
  /**
   * The clock draws no frames now (a hidden page: its animation frames are paused). Read live; absent means never.
   * Settle does not wait for a frame on a paused clock (plugin › Settle).
   */
  readonly paused?: boolean;
}

/** The default clock: frames run when stepped (a test, an exporter) or when a view asks (`settle({ frames })`). */
export interface ManualClock extends StructClock {
  /** Advances frame time by `ms` and runs the frames asked for before the step, once each. */
  step(ms: number): void;
  /** The frames asked for and not yet run. */
  readonly pendingFrames: number;
}

/**
 * A manual clock: `now` is `performance.now()`; frame time starts at 0 and moves only by `step`, so what a frame draws
 * (an animation's progress, a transition) is the same on every run. With `now: 'frame'`, `now` is the frame time too:
 * what is timed on the clock (a label provider's budget) moves only by `step`, never by the machine's load.
 */
export function manualClock(options: { readonly now?: 'performance' | 'frame' } = {}): ManualClock {
  let time = 0;
  let queue: ((time: number) => void)[] = [];
  return {
    now: options.now === 'frame' ? () => time : () => performance.now(),
    requestFrame(fn) {
      queue.push(fn);
      return () => {
        const i = queue.indexOf(fn);
        if (i >= 0) queue.splice(i, 1);
      };
    },
    step(ms) {
      time += ms;
      const frames = queue;
      queue = [];
      for (const fn of frames) fn(time);
    },
    get pendingFrames() {
      return queue.length;
    },
  };
}

export function isManualClock(clock: StructClock): clock is ManualClock {
  return typeof (clock as Partial<ManualClock>).step === 'function';
}

/** A held clock's stepper (plugin › Ports, The held clock): frames run only by `step`, until `release`. */
export interface ClockStepper {
  /** The held frame time: the clock's `now` at the hold rounded up to a whole millisecond, moved only by `step`. */
  readonly time: number;
  /**
   * Moves frame time by `ms`, runs the frames asked for before it once each, then waits for the plugin's pending work
   * (its features' and the engine's, not the frames nor the commands in flight: the holder's own run is one).
   */
  step(ms: number, signal?: AbortSignal, options?: { readonly timeoutMs?: number }): Promise<void>;
  /** Gives the frames back to the clock (those asked for while held asked of it again); again: nothing. */
  release(): void;
}

/** The plugin's clock (`StructFeatureContext.clock`): the port, which one run at a time may hold. */
export interface HoldableClock extends StructClock {
  /** A run holds it: the port's own frames ignored until released; a second hold throws while one is held. */
  hold(): ClockStepper;
  readonly held: boolean;
}

/**
 * The port wrapped so one run can hold it (plugin › Ports, The held clock): while held, `now` is the held time, frames
 * asked for wait for the stepper (the port's own, asked before, are dropped and asked again at the release); settle
 * neither lists nor drives a frame. A manual port keeps its `step` (inert while held). `settle` is bound by the plugin.
 */
export function holdableClock(
  base: StructClock,
): HoldableClock & { settle?: (signal?: AbortSignal, timeoutMs?: number) => Promise<void> } {
  type Entry = { fn: (time: number) => void; cancel?: () => void };
  const asked = new Set<Entry>();
  let held: { time: number } | undefined;
  const ask = (e: Entry) => {
    e.cancel = base.requestFrame((t) => {
      e.cancel = undefined;
      if (held) return;
      asked.delete(e);
      e.fn(t);
    });
  };
  const clock: HoldableClock & { settle?: (signal?: AbortSignal, timeoutMs?: number) => Promise<void> } = {
    now: () => (held ? held.time : base.now()),
    get paused() {
      return base.paused;
    },
    get held() {
      return !!held;
    },
    requestFrame(fn) {
      const e: Entry = { fn };
      asked.add(e);
      if (!held) ask(e);
      return () => {
        asked.delete(e);
        e.cancel?.();
        e.cancel = undefined;
      };
    },
    hold() {
      if (held) throw new Error('The clock is held by another run');
      for (const e of asked) {
        e.cancel?.();
        e.cancel = undefined;
      }
      // a whole millisecond (the next): a frame time `t0 + n` is exact, so a step's duration compares as written (EC-309)
      const h = (held = { time: Math.ceil(base.now()) });
      return {
        get time() {
          return h.time;
        },
        async step(ms, signal, options) {
          if (held !== h) throw new Error('The clock was released');
          h.time += ms;
          const frames = [...asked];
          asked.clear();
          for (const e of frames) e.fn(h.time);
          await clock.settle?.(signal, options?.timeoutMs);
        },
        release() {
          if (held !== h) return;
          held = undefined;
          for (const e of asked) ask(e);
        },
      };
    },
  };
  if (isManualClock(base))
    Object.defineProperties(clock, {
      step: { value: (ms: number) => (held ? undefined : base.step(ms)) },
      pendingFrames: { get: () => (held ? asked.size : base.pendingFrames) },
    });
  return clock;
}

// --- storage ------------------------------------------------------------------------------------------------------

// The port and its in-memory default are the persistence part's (plugin › Ports › Storage): one definition.
export { memoryStorage, type StructStorage } from '../persistence/storage.js';

// --- files --------------------------------------------------------------------------------------------------------

export interface StructFile {
  readonly name: string;
  readonly bytes: Uint8Array;
  readonly type?: string;
}

/** `options.files`: saving a file. */
export interface StructFileSink {
  save(file: StructFile): Promise<unknown>;
}

/** The default sink: nothing is written; `save` resolves with the file (its bytes), and the last ones are kept. */
export interface BytesFileSink extends StructFileSink {
  save(file: StructFile): Promise<StructFile>;
  /** The files saved, oldest first. */
  readonly saved: readonly StructFile[];
}

export function bytesFileSink(): BytesFileSink {
  const saved: StructFile[] = [];
  return {
    async save(file) {
      saved.push(file);
      return file;
    },
    saved,
  };
}

// --- assets -------------------------------------------------------------------------------------------------------

/** The engine's own factory shape: one manager for the engine, the plugin, Seq* and saves. */
export type AssetManagerProvider = () => { manager: AssetManager; disposeWithPlugin?: boolean };

/**
 * The read policy's seam: wraps the manager every read goes through (the security feature fills it with the policy
 * that judges each read by its origin). Identity until then.
 */
export type AssetReadSeam = (manager: AssetManager) => AssetManager;

/**
 * The assets port as the engine takes it: the host's provider, else a new `DefaultAssetManager` (the global `fetch`)
 * disposed with the plugin; wrapped by `seam`. A host's shared manager keeps `disposeWithPlugin: false`.
 */
export function assetsPort(provider?: AssetManagerProvider, seam?: AssetReadSeam): AssetManagerProvider {
  return () => {
    const given = provider?.() ?? { manager: new DefaultAssetManager(), disposeWithPlugin: true };
    const manager = seam ? seam(given.manager) : given.manager;
    return { manager, disposeWithPlugin: given.disposeWithPlugin ?? true };
  };
}

// --- media ------------------------------------------------------------------------------------------------------

/** What the media port plays: bytes the plugin read through the policy (plugin › Ports, Models › Audio). */
export interface StructMediaSource {
  /** The location the description named (what the player shows; never read again). */
  readonly name: string;
  readonly bytes: Uint8Array;
  /** The media type when known (an archive entry's data URI says it). */
  readonly type?: string;
}

/** What a player reports: its position and length (seconds), the end reached, a failure's words. */
export interface StructMediaState {
  readonly time: number;
  readonly duration: number;
  readonly ended: boolean;
  readonly error?: string;
}

/** One opened source. `play` rejects when the host refuses (a browser's autoplay rule) or the media cannot play. */
export interface StructMediaPlayer {
  play(): Promise<void>;
  pause(): void;
  /** Moves to `time` (seconds); a player that cannot seek leaves it out (a stop then only pauses). */
  seek?(time: number): void;
  /** Each change of its state; returns the unlisten. */
  onState(listener: (state: StructMediaState) => void): () => void;
  dispose(): void;
}

/**
 * `options.media`: plays audio a description links to (plugin › Ports). None by default: headless, `audio.*` is
 * `struct.audio.unsupported`; the DOM host's plays through an `HTMLAudioElement`.
 */
export interface StructMediaPort {
  open(source: StructMediaSource): StructMediaPlayer;
}

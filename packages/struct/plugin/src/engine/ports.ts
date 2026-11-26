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

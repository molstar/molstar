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
 * (an animation's progress, a transition) is the same on every run.
 */
export function manualClock(): ManualClock {
  let time = 0;
  let queue: ((time: number) => void)[] = [];
  return {
    now: () => performance.now(),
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

/** `options.storage`: what is kept between visits. */
export interface StructStorage {
  get<T>(key: string): Promise<T | undefined>;
  set<T>(key: string, value: T): Promise<void>;
  remove(key: string): Promise<void>;
  keys(prefix: string): Promise<string[]>;
  estimate?(prefix: string): Promise<{ bytes: number }>;
  readSync?<T>(key: string): T | undefined;
}

/** The default storage: in memory for the run. Values are copied in and out (`structuredClone`), as a store would. */
export function memoryStorage(): StructStorage {
  const values = new Map<string, unknown>();
  return {
    async get<T>(key: string) {
      return values.has(key) ? (structuredClone(values.get(key)) as T) : undefined;
    },
    async set(key, value) {
      values.set(key, structuredClone(value));
    },
    async remove(key) {
      values.delete(key);
    },
    async keys(prefix) {
      return [...values.keys()].filter((k) => k.startsWith(prefix)).sort();
    },
    async estimate(prefix) {
      let bytes = 0;
      for (const [k, v] of values) if (k.startsWith(prefix)) bytes += k.length + (JSON.stringify(v)?.length ?? 0);
      return { bytes };
    },
    readSync<T>(key: string) {
      return values.has(key) ? (structuredClone(values.get(key)) as T) : undefined;
    },
  };
}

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

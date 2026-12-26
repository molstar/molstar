/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

// What ends a run and the engine's reads (plugin › Commands › Runner, A stop): the signals of the runs that write the
// engine now, the plugin's own, and the time one that was stopped has before it is given up.

import { codeMessage } from '../reporting/codes.js';
import { codedError } from '../reporting/errors.js';

/** How long a run that was stopped has to end, in ms, before it is given up; and while the plugin ends. */
const StopMs = 5000;
export const EndMs = 1000;

/** What a run or a group of a disposed plugin fails with (plugin › Lifecycle). */
export const pluginDisposed = () => codedError('struct.plugin.disposed', codeMessage('struct.plugin.disposed'));

export class RunStops {
  /** What ends the engine's reads: the runs that write it now (a run, those it composes, a group's), and the stop. */
  readonly #reading = new Set<AbortSignal>();
  readonly #stopped = new AbortController();
  readonly #isGivenUp: () => boolean;

  /** `isGivenUp`: whether the engine left out a part of the queries of the work it does now. */
  constructor(isGivenUp: () => boolean) {
    this.#isGivenUp = isGivenUp;
  }

  /** The plugin's own: aborted once it ends. */
  get plugin(): AbortSignal {
    return this.#stopped.signal;
  }

  /** The plugin ends. */
  stop(): void {
    this.#stopped.abort(pluginDisposed());
  }

  /**
   * What ends a read the engine makes now (plugin › Commands › Runner): the stop of the run that writes it, of those it
   * composes (one stopped stops the whole), and the plugin's; `bound`, the plugin's alone. A rollback runs after its
   * run: only the plugin's ends its reads.
   */
  signals(bound = false): readonly AbortSignal[] {
    return bound ? [this.#stopped.signal] : [...this.#reading, this.#stopped.signal];
  }

  /** `work`, the engine's reads meanwhile ended by `signal`. */
  async reads<T>(signal: AbortSignal, work: () => Promise<T>): Promise<T> {
    const own = !this.#reading.has(signal);
    this.#reading.add(signal);
    try {
      return await work();
    } finally {
      if (own) this.#reading.delete(signal);
    }
  }

  /**
   * `work`; stopped, it has `StopMs` to end (`EndMs` once the plugin ends), then it is given up: the run fails as
   * stopped, what it did is taken back, and nobody waits for it.
   */
  async ends<T>(work: Promise<T>, signal: AbortSignal): Promise<T> {
    const plugin = this.#stopped.signal;
    let timer: ReturnType<typeof setTimeout> | undefined;
    let stop!: () => void;
    const late = new Promise<never>((_, reject) => {
      stop = () => {
        clearTimeout(timer);
        timer = setTimeout(() => reject(signal.reason), plugin.aborted ? EndMs : StopMs);
      };
    });
    if (signal.aborted) stop();
    signal.addEventListener('abort', stop, { once: true });
    plugin.addEventListener('abort', stop, { once: true });
    try {
      return await Promise.race([this.whole(work, signal), late]);
    } finally {
      clearTimeout(timer);
      signal.removeEventListener('abort', stop);
      plugin.removeEventListener('abort', stop);
    }
  }

  /** What `work` gave, unless it ended for its stop with a part of its queries not asked: that is taken back. */
  async whole<T>(work: Promise<T>, signal: AbortSignal): Promise<T> {
    const value = await work;
    if (signal.aborted && this.#isGivenUp()) throw signal.reason;
    return value;
  }
}

/** What `work` comes to; rejects at once when `signal` stops it. */
export async function orStopped<T>(work: Promise<T>, signal: AbortSignal): Promise<T> {
  work.catch(() => undefined);
  signal.throwIfAborted();
  let stop!: () => void;
  const stopped = new Promise<never>((_, reject) => {
    stop = () => reject(signal.reason);
    signal.addEventListener('abort', stop, { once: true });
  });
  try {
    return await Promise.race([work, stopped]);
  } finally {
    signal.removeEventListener('abort', stop);
  }
}

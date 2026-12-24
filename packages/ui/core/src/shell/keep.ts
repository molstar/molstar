/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

import type { ShellModel } from './shell-model.js';

// The keeper (shell §2, Persistence: the keeper): the one debounce every app wrote around `save`.

/** Where a layout is kept: the app's storage, behind two calls. The shell never touches storage itself. */
export interface LayoutPort {
  /** What was kept (anything: `restore` validates it). */
  read(): unknown;
  write(value: unknown): void | Promise<void>;
}

export interface KeepOptions {
  /** Ms after the last layout write that the layout is written to the port (default 150). */
  readonly debounceMs?: number;
  /** A write of the port that threw or rejected (default: ignored; the next layout write tries again). */
  readonly onError?: (error: unknown) => void;
  /** The timers the debounce runs on (default the global ones; a host's or a test's own). */
  readonly timers?: KeepTimers;
}

/** A clock the keeper waits on. */
export interface KeepTimers {
  setTimeout(fn: () => void, ms: number): unknown;
  clearTimeout(id: unknown): void;
}

/** A running keeper. */
export interface LayoutKeeper {
  /** Whether a write waits for its time. */
  readonly pending: boolean;
  /** Writes now what waits (nothing waits: nothing is written); resolves when the port's writes in flight are done. */
  flush(): Promise<void>;
  /** Stops following the layout; what waits is not written (`flush` first to keep it). */
  dispose(): void;
}

export const DefaultKeepDebounceMs = 150;

/**
 * Restores the layout from `store` once (a value that is not a layout leaves the shell's own), then writes
 * `shell.save()` `debounceMs` after the last layout write (shell §2, Persistence).
 */
export function keepLayout(shell: ShellModel, store: LayoutPort, options: KeepOptions = {}): LayoutKeeper {
  const wait = options.debounceMs ?? DefaultKeepDebounceMs;
  const clock: KeepTimers = options.timers ?? {
    setTimeout: (fn, ms) => setTimeout(fn, ms),
    clearTimeout: (id) => clearTimeout(id as ReturnType<typeof setTimeout>),
  };
  let timer: unknown;
  let stopped = false;
  const fail = (e: unknown) => options.onError?.(e);
  // one write at a time: a layout that changes meanwhile is written after it, as the layout is then
  let running: Promise<void> | undefined;
  let again = false;
  const write = (): Promise<void> => {
    if (running) {
      again = true;
      return running;
    }
    running = (async () => {
      try {
        do {
          again = false;
          try {
            await store.write(shell.save());
          } catch (e) {
            fail(e);
          }
        } while (again);
      } finally {
        running = undefined;
      }
    })();
    return running;
  };
  try {
    shell.restore(store.read());
  } catch (e) {
    fail(e);
  }
  const stop = shell.onChange(({ by }) => {
    // what a hold changes is never kept: nothing to write as it begins or lets go (shell §2, Holds)
    if (stopped || by.startsWith('hold:')) return;
    if (timer !== undefined) clock.clearTimeout(timer);
    timer = clock.setTimeout(() => {
      timer = undefined;
      void write();
    }, wait);
  });
  return {
    get pending() {
      return timer !== undefined;
    },
    flush() {
      if (timer === undefined) return running ?? Promise.resolve();
      clock.clearTimeout(timer);
      timer = undefined;
      return write();
    },
    dispose() {
      stopped = true;
      stop();
      if (timer !== undefined) clock.clearTimeout(timer);
      timer = undefined;
    },
  };
}

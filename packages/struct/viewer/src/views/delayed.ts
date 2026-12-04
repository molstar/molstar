/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

import { type ReadonlyState, State } from '@molstar/core/reactive';

/** Timers a wait runs on (a test's fake ones). */
export interface WaitTimers {
  setTimeout(fn: () => void, ms: number): unknown;
  clearTimeout(id: unknown): void;
}

const Global: WaitTimers = {
  setTimeout: (fn, ms) => setTimeout(fn, ms),
  clearTimeout: (id) => clearTimeout(id as ReturnType<typeof setTimeout>),
};

/**
 * `source` once it has been true for `ms` (a pending wait: a row says "loading" only for work that outlasts the
 * status bridge's `busyAfterMs`, so a short read never flashes it); false at once when it turns false. `stop` ends it.
 */
export function delayed(
  source: ReadonlyState<boolean>,
  ms: number,
  timers: WaitTimers = Global,
): { readonly state: ReadonlyState<boolean>; stop(): void } {
  const out = new State(ms <= 0 && source.value);
  let timer: unknown;
  const clear = () => {
    if (timer !== undefined) timers.clearTimeout(timer);
    timer = undefined;
  };
  const on = (v: boolean) => {
    if (!v) {
      clear();
      out.set(false);
    } else if (ms <= 0) out.set(true);
    else if (timer === undefined && !out.value)
      timer = timers.setTimeout(() => {
        timer = undefined;
        out.set(source.value);
      }, ms);
  };
  const sub = source.subscribe(on);
  return {
    state: out.asReadonly,
    stop: () => {
      clear();
      sub.unsubscribe();
    },
  };
}

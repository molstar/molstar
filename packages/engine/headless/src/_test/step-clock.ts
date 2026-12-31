/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author Alexander Rose <alexander.rose@weirdbyte.de>
 */

import { vi } from 'vitest';

export interface StepClock {
  /** `ms` later: the timers till then run in turn, then what they put off to a next turn */
  pass(ms: number): Promise<void>;
  /**
   * Real time again, once the timers left have run: a shared object would wait for good for one that is gone. Throws
   * where some are left still (they set themselves again)
   */
  stop(): Promise<void>;
}

/** Rounds of the timers left as the clock stops, at most: some set another */
const MaxLeftRounds = 20;
/** What `setImmediate` returns: no global of its own */
const Immediate = setImmediate(() => {}).constructor as new () => NodeJS.Immediate;
/** Turns after time passed, for what a timer puts off to the next one, twice over */
const TurnsAfter = 3;

/**
 * Time that passes as the test says (`now`, `performance.now`, `setTimeout`), from now on: for what comes after a while
 * (levels let go, records compacted, buffers released), the same on any machine. What takes no time goes on by itself:
 * the GPU's work, and timers of no delay (the next turn). What polls by a delay (`asyncIdentify().wait()`) stands still
 */
export function stepClock(): StepClock {
  // Vitest's own `hrtime` and `performance` begin at 0: what was stamped before would be of the future
  const from = { performance: performance.now(), hrtime: process.hrtime() };
  const { bigint } = process.hrtime;
  vi.useFakeTimers({ toFake: ['setTimeout', 'clearTimeout', 'Date'] });
  const stepped = { setTimeout: globalThis.setTimeout, clearTimeout: globalThis.clearTimeout };
  // of no delay: the next turn (a stepped one set as another runs would wait 1 ms)
  globalThis.setTimeout = ((f: () => void, ms?: number, ...args: []) =>
    ms! >= 1 ? stepped.setTimeout(f, ms, ...args) : setImmediate(f, ...args)) as typeof setTimeout;
  globalThis.clearTimeout = ((timer: NodeJS.Timeout | NodeJS.Immediate | undefined) => {
    if (timer instanceof Immediate) clearImmediate(timer);
    else stepped.clearTimeout(timer);
  }) as typeof clearTimeout;
  const start = Date.now();
  const spies = [
    vi.spyOn(performance, 'now').mockImplementation(() => from.performance + (Date.now() - start)),
    vi.spyOn(process, 'hrtime').mockImplementation(() => {
      const nanoseconds = from.hrtime[1] + (Date.now() - start) * 1e6;
      return [from.hrtime[0] + Math.floor(nanoseconds / 1e9), nanoseconds % 1e9];
    }),
  ];
  // the budget of `until` (test-harness): real time
  Object.assign(process.hrtime, { bigint });
  const turnsAfter = async () => {
    for (let i = 0; i < TurnsAfter; ++i) await new Promise((resolve) => setImmediate(resolve));
  };
  return {
    async pass(ms) {
      await vi.advanceTimersByTimeAsync(ms);
      await turnsAfter();
    },
    async stop() {
      for (let i = 0; i < MaxLeftRounds && vi.getTimerCount() > 0; ++i) {
        await vi.runOnlyPendingTimersAsync();
        await turnsAfter();
      }
      const left = vi.getTimerCount();
      for (const spy of spies) spy.mockRestore();
      vi.useRealTimers();
      if (left > 0) throw new Error(`${left} timers left as the clock stops, after ${MaxLeftRounds} rounds of them`);
    },
  };
}

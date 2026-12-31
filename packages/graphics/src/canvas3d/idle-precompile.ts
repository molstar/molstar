/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author Alexander Rose <alexander.rose@weirdbyte.de>
 */

// What is likely drawn next compiled while the canvas is at rest: the scheduler

import type { CompileJob } from '@molstar/graphics/gl/compile-job';

/** How long nothing was drawn before idle time compiles: a pause within a drag starts nothing */
export const IdleRestMs = 500;
/** The compiles in flight at most: they cannot be stopped, a frame's own wait behind them */
export const MaxIdleCompiles = 2;
/** The compiles a canvas begins in idle time at most: what is compiled stays for the context's life, with its memory */
export const MaxIdleCompileCount = 256;
/** The idle time left to plan a candidate in (on the main thread) */
const MinPlanMs = 5;

export interface IdlePrecompileHost {
  /** whether nothing was drawn for `IdleRestMs`, moves or is awaited (a frame's compiles, a hold) */
  isAtRest(): boolean;
  /** the candidates, the likeliest first: each plans frames, collecting what they lack (`collectCompiles`) */
  getPlans(): Iterable<() => readonly CompileJob[]>;
}

export interface IdlePrecompile {
  /** the scene or the props changed: what waits is dropped, the candidates planned anew once at rest */
  restart(): void;
  /** nothing begins any more until the next `restart` (turned off, the context lost, disposed) */
  stop(): void;
}

/**
 * Plans the host's candidates one a slice of idle time (`requestIdleCallback`; without it nothing: a timer cannot tell
 * idle time) and compiles what they collect, `MaxIdleCompiles` at a time, while the canvas is at rest
 */
export function createIdlePrecompile(host: IdlePrecompileHost): IdlePrecompile {
  /** what is left to plan, `undefined` before the first slice after a `restart` */
  let plans: Iterator<() => readonly CompileJob[]> | undefined;
  let isPlanned = true;
  let jobs: CompileJob[] = [];
  let running = 0;
  let begun = 0;
  let cancelScheduled: (() => void) | undefined;

  function schedule(delayMs: number) {
    if (cancelScheduled) return;
    const request = () => {
      const handle = requestIdleCallback(slice);
      cancelScheduled = () => cancelIdleCallback(handle);
    };
    if (delayMs === 0) {
      request();
      return;
    }
    const timer = setTimeout(request, delayMs);
    cancelScheduled = () => clearTimeout(timer);
  }

  const hasWork = () => begun < MaxIdleCompileCount && (jobs.length > 0 || !isPlanned);

  function slice(deadline: IdleDeadline) {
    cancelScheduled = undefined;
    if (!hasWork()) return;
    if (!host.isAtRest()) {
      schedule(IdleRestMs);
      return;
    }
    if (jobs.length === 0 && deadline.timeRemaining() >= MinPlanMs) {
      plans ??= host.getPlans()[Symbol.iterator]();
      const next = plans.next();
      if (next.done) isPlanned = true;
      else jobs = plan(next.value);
    }
    while (running < MaxIdleCompiles && jobs.length > 0 && begun < MaxIdleCompileCount) begin(jobs.shift()!);
    // else as one of those in flight settles
    if (running === 0 && hasWork()) schedule(0);
  }

  /** the jobs of a candidate; of one that cannot be planned none, the others planned all the same */
  function plan(candidate: () => readonly CompileJob[]) {
    try {
      return [...candidate()];
    } catch (e) {
      console.error('planning what to compile in idle time failed', e);
      return [];
    }
  }

  function begin(job: CompileJob) {
    running += 1;
    begun += 1;
    // (never rejects: a failure is reported by the job)
    void job.start().then(() => {
      running -= 1;
      if (hasWork()) schedule(0);
    });
  }

  function stop() {
    cancelScheduled?.();
    cancelScheduled = undefined;
    for (const job of jobs) job.drop();
    jobs = [];
    plans = undefined;
    isPlanned = true;
  }

  return {
    restart: () => {
      stop();
      if (typeof requestIdleCallback === 'undefined') return;
      isPlanned = false;
      if (hasWork()) schedule(IdleRestMs);
    },
    stop,
  };
}

/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author Alexander Rose <alexander.rose@weirdbyte.de>
 */

import { Subject } from 'rxjs';

export interface PendingWorkOptions {
  /** the next frames may wait for it (`PendingWork.whenSettled`), as something would be missing in them: the default */
  readonly holdsFrames?: boolean;
  /**
   * nothing a frame depends on, for `whenReady` and `whenQuietSettled` alone: what is read back of a frame's culls, which
   * tracks something else, not quiet, where a frame would differ by it. Why: every frame reads its culls, one asked for
   * as each lands draws a still view without end
   */
  readonly quiet?: boolean;
  /** a compile (a pipeline, program or kernel): what `whenCompiled` waits for */
  readonly compiles?: boolean;
  /** of quiet work that waits for its time, called as it is waited for: begins it now */
  readonly hurry?: () => void;
}

/** Asynchronous work a frame may depend on, e.g. images loading into textures */
export interface PendingWork {
  /** Tracks `promise` until it settles; a rejection is reported with `label` */
  track<T>(promise: Promise<T>, label: string, options?: PendingWorkOptions): Promise<T>;
  /** Whether nothing a frame depends on is pending */
  isReady(): boolean;
  /**
   * Number of work items tracked so far; when it changes during a render, the render started work it may have skipped
   * draws for (e.g. a pipeline compiling), even if that work has settled since
   */
  readonly trackedCount: number;
  /** Labels of the work tracked since `trackedCount` was `count` (the most recent ones, for diagnostics) */
  trackedSince(count: number): string[];
  /**
   * Resolves when nothing a frame depends on is pending, including work tracked while waiting, and the quiet work pending
   * now has settled (what a frame drawn before asks for then known); also when cleared
   */
  whenReady(): Promise<void>;
  /**
   * Resolves when the work pending now that holds frames (`track`) has settled, not what is tracked after (e.g. what a
   * commit requested, not an idle warm-up started while waiting), nor quiet work; also when cleared
   */
  whenSettled(): Promise<void>;
  /** Resolves when the compiles pending now have settled (`track`), whatever else is pending; also when cleared */
  whenCompiled(): Promise<void>;
  /** Whether a compile is pending */
  readonly isCompiling: boolean;
  /** Resolves when the quiet work pending now has settled (`track`); also when cleared */
  whenQuietSettled(): Promise<void>;
  /** Emits when tracked work settles (not quiet work), e.g. to request a redraw */
  readonly settled: Subject<void>;
  /** Forgets the tracked work (context loss, destroy) and releases waiters */
  clear(): void;
}

const RecentLabelCount = 64;

export function createPendingWork(): PendingWork {
  /** what is pending, and whether it holds frames */
  const pending = new Map<Promise<unknown>, boolean>();
  /** the compiles among it */
  const compiling = new Set<Promise<unknown>>();
  /** the quiet work, each what hurries it */
  const quietly = new Map<Promise<unknown>, (() => void) | undefined>();
  const settled = new Subject<void>();
  let waiters: (() => void)[] = [];
  /** `whenSettled`'s waiters: the work they wait for left, resolved as the last of it settles (in its step, as `release`) */
  let settleWaiters: { left: Set<Promise<unknown>>; resolve: () => void }[] = [];
  let trackedCount = 0;
  /** labels of the last tracked work, `recent[i]` tracked as number `trackedCount - recent.length + i` */
  const recent: string[] = [];

  const release = () => {
    const w = waiters;
    waiters = [];
    for (const resolve of w) resolve();
  };

  const whenAllSettled = (work: Set<Promise<unknown>>) => {
    if (work.size === 0) return Promise.resolve();
    return new Promise<void>((resolve) => settleWaiters.push({ left: work, resolve }));
  };
  const whenQuietSettled = () => {
    const settled = whenAllSettled(new Set(quietly.keys()));
    // (begun, some track more)
    for (const hurry of [...quietly.values()]) hurry?.();
    return settled;
  };
  const whenNonePending = () =>
    pending.size === 0 ? Promise.resolve() : new Promise<void>((resolve) => waiters.push(resolve));

  return {
    track: <T>(
      promise: Promise<T>,
      label: string,
      { holdsFrames = true, quiet = false, hurry, compiles = false }: PendingWorkOptions = {},
    ) => {
      const work = quiet ? quietly : pending;
      if (quiet) quietly.set(promise, hurry);
      else {
        pending.set(promise, holdsFrames);
        if (compiles) compiling.add(promise);
        trackedCount += 1;
        recent.push(label);
        if (recent.length > RecentLabelCount) recent.shift();
      }
      const done = () => {
        if (!work.delete(promise)) return;
        compiling.delete(promise);
        if (settleWaiters.length > 0) {
          settleWaiters = settleWaiters.filter((w) => {
            w.left.delete(promise);
            if (w.left.size > 0) return true;
            w.resolve();
            return false;
          });
        }
        if (quiet) return;
        settled.next();
        if (pending.size === 0) release();
      };
      promise.then(done, (e) => {
        // not when forgotten (`clear`): failing with the context, e.g. reads of a released device
        if (work.has(promise)) console.error(`'${label}' failed`, e);
        done();
      });
      return promise;
    },
    isReady: () => pending.size === 0,
    get trackedCount() {
      return trackedCount;
    },
    trackedSince: (count: number) => recent.slice(Math.max(0, recent.length - (trackedCount - count))),
    whenReady: () => (quietly.size === 0 ? whenNonePending() : whenQuietSettled().then(whenNonePending)),
    whenSettled: () => {
      const holding = new Set<Promise<unknown>>();
      for (const [promise, holdsFrames] of pending) if (holdsFrames) holding.add(promise);
      return whenAllSettled(holding);
    },
    whenCompiled: () => whenAllSettled(new Set(compiling)),
    get isCompiling() {
      return compiling.size > 0;
    },
    whenQuietSettled,
    settled,
    clear: () => {
      pending.clear();
      compiling.clear();
      quietly.clear();
      // forgotten work may never settle
      const w = settleWaiters;
      settleWaiters = [];
      for (const { resolve } of w) resolve();
      release();
    },
  };
}

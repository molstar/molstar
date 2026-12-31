/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author Alexander Rose <alexander.rose@weirdbyte.de>
 */

import { afterEach, beforeEach, describe, expect, it, vi } from 'vitest';
import type { CompileJob } from '@molstar/graphics/gl/compile-job';
import { createIdlePrecompile, IdleRestMs, MaxIdleCompileCount, MaxIdleCompiles } from '../idle-precompile.js';

/** idle callbacks run by hand, with the time left given */
function stubIdle() {
  const callbacks = new Map<number, (d: { timeRemaining(): number; didTimeout: boolean }) => void>();
  let id = 0;
  vi.stubGlobal('requestIdleCallback', (cb: (d: { timeRemaining(): number; didTimeout: boolean }) => void) => {
    callbacks.set(++id, cb);
    return id;
  });
  vi.stubGlobal('cancelIdleCallback', (handle: number) => callbacks.delete(handle));
  return {
    callbacks,
    slice: (remaining = 50) => {
      const run = [...callbacks.values()];
      callbacks.clear();
      for (const cb of run) cb({ timeRemaining: () => remaining, didTimeout: false });
    },
  };
}

function createJobs(count: number) {
  const settle: (() => void)[] = [];
  const jobs = Array.from({ length: count }, (_, i) => {
    const job = {
      label: `job ${i}`,
      start: vi.fn(() => new Promise<void>((resolve) => settle.push(resolve))),
      drop: vi.fn(),
    } satisfies CompileJob;
    return job;
  });
  const started = () => jobs.filter((j) => j.start.mock.calls.length > 0).length;
  /** the oldest compile in flight done */
  const finish = async () => {
    settle.shift()!();
    await Promise.resolve();
    await Promise.resolve();
  };
  return { jobs, started, finish };
}

describe('compiling at rest', () => {
  beforeEach(() => void vi.useFakeTimers());
  afterEach(() => {
    vi.useRealTimers();
    vi.unstubAllGlobals();
  });

  it('begins after a rest, a few at a time, the next as one is done, and ends', async () => {
    const idle = stubIdle();
    const { jobs, started, finish } = createJobs(5);
    const plan = vi.fn(() => jobs);
    const precompile = createIdlePrecompile({ isAtRest: () => true, getPlans: () => [plan] });
    precompile.restart();
    expect(idle.callbacks.size).toBe(0);
    vi.advanceTimersByTime(IdleRestMs);
    expect(plan).not.toHaveBeenCalled();
    idle.slice();
    expect(plan).toHaveBeenCalledTimes(1);
    expect(started()).toBe(MaxIdleCompiles);
    // none scheduled while those in flight are at the limit
    expect(idle.callbacks.size).toBe(0);
    for (let i = MaxIdleCompiles + 1; i <= jobs.length; ++i) {
      await finish();
      idle.slice();
      expect(started()).toBe(i);
    }
    await finish();
    await finish();
    idle.slice();
    idle.slice();
    expect(idle.callbacks.size).toBe(0);
    expect(vi.getTimerCount()).toBe(0);
  });

  it('waits while the canvas is not at rest, also between two compiles', async () => {
    const idle = stubIdle();
    const { jobs, started, finish } = createJobs(3);
    let atRest = false;
    const plan = vi.fn(() => jobs);
    const precompile = createIdlePrecompile({ isAtRest: () => atRest, getPlans: () => [plan] });
    precompile.restart();
    vi.advanceTimersByTime(IdleRestMs);
    idle.slice();
    expect(plan).not.toHaveBeenCalled();
    atRest = true;
    vi.advanceTimersByTime(IdleRestMs);
    idle.slice();
    expect(started()).toBe(2);
    atRest = false;
    await finish();
    idle.slice();
    expect(started()).toBe(2);
    atRest = true;
    vi.advanceTimersByTime(IdleRestMs);
    idle.slice();
    expect(started()).toBe(3);
  });

  it('plans the others where one fails', async () => {
    const idle = stubIdle();
    const error = vi.spyOn(console, 'error').mockImplementation(() => {});
    const { jobs, started } = createJobs(1);
    const fail = () => {
      throw new Error('test');
    };
    const precompile = createIdlePrecompile({ isAtRest: () => true, getPlans: () => [fail, () => jobs] });
    precompile.restart();
    vi.advanceTimersByTime(IdleRestMs);
    idle.slice();
    expect(error).toHaveBeenCalledTimes(1);
    idle.slice();
    expect(started()).toBe(1);
    error.mockRestore();
  });

  it('plans a candidate a slice, none where little idle time is left', async () => {
    const idle = stubIdle();
    const plans = [vi.fn(() => []), vi.fn(() => []), vi.fn(() => [])];
    const precompile = createIdlePrecompile({ isAtRest: () => true, getPlans: () => plans });
    precompile.restart();
    vi.advanceTimersByTime(IdleRestMs);
    const planned = () => plans.filter((p) => p.mock.calls.length > 0).length;
    idle.slice(1);
    expect(planned()).toBe(0);
    for (let i = 1; i <= 3; ++i) {
      idle.slice();
      expect(planned()).toBe(i);
    }
    idle.slice();
    expect(idle.callbacks.size).toBe(0);
  });

  it('drops what waits and plans anew when restarted, and nothing more once stopped', async () => {
    const idle = stubIdle();
    const first = createJobs(4);
    const second = createJobs(1);
    let current = first.jobs;
    const precompile = createIdlePrecompile({ isAtRest: () => true, getPlans: () => [() => current] });
    precompile.restart();
    vi.advanceTimersByTime(IdleRestMs);
    idle.slice();
    current = second.jobs;
    precompile.restart();
    expect(first.jobs.map((j) => j.drop.mock.calls.length)).toEqual([0, 0, 1, 1]);
    vi.advanceTimersByTime(IdleRestMs);
    idle.slice();
    // the first's two are in flight still: the limit is the canvas's
    expect(second.started()).toBe(0);
    await first.finish();
    idle.slice();
    expect(second.started()).toBe(1);

    precompile.restart();
    precompile.stop();
    vi.advanceTimersByTime(IdleRestMs);
    expect(idle.callbacks.size).toBe(0);
    await first.finish();
    expect(idle.callbacks.size).toBe(0);
  });

  it('begins no more than its bound, however often restarted', async () => {
    const idle = stubIdle();
    let begun = 0;
    const job = (): CompileJob => ({
      label: '',
      start: () => {
        begun += 1;
        return Promise.resolve();
      },
      drop: () => {},
    });
    const precompile = createIdlePrecompile({
      isAtRest: () => true,
      getPlans: () => [() => Array.from({ length: 100 }, job)],
    });
    for (let i = 0; i < 5; ++i) {
      precompile.restart();
      vi.advanceTimersByTime(IdleRestMs);
      for (let k = 0; k < 200 && idle.callbacks.size > 0; ++k) {
        idle.slice();
        await Promise.resolve();
        await Promise.resolve();
      }
    }
    expect(begun).toBe(MaxIdleCompileCount);
  });

  it('does nothing where idle time is unknown', () => {
    vi.stubGlobal('requestIdleCallback', undefined);
    const getPlans = vi.fn(() => []);
    createIdlePrecompile({ isAtRest: () => true, getPlans }).restart();
    expect(vi.getTimerCount()).toBe(0);
    expect(getPlans).not.toHaveBeenCalled();
  });
});

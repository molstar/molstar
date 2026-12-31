/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author Alexander Rose <alexander.rose@weirdbyte.de>
 */

import { describe, expect, it, vi } from 'vitest';
import { Compile } from '../compile-job.js';
import { createPendingWork } from '../pending-work.js';

function create() {
  let resolve!: () => void;
  let reject!: (e: Error) => void;
  const compile = vi.fn(
    () =>
      new Promise<void>((res, rej) => {
        resolve = res;
        reject = rej;
      }),
  );
  const onDrop = vi.fn();
  const job = new Compile('a pipeline', compile, onDrop);
  return { job, compile, onDrop, resolve: () => resolve(), reject: (e: Error) => reject(e) };
}

describe('a compile', () => {
  it('begun in idle time is no pending work: no frame waits for it or is asked for by it', async () => {
    const pending = createPendingWork();
    const settled = vi.fn();
    pending.settled.subscribe(settled);
    const { job, compile, resolve } = create();
    const done = job.start();
    expect(compile).toHaveBeenCalledTimes(1);
    expect(pending.isReady()).toBe(true);
    expect(pending.trackedCount).toBe(0);
    resolve();
    await done;
    expect(settled).not.toHaveBeenCalled();
  });

  it('is pending work once a frame needs it, whether it waited or compiles, and compiles once', async () => {
    for (const started of [false, true]) {
      const pending = createPendingWork();
      const { job, compile, resolve } = create();
      if (started) void job.start();
      job.need(pending);
      job.need(pending);
      expect(compile).toHaveBeenCalledTimes(1);
      expect(pending.trackedCount).toBe(1);
      expect(pending.isReady()).toBe(false);
      const ready = pending.whenReady();
      resolve();
      await ready;
      expect(pending.isReady()).toBe(true);
      // the idle time's start of one a frame took finds it done
      await job.start();
      expect(compile).toHaveBeenCalledTimes(1);
    }
  });

  it('is dropped only where it has not begun, and never begins then', async () => {
    const waiting = create();
    waiting.job.drop();
    waiting.job.drop();
    expect(waiting.onDrop).toHaveBeenCalledTimes(1);
    await waiting.job.start();
    expect(waiting.compile).not.toHaveBeenCalled();

    const begun = create();
    void begun.job.start();
    begun.job.drop();
    expect(begun.onDrop).not.toHaveBeenCalled();
  });

  it('reports a failure once, by who waits for it', async () => {
    const error = vi.spyOn(console, 'error').mockImplementation(() => {});
    const idle = create();
    const done = idle.job.start();
    idle.reject(new Error('no'));
    await done;
    expect(error).toHaveBeenCalledTimes(1);

    error.mockClear();
    const pending = createPendingWork();
    const needed = create();
    const started = needed.job.start();
    needed.job.need(pending);
    needed.reject(new Error('no'));
    await started;
    await pending.whenReady();
    expect(error).toHaveBeenCalledTimes(1);
  });
});

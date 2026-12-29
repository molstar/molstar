/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author Alexander Rose <alexander.rose@weirdbyte.de>
 */

import { describe, expect, it, vi } from 'vitest';
import { createPendingWork } from '../pending-work.js';

function deferred() {
  let resolve!: () => void;
  let reject!: (e: unknown) => void;
  const promise = new Promise<void>((res, rej) => {
    resolve = res;
    reject = rej;
  });
  return { promise, resolve, reject };
}

describe('pending work', () => {
  it('is ready without tracked work', async () => {
    const pending = createPendingWork();
    expect(pending.isReady()).toBe(true);
    await expect(pending.whenReady()).resolves.toBeUndefined();
  });

  it('waits for all tracked work, including work tracked while waiting', async () => {
    const pending = createPendingWork();
    const a = deferred();
    const b = deferred();
    pending.track(a.promise, 'a');
    let ready = false;
    const waiting = pending.whenReady().then(() => {
      ready = true;
    });

    pending.track(b.promise, 'b');
    a.resolve();
    await a.promise;
    await Promise.resolve();
    expect(ready).toBe(false);
    expect(pending.isReady()).toBe(false);

    b.resolve();
    await waiting;
    expect(ready).toBe(true);
    expect(pending.isReady()).toBe(true);
  });

  it('emits settled per tracked promise', async () => {
    const pending = createPendingWork();
    let count = 0;
    pending.settled.subscribe(() => count++);
    const a = deferred();
    const b = deferred();
    pending.track(a.promise, 'a');
    pending.track(b.promise, 'b');
    a.resolve();
    b.resolve();
    await pending.whenReady();
    expect(count).toBe(2);
  });

  it('reports rejections and keeps going', async () => {
    const error = vi.spyOn(console, 'error').mockImplementation(() => {});
    const pending = createPendingWork();
    const a = deferred();
    pending.track(a.promise, 'a').catch(() => {});
    a.reject(new Error('failed'));
    await pending.whenReady();
    expect(pending.isReady()).toBe(true);
    expect(error).toHaveBeenCalledWith("'a' failed", expect.any(Error));
    error.mockRestore();
  });

  it('does not report rejections of forgotten work', async () => {
    const error = vi.spyOn(console, 'error').mockImplementation(() => {});
    const pending = createPendingWork();
    const a = deferred();
    const tracked = pending.track(a.promise, 'a').catch(() => {});
    // e.g. reads failing with a released device
    pending.clear();
    a.reject(new Error('failed'));
    await tracked;
    expect(error).not.toHaveBeenCalled();
    error.mockRestore();
  });

  it('counts tracked work, also after it settled', async () => {
    const pending = createPendingWork();
    expect(pending.trackedCount).toBe(0);
    const a = deferred();
    pending.track(a.promise, 'a');
    a.resolve();
    await pending.whenReady();
    expect(pending.isReady()).toBe(true);
    expect(pending.trackedCount).toBe(1);
  });

  it('releases waiters on clear', async () => {
    const pending = createPendingWork();
    pending.track(new Promise(() => {}), 'never');
    const waiting = pending.whenReady();
    pending.clear();
    await expect(waiting).resolves.toBeUndefined();
    expect(pending.isReady()).toBe(true);
  });

  it('holds no frame (whenSettled) for work that they can be drawn without, but whoever waits for all', async () => {
    const pending = createPendingWork();
    const [image, pipeline] = [deferred(), deferred()];
    pending.track(image.promise, 'image', { holdsFrames: false });
    await expect(pending.whenSettled()).resolves.toBeUndefined();
    pending.track(pipeline.promise, 'pipeline');
    const settled = pending.whenSettled();
    pipeline.resolve();
    await settled;
    expect(pending.isReady()).toBe(false);
    let done = false;
    const ready = pending.whenReady().then(() => (done = true));
    await Promise.resolve();
    expect(done).toBe(false);
    image.resolve();
    await ready;
  });

  it('settles the work pending now (whenSettled), not what is tracked after; also on clear', async () => {
    const pending = createPendingWork();
    await expect(pending.whenSettled()).resolves.toBeUndefined();
    const a = deferred();
    pending.track(a.promise, 'a');
    const settled = pending.whenSettled();
    // tracked after the call: not waited for
    pending.track(new Promise(() => {}), 'later');
    let done = false;
    void settled.then(() => (done = true));
    await Promise.resolve();
    expect(done).toBe(false);
    a.resolve();
    await settled;
    expect(pending.isReady()).toBe(false);
    // what never settles: released by clear
    const waiting = pending.whenSettled();
    pending.clear();
    await expect(waiting).resolves.toBeUndefined();
  });
});

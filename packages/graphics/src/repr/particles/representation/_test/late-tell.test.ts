/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author Alexander Rose <alexander.rose@weirdbyte.de>
 */

import { afterEach, beforeEach, describe, expect, it, vi } from 'vitest';
import type { GraphicsContext } from '@molstar/graphics/gl/context';
import { createPendingWork } from '@molstar/graphics/gl/pending-work';
import { MergedWantsTimes } from '@molstar/graphics/gl/renderable/merged-wants';
import { createLateTell } from '../target/late-tell.js';

beforeEach(() => void vi.useFakeTimers({ toFake: ['setTimeout', 'clearTimeout'] }));
afterEach(() => void vi.useRealTimers());

function create() {
  const pending = createPendingWork();
  const tell = vi.fn();
  const late = createLateTell(() => ({ resources: { pending } }) as unknown as GraphicsContext, tell);
  return { pending, tell, late };
}

describe('a view told late', () => {
  it('is told once, a while after the first not told', () => {
    const { tell, late } = create();
    late.soon();
    vi.advanceTimersByTime(MergedWantsTimes.retellMs - 1);
    late.soon();
    expect(tell).not.toHaveBeenCalled();
    vi.advanceTimersByTime(1);
    expect(tell).toHaveBeenCalledTimes(1);
    vi.advanceTimersByTime(10 * MergedWantsTimes.retellMs);
    expect(tell).toHaveBeenCalledTimes(1);
  });

  it('is told at once where the pending work is waited for, with what that asks for; no frame waits for it', async () => {
    const { pending, tell, late } = create();
    let make = () => {};
    tell.mockImplementation(() => void pending.track(new Promise<void>((resolve) => (make = resolve)), 'a level'));
    late.soon();
    expect(pending.isReady()).toBe(true);
    await pending.whenSettled();
    expect(tell).not.toHaveBeenCalled();
    let ready = false;
    const whenReady = pending.whenReady().then(() => void (ready = true));
    expect(tell).toHaveBeenCalledTimes(1);
    await vi.advanceTimersByTimeAsync(0);
    expect(ready).toBe(false);
    make();
    await whenReady;
    // not told again by its timer; a still view is at rest
    expect(vi.getTimerCount()).toBe(0);
    await pending.whenReady();
    expect(tell).toHaveBeenCalledTimes(1);
  });

  it.each(['cleared', 'its work forgotten'])('holds nobody back once %s', async (what) => {
    const { pending, tell, late } = create();
    late.soon();
    if (what === 'cleared') {
      late.clear();
      expect(vi.getTimerCount()).toBe(0);
    } else pending.clear();
    await pending.whenReady();
    expect(tell).not.toHaveBeenCalled();
    // another view after it
    late.soon();
    vi.advanceTimersByTime(MergedWantsTimes.retellMs);
    expect(tell).toHaveBeenCalledTimes(1);
  });

  it('needs no graphics', () => {
    const tell = vi.fn();
    createLateTell(() => undefined, tell).soon();
    vi.advanceTimersByTime(MergedWantsTimes.retellMs);
    expect(tell).toHaveBeenCalledTimes(1);
  });
});

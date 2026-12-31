/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author Alexander Rose <alexander.rose@weirdbyte.de>
 */

import { beforeEach, describe, expect, it, vi } from 'vitest';
import { now } from '@molstar/core/util/now';
import type { GraphicsContext } from '@molstar/graphics/gl/context';
import { UnfinishedFrames } from '../unfinished-frames.js';

/** A GPU that ends the frames sent when told to, in order; `silent` one that cannot be asked */
function createGpu(silent = false) {
  const sent: (() => void)[] = [];
  const watchGpuCommands = () => new Promise<void>((resolve) => void sent.push(resolve));
  const end = async () => {
    sent.shift()!();
    await Promise.resolve().then(() => {});
  };
  return { graphics: (silent ? {} : { watchGpuCommands }) as GraphicsContext, end };
}

describe('unfinished frames', () => {
  beforeEach(() => {
    vi.useFakeTimers({ toFake: ['hrtime', 'performance'], now: 1000 });
  });

  it('are those sent that the GPU did not end', async () => {
    const { graphics, end } = createGpu();
    const frames = new UnfinishedFrames();
    expect(frames.reaches(1)).toBe(false);
    frames.add(graphics, now());
    expect([frames.reaches(1), frames.reaches(2)]).toEqual([true, false]);
    frames.add(graphics, now());
    expect(frames.reaches(2)).toBe(true);
    await end();
    expect([frames.reaches(1), frames.reaches(2)]).toEqual([true, false]);
    await end();
    expect(frames.count).toBe(0);
  });

  it('are timed from their start, or from the end of the one they waited for', async () => {
    const { graphics, end } = createGpu();
    const frames = new UnfinishedFrames();
    const alone = vi.fn();
    const second = vi.fn();
    frames.add(graphics, now(), alone);
    vi.advanceTimersByTime(10);
    frames.add(graphics, now(), second);
    vi.advanceTimersByTime(5);
    await end();
    vi.advanceTimersByTime(30);
    await end();
    expect(alone).toHaveBeenCalledExactlyOnceWith(expect.closeTo(15), true);
    expect(second).toHaveBeenCalledExactlyOnceWith(expect.closeTo(30), false);
  });

  it('are not timed where the GPU could not be asked', async () => {
    const graphics = { watchGpuCommands: () => Promise.reject(new Error('in a frame')) } as unknown as GraphicsContext;
    const frames = new UnfinishedFrames();
    const time = vi.fn();
    frames.add(graphics, now(), time);
    expect(frames.count).toBe(1);
    await Promise.resolve().then(() => {});
    expect(frames.count).toBe(0);
    expect(time).not.toHaveBeenCalled();
  });

  it('do not hold a canvas for good, nor one with another context', async () => {
    const { graphics, end } = createGpu();
    const frames = new UnfinishedFrames();
    frames.add(graphics, now());
    vi.advanceTimersByTime(900);
    expect(frames.reaches(1)).toBe(true);
    vi.advanceTimersByTime(200);
    expect(frames.reaches(1)).toBe(false);

    const time = vi.fn();
    frames.clear();
    frames.add(graphics, now(), time);
    // the old context's, of before
    await end();
    expect(frames.count).toBe(1);
    await end();
    expect(frames.count).toBe(0);
    expect(time).toHaveBeenCalledOnce();
  });

  it('are timed from one to the next where the GPU does not tell, but not over a wait', () => {
    const { graphics } = createGpu(true);
    const frames = new UnfinishedFrames();
    const time = vi.fn();
    frames.add(graphics, now(), time);
    expect(frames.reaches(1)).toBe(false);
    vi.advanceTimersByTime(20);
    frames.add(graphics, now(), time);
    expect(time).toHaveBeenCalledOnce();
    expect(time.mock.calls[0][0]).toBeCloseTo(20);
    frames.leaveOut();
    vi.advanceTimersByTime(500);
    frames.add(graphics, now(), time);
    expect(time).toHaveBeenCalledOnce();
  });
});

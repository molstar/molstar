/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

// The page's paint (dom §3), on a host of the test's: a frame, then a task; given up; none in a hidden tab.

import { afterEach, beforeEach, describe, expect, it, vi } from 'vitest';
import { DomHost } from '../host.js';
import { pagePainted } from '../painted.js';

const own = { ...DomHost };
let frames: ((t: number) => void)[];
beforeEach(() => {
  vi.useFakeTimers();
  frames = [];
  DomHost.requestAnimationFrame = (fn) => void frames.push(fn);
});
afterEach(() => {
  Object.assign(DomHost, own);
  vi.useRealTimers();
  vi.unstubAllGlobals();
});

const watch = () => {
  let done = false;
  void pagePainted()!.then(() => (done = true));
  return async (ms: number) => {
    await vi.advanceTimersByTimeAsync(ms);
    return done;
  };
};

describe('pagePainted', () => {
  it('ends in the task after the next frame; without a frame, after 100 ms', async () => {
    vi.stubGlobal('document', { hidden: false });
    const after = watch();
    expect(await after(50)).toBe(false);
    frames[0](0);
    expect(await after(0)).toBe(true);
    expect(vi.getTimerCount()).toBe(0);
    const never = watch();
    expect(await never(99)).toBe(false);
    expect(await never(1)).toBe(true);
  });

  it('is nothing to wait for in a hidden tab, or without a page', () => {
    vi.stubGlobal('document', undefined);
    expect(pagePainted()).toBeUndefined();
    vi.stubGlobal('document', { hidden: true });
    expect(pagePainted()).toBeUndefined();
    expect(frames).toEqual([]);
  });
});

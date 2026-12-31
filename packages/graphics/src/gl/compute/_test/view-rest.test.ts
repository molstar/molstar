/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author Alexander Rose <alexander.rose@weirdbyte.de>
 */

import { afterEach, beforeEach, describe, expect, it, vi } from 'vitest';
import { createViewRest, ViewRestTimes } from '../view-rest.js';

describe('a view at rest', () => {
  const { restMs } = ViewRestTimes;
  beforeEach(() => void vi.useFakeTimers({ toFake: ['setTimeout', 'clearTimeout', 'performance', 'hrtime'] }));
  afterEach(() => void vi.useRealTimers());

  it('is told once, a while after the last cull', () => {
    const run = vi.fn();
    const rest = createViewRest(run);
    // culled every frame, for longer than the while
    for (let i = 0; i < 20; ++i) {
      rest.note();
      expect(vi.getTimerCount()).toBe(1);
      vi.advanceTimersByTime(16);
    }
    expect(run).not.toHaveBeenCalled();
    vi.advanceTimersByTime(restMs - 17);
    expect(run).not.toHaveBeenCalled();
    vi.advanceTimersByTime(2);
    expect(run).toHaveBeenCalledTimes(1);
    vi.advanceTimersByTime(10 * restMs);
    expect(run).toHaveBeenCalledTimes(1);
    // culled again
    rest.note();
    vi.advanceTimersByTime(restMs + 1);
    expect(run).toHaveBeenCalledTimes(2);
  });

  it('is not told once destroyed', () => {
    const run = vi.fn();
    const rest = createViewRest(run);
    rest.note();
    rest.destroy();
    vi.advanceTimersByTime(2 * restMs);
    expect(run).not.toHaveBeenCalled();
  });
});

/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author Alexander Rose <alexander.rose@weirdbyte.de>
 */

import { describe, expect, it, vi } from 'vitest';
import { now } from '@molstar/core/util/now';
import { until } from '@molstar/test-harness/wait';
import { stepClock } from './step-clock.js';

describe('stepClock', () => {
  it('moves every clock on as told alone, from the time it was', async () => {
    const before = [now(), performance.now(), Date.now()];
    const clock = stepClock();
    try {
      const read = () => [now(), performance.now(), Date.now()];
      const from = read();
      from.forEach((t, i) => expect(t).toBeGreaterThanOrEqual(before[i] - 1));
      await new Promise((resolve) => setImmediate(resolve));
      expect(read()).toEqual(from);
      await clock.pass(2500);
      read().forEach((t, i) => expect(t - from[i]).toBeCloseTo(2500, 3));
    } finally {
      await clock.stop();
    }
  });

  it('runs a timer once its time passed, one of no delay in the next turn', async () => {
    const clock = stepClock();
    const ran: string[] = [];
    try {
      setTimeout(() => ran.push('late'), 100);
      setTimeout(() => {
        ran.push('early');
        // set as another runs: in the next turn too
        setTimeout(() => ran.push('at once'));
      }, 50);
      clearTimeout(setTimeout(() => ran.push('cleared'), 0));
      clearTimeout(setTimeout(() => ran.push('cleared'), 10));
      await clock.pass(99);
      expect(ran).toEqual(['early', 'at once']);
      await clock.pass(1);
      expect(ran).toEqual(['early', 'at once', 'late']);
    } finally {
      await clock.stop();
    }
  });

  it('runs what is left as it stops, and leaves the budget of `until` real', async () => {
    const clock = stepClock();
    let left = false;
    setTimeout(() => (left = true), 5000);
    await expect(until(() => false, { timeout: 5, message: 'spent' })).rejects.toThrow('spent');
    expect(left).toBe(false);
    await clock.stop();
    expect(left).toBe(true);
    const at = performance.now();
    await new Promise((resolve) => setTimeout(resolve, 2));
    expect(performance.now()).toBeGreaterThan(at);
  });

  it('fails as it stops where a timer sets itself again each time, in real time all the same', async () => {
    const clock = stepClock();
    const again = () => void setTimeout(again, 10);
    again();
    await expect(clock.stop()).rejects.toThrow('1 timers left');
    expect(vi.isFakeTimers()).toBe(false);
  });
});

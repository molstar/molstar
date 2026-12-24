/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author Alexander Rose <alexander.rose@weirdbyte.de>
 */

import { afterEach, beforeEach, describe, expect, it, vi } from 'vitest';
import type { ComputeContext } from '@molstar/graphics/gl/compute';
import { joinComputeBatch } from '@molstar/graphics/gl/compute/batch';
import { createRetired, createTargetBatches, TargetBatchTimes } from '../target/target-batches.js';

const busy = (ms: number) => {
  const end = performance.now() + ms;
  while (performance.now() < end);
};

describe("a list's targets made in batches", () => {
  it('starts as many as a batch holds together, each finished in order', async () => {
    const compute = {} as ComputeContext;
    const batches = createTargetBatches(compute, 4);
    const sizes: number[] = [];
    const finished: number[] = [];
    const since = performance.now();
    for (let i = 0; i < 10; ++i) {
      await batches.add(
        async () => {
          sizes.push((await joinComputeBatch(compute)!.wait()).size);
          await batches.turn();
        },
        () => finished.push(i),
      );
    }
    await batches.flush();
    // (fewer a batch on a machine so slow that a turn's time is over before)
    expect(sizes.length).toBe(10);
    expect(Math.max(...sizes)).toBeLessThanOrEqual(4);
    if (performance.now() - since < TargetBatchTimes.turnMs) expect(sizes).toEqual([4, 4, 4, 4, 4, 4, 4, 4, 2, 2]);
    expect(finished).toEqual([0, 1, 2, 3, 4, 5, 6, 7, 8, 9]);
    // no batch left open
    expect(joinComputeBatch(compute)).toBe(undefined);
  });

  it('lets the event loop go on between the targets, the work of one after that of another', async () => {
    const batches = createTargetBatches({} as ComputeContext, 100);
    const order: number[] = [];
    const at: number[] = [];
    let ticks = 0;
    let ended = false;
    const tick = () => {
      ticks += 1;
      if (!ended) setImmediate(tick);
    };
    setImmediate(tick);
    for (let i = 0; i < 3; ++i) {
      await batches.add(
        async () => {
          await batches.turn();
          order.push(i);
          at.push(ticks);
          busy(TargetBatchTimes.turnMs + 1);
        },
        () => {},
      );
    }
    await batches.flush();
    ended = true;
    expect(order).toEqual([0, 1, 2]);
    expect(at[1]).toBeGreaterThan(at[0]);
    expect(at[2]).toBeGreaterThan(at[1]);
  });

  it('lets the event loop go on between targets made one by one, once a turn is over, without compute too', async () => {
    const batches = createTargetBatches(undefined, 4);
    let ticks = 0;
    setImmediate(() => (ticks += 1));
    await batches.step();
    expect(ticks).toBe(0);
    busy(TargetBatchTimes.turnMs + 1);
    await batches.step();
    expect(ticks).toBe(1);
    // nothing started in a batch: one by one, none opened
    const finished: number[] = [];
    await batches.add(
      async () => {},
      () => finished.push(1),
    );
    await batches.flush();
    expect(finished).toEqual([1]);
  });

  it('settles every target before it throws what one failed with', async () => {
    const compute = {} as ComputeContext;
    const batches = createTargetBatches(compute, 100);
    let other = false;
    const add = async () => {
      await batches.add(
        () => Promise.reject(new Error('failed')),
        () => {},
      );
      await batches.add(
        async () => {
          await joinComputeBatch(compute)!.wait();
          other = true;
        },
        () => {},
      );
      await batches.flush();
    };
    await expect(add()).rejects.toThrow('failed');
    expect(other).toBe(true);
    await batches.dispose();
    expect(joinComputeBatch(compute)).toBe(undefined);
  });
});

describe('what an update replaced', () => {
  beforeEach(() => {
    vi.useFakeTimers();
  });
  afterEach(() => {
    vi.useRealTimers();
  });

  it('is returned once the new objects are drawn, however long after the update', () => {
    const returned: string[] = [];
    const retired = createRetired<string>((g) => returned.push(g));
    retired.setDrawn(true);
    expect(retired.taken()).toBe(undefined);
    retired.add('a');
    retired.release();
    vi.advanceTimersByTime(100 * TargetBatchTimes.retiredMs);
    expect(returned).toEqual([]);
    const drawn = retired.taken()!;
    // an update done between the objects taken and drawn: what it replaced is drawn then
    retired.add('b');
    retired.release();
    // one running
    retired.add('c');
    drawn();
    vi.advanceTimersByTime(100 * TargetBatchTimes.retiredMs);
    expect(returned).toEqual(['a']);
    retired.taken()!();
    vi.advanceTimersByTime(0);
    expect(returned).toEqual(['a', 'b']);
    // all with the representation, and what is added after it at once
    retired.dispose();
    expect(returned).toEqual(['a', 'b', 'c']);
    retired.add('d');
    expect(returned).toEqual(['a', 'b', 'c', 'd']);
  });

  it('is returned a while after where nothing tells it is drawn, an update after it not putting it off', () => {
    const returned: string[] = [];
    const retired = createRetired<string>((g) => returned.push(g));
    retired.add('a');
    vi.advanceTimersByTime(10 * TargetBatchTimes.retiredMs);
    expect(returned).toEqual([]);
    retired.release();
    vi.advanceTimersByTime(TargetBatchTimes.retiredMs - 1);
    retired.release();
    expect(returned).toEqual([]);
    vi.advanceTimersByTime(2);
    expect(returned).toEqual(['a']);
    // no longer drawn (taken out), told nothing more
    retired.setDrawn(true);
    retired.add('b');
    retired.release();
    vi.advanceTimersByTime(10 * TargetBatchTimes.retiredMs);
    expect(returned).toEqual(['a']);
    retired.setDrawn(false);
    vi.advanceTimersByTime(TargetBatchTimes.retiredMs + 1);
    expect(returned).toEqual(['a', 'b']);
  });

  it('is returned in turns, one a turn at least', () => {
    const { turnMs } = TargetBatchTimes;
    TargetBatchTimes.turnMs = 0;
    try {
      const returned: number[] = [];
      const retired = createRetired<number>((g) => returned.push(g));
      for (let i = 0; i < 3; ++i) retired.add(i);
      retired.release();
      vi.advanceTimersToNextTimer();
      vi.advanceTimersToNextTimer();
      expect(returned.length).toBe(1);
      vi.runAllTimers();
      expect(returned.length).toBe(3);
    } finally {
      TargetBatchTimes.turnMs = turnMs;
    }
  });
});

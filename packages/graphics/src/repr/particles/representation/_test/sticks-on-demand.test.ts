/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author Alexander Rose <alexander.rose@weirdbyte.de>
 */

import type { RuntimeContext } from '@molstar/core/task';
import { afterEach, beforeEach, describe, expect, it, vi } from 'vitest';
import { createSticksOnDemand, SticksTimes } from '../target/sticks-on-demand.js';

const Bytes = 100;
// the scheduler's is not a faked one
const immediate = setImmediate;

function setup(options: { memory?: number; make?: (id: number) => Promise<string | undefined> } = {}) {
  const log: number[][] = [];
  const state = { retells: 0, memory: options.memory ?? 0, live: true, targets: new Set([1, 2, 3, 4, 5]) };
  const sticks = createSticksOnDemand<string>({
    canMake: (id) => state.targets.has(id),
    make: options.make ?? (async (id) => `sticks ${id}`),
    commit: (ids) => log.push([...ids]),
    getBytes: () => Bytes,
    getMemory: () => state.memory,
    retell: () => {
      state.retells += 1;
    },
    run: (turn) => turn({} as RuntimeContext),
    isLive: () => state.live,
  });
  return { sticks, state, log };
}

describe('sticks made on demand', () => {
  beforeEach(() => {
    vi.useFakeTimers();
  });
  afterEach(() => {
    vi.useRealTimers();
  });
  async function pass(ms: number) {
    for (let i = 0; i < 20; ++i) await new Promise((resolve) => immediate(resolve));
    await vi.advanceTimersByTimeAsync(ms);
    for (let i = 0; i < 20; ++i) await new Promise((resolve) => immediate(resolve));
  }

  it('are made as told, not of a target gone meanwhile, which is asked again', async () => {
    const { sticks, state } = setup();
    state.targets.delete(2);
    sticks.tell([1, 2]);
    await pass(50);
    expect([sticks.has(1), sticks.has(2)]).toEqual([true, false]);
    expect(sticks.whenMade()).toBeUndefined();
    state.targets.add(2);
    sticks.tell([1, 2]);
    await pass(50);
    expect(sticks.getMade()).toEqual([1, 2]);
  });

  it('are drawn a batch at a time, the event loop going on between', async () => {
    const { commit } = SticksTimes;
    SticksTimes.commit = -1;
    const { sticks, log } = setup();
    sticks.tell([1, 2, 3]);
    await sticks.whenMade();
    expect(log).toEqual([[1], [2], [3]]);
    SticksTimes.commit = commit;
  });

  it('over the memory let go the ones not drawn for a while, a still view told once more, not on and on', async () => {
    const { sticks, state } = setup({ memory: 2 * Bytes });
    sticks.tell([1, 2, 3]);
    await pass(400);
    // two objects tell one after the other: neither's are taken for not drawn
    sticks.tell([1]);
    sticks.tell([2, 3]);
    await pass(1400);
    expect(state.retells).toBe(1);
    sticks.tell([1]);
    sticks.tell([2, 3]);
    await pass(10000);
    expect(state.retells).toBe(1);
    expect(sticks.getMade()).toEqual([1, 2, 3]);
    // one out of view
    sticks.tell([2, 3]);
    await pass(1500);
    sticks.tell([2, 3]);
    await pass(400);
    expect(sticks.getMade()).toEqual([2, 3]);
  });

  it('are all made and kept while held, nothing made while the levels are', async () => {
    const { sticks, state } = setup({ memory: Bytes });
    const release = sticks.holdFinest([1, 2, 3]);
    await sticks.whenMade();
    sticks.letGoAll();
    await pass(3000);
    expect(sticks.getMade()).toEqual([1, 2, 3]);
    release();
    expect(state.retells).toBe(1);
    sticks.letGoAll();
    await pass(50);
    expect(sticks.getMade()).toEqual([]);
    sticks.setHeld(true);
    sticks.tell([1]);
    await pass(50);
    expect(sticks.has(1)).toBe(false);
  });

  it('are none of a target whose making fails', async () => {
    const error = vi.spyOn(console, 'error').mockImplementation(() => {});
    const { sticks } = setup({ make: (id) => (id === 1 ? Promise.reject(new Error()) : Promise.resolve('sticks')) });
    sticks.tell([1, 2]);
    await pass(50);
    expect([sticks.has(1), sticks.get(1), sticks.get(2)]).toEqual([true, undefined, 'sticks']);
    // known by an update that makes them again
    expect(sticks.getMade()).toEqual([1, 2]);
    expect(error).toHaveBeenCalledTimes(1);
  });
});

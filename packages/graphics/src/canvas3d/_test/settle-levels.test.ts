/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author Alexander Rose <alexander.rose@weirdbyte.de>
 */

import { describe, expect, it, vi } from 'vitest';
import { settleLevels } from '../helper/settle-levels.js';

describe('settleLevels', () => {
  it('primes again till nothing is left to make', async () => {
    let left = 3;
    const prime = vi.fn(async () => ({ made: left-- > 0 ? Promise.resolve(true) : undefined }));
    const onWait = vi.fn();
    expect(await settleLevels(prime, 1000, onWait)).toBe(true);
    expect(prime).toHaveBeenCalledTimes(4);
    expect(onWait).toHaveBeenCalledTimes(3);
  });

  it('is settled where a wait comes to nothing left to make', async () => {
    let left = 2;
    const prime = vi.fn(async () => ({ made: Promise.resolve(left-- > 0) }));
    expect(await settleLevels(prime, 1000)).toBe(true);
    expect(prime).toHaveBeenCalledTimes(3);
  });

  it('gives up after its time', async () => {
    vi.useFakeTimers();
    const settled = settleLevels(async () => ({ made: new Promise<boolean>(() => {}) }), 1000);
    await vi.advanceTimersByTimeAsync(1000);
    expect(await settled).toBe(false);
  });

  it('waits on while more is made, its time from the last on', async () => {
    vi.useFakeTimers();
    let made = 0;
    const settled = settleLevels(
      async () => ({ made: new Promise<boolean>(() => {}) }),
      1000,
      undefined,
      () => made,
    );
    let done = false;
    void settled.then(() => (done = true));
    for (let i = 0; i < 5; ++i) {
      made += 1;
      await vi.advanceTimersByTimeAsync(1000);
      expect(done).toBe(false);
    }
    await vi.advanceTimersByTimeAsync(1000);
    expect(await settled).toBe(false);
  });

  it('gives up on what always wants more', async () => {
    const prime = vi.fn(async () => ({ made: Promise.resolve(true) }));
    expect(await settleLevels(prime, 60_000)).toBe(false);
    expect(prime.mock.calls.length).toBeLessThan(20);
  });
});

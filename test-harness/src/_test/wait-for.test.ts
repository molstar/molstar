/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

import { afterEach, expect, it, vi } from 'vitest';
import { WaitBudgetMs } from '../wait.js';

// `vitest.waits.ts` (_spec §8): on fake timers, which `vi.waitFor` moves itself
afterEach(() => void vi.useRealTimers());

const waited = async (options?: { timeout: number }) => {
  vi.useFakeTimers();
  const start = Date.now();
  await expect(vi.waitFor(() => expect(false).toBe(true), options)).rejects.toThrow();
  return Date.now() - start;
};

it('`vi.waitFor` waits the harness budget where no time is given, else the time given', async () => {
  // (the fake clock moves an interval at a time)
  expect(await waited()).toBeGreaterThan(WaitBudgetMs * 0.9);
  expect(await waited({ timeout: 200 })).toBeLessThan(1000);
});

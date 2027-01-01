/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 * @author Alexander Rose <alexander.rose@weirdbyte.de>
 */

import { expect, it, vi } from 'vitest';
import { WaitBudgetMs, withWaitBudget } from '../wait.js';

// `vitest.waits.ts` (_spec §8). In real time: `vi.waitFor` ends by it on fake timers too

it('a wait has the harness budget where no time is given', () => {
  expect(withWaitBudget(undefined)).toEqual({ timeout: WaitBudgetMs });
  expect(withWaitBudget({ interval: 5 })).toEqual({ interval: 5, timeout: WaitBudgetMs });
  expect(withWaitBudget({ timeout: 200 })).toEqual({ timeout: 200 });
  expect(withWaitBudget(200)).toBe(200);
});

it('`vi.waitFor` waits past Vitest’s own second where no time is given', { tags: ['medium'] }, async () => {
  const start = performance.now();
  await vi.waitFor(() => expect(performance.now() - start).toBeGreaterThan(1200));
});

it('`vi.waitFor` waits the time given, not the harness budget', async () => {
  const start = performance.now();
  await expect(vi.waitFor(() => expect(false).toBe(true), { timeout: 200 })).rejects.toThrow();
  expect(performance.now() - start).toBeLessThan(WaitBudgetMs);
});

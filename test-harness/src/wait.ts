/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 * @author Alexander Rose <alexander.rose@weirdbyte.de>
 */

// Waiting on a condition (AGENTS.md, Tests; _spec §8): never a fixed sleep or a count of turns. Polls on node's own
// `setImmediate` and reads node's own clock, so fake timers (which replace the globals) neither hold it nor move its
// budget.

import { setImmediate } from 'node:timers/promises';

/** The default budget: sized for a machine running every worker at once, never the time a test expects to take. */
export const WaitBudgetMs = 10_000;

/** What `vi.waitFor` and `vi.waitUntil` are given: a time, or options (`vitest.waits.ts`). */
export type WaitOptions = number | { timeout?: number; interval?: number } | undefined;

/** `options` with the budget where they give no time. */
export const withWaitBudget = (options: WaitOptions): WaitOptions =>
  typeof options === 'number' ? options : { ...options, timeout: options?.timeout ?? WaitBudgetMs };

export interface UntilOptions {
  /** Milliseconds to wait at most (`WaitBudgetMs`). */
  readonly timeout?: number;
  /** Said when the budget runs out and the condition threw nothing. */
  readonly message?: string;
}

const now = () => Number(process.hrtime.bigint() / 1_000_000n);

/**
 * Resolves once `condition` holds: it returns anything but `false`, or an assertion in it no longer throws (so
 * `until(() => expect(x).toBe(1))` and `until(() => x.ready)` both work); async conditions are awaited; it resolves with
 * what the condition returned (`const row = await until(() => find())`). Fails with the
 * last thrown error, or `options.message`, when the budget runs out.
 */
export async function until<T>(
  condition: () => T | Promise<T>,
  options: UntilOptions = {},
): Promise<Exclude<T, false>> {
  const limit = now() + (options.timeout ?? WaitBudgetMs);
  let last: unknown;
  for (;;) {
    try {
      const value = await condition();
      if (value !== false) return value as Exclude<T, false>;
      last = undefined;
    } catch (e) {
      last = e;
    }
    if (now() >= limit) throw last ?? new Error(options.message ?? `The condition did not hold within the budget`);
    await setImmediate();
  }
}

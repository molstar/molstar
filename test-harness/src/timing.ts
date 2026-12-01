/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

// Wall-clock bounds over the lanes (AGENTS.md, Tests; _spec §6): a bounded test is registered once per lane. The quick
// lane runs its checks with no clock read; the heavy lane checks its bounds too and passes when one of a few runs
// holds them, a run slowed by a busy machine running again, setup and all.

import { expect, it } from 'vitest';

/** Runs `f` (awaiting a promise it returns) and checks it took under `ms`; returns what `f` returned. */
export type Within = <T>(ms: number, f: () => T) => T;

/** The quick lane's: the clock is never read. */
const free: Within = (_ms, f) => f();

/** The heavy lane's: the time from the call to `f`'s result (a promise's settling) under `ms`. */
const checked: Within = <T>(ms: number, f: () => T): T => {
  const t0 = performance.now();
  const assertBound = () => expect(performance.now() - t0, `took longer than its ${ms} ms bound`).toBeLessThan(ms);
  const value = f();
  if (!(value instanceof Promise)) {
    assertBound();
    return value;
  }
  return value.then((v) => (assertBound(), v)) as T;
};

/** Whether `within` checks its bounds (the heavy lane's run). */
export const isBounded = (within: Within): boolean => within !== free;

/** Runs of a bounded test in the heavy lane: it passes if one of them holds its bounds. */
export const BoundedTries = 3;

/**
 * Registers `body` for both lanes: as `name` with a free `within`, and as `<name>: within its time bounds` in the heavy
 * lane with a checking one, run up to `tries` times.
 */
export function itWithin(
  name: string,
  body: (within: Within) => unknown,
  timeout?: number,
  options: { readonly tries?: number } = {},
): void {
  const retry = Math.max(0, (options.tries ?? BoundedTries) - 1);
  const lanes = [
    { title: name, settings: { timeout }, within: free },
    { title: `${name}: within its time bounds`, settings: { tags: ['heavy'], timeout, retry }, within: checked },
  ];
  for (const lane of lanes) it(lane.title, lane.settings, () => body(lane.within));
}

/** Milliseconds one call of `f` takes. */
function timeOf(f: () => unknown): number {
  const t0 = performance.now();
  f();
  return performance.now() - t0;
}

/**
 * Checks `b` runs in under `ratio` times what `a` takes, each timed at its best over `rounds` turns that alternate
 * them; a free `within` runs each once, untimed.
 */
export function ratioWithin(within: Within, ratio: number, a: () => unknown, b: () => unknown, rounds = 5): void {
  if (!isBounded(within)) {
    a();
    b();
    return;
  }
  const best = [Number.POSITIVE_INFINITY, Number.POSITIVE_INFINITY];
  const pair = [a, b];
  for (let round = 0; round < rounds; round++) {
    pair.forEach((f, k) => {
      best[k] = Math.min(best[k], timeOf(f));
    });
  }
  const [bestA, bestB] = best;
  const what = `${bestB.toFixed(3)} ms is not under ${ratio}× ${bestA.toFixed(3)} ms (each the best of ${rounds})`;
  expect(bestB, what).toBeLessThan(ratio * bestA);
}

/** `within(ms, f)` held by one of `tries` attempts, else the last attempt's failure; a free `within` calls `f` once. */
export function bestOf<T>(within: Within, ms: number, f: () => T, tries = 3): T {
  if (!isBounded(within)) return f();
  const attempt = (left: number): T => {
    try {
      return within(ms, f);
    } catch (e) {
      if (left <= 1) throw e;
      return attempt(left - 1);
    }
  };
  if (tries < 1) throw new Error('bestOf needs at least one try');
  return attempt(tries);
}

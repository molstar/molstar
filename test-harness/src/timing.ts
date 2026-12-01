/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

// Wall-clock bounds, split over the lanes (AGENTS.md, Tests): a bounded test runs in the quick lane with no clock read,
// its checks alone, and again in the heavy lane with its bounds, the best of a few runs (a run slowed by a burst on a
// busy machine runs again, setup and all).

import { expect, it } from 'vitest';

/** Runs `f` (a promise is awaited) and checks it took under `ms`; returns what `f` returned. */
export type Within = <T>(ms: number, f: () => T) => T;

const unbounded: Within = (_ms, f) => f();

const bounded: Within = <T>(ms: number, f: () => T): T => {
  const start = performance.now();
  const check = () => expect(performance.now() - start, `under ${ms} ms`).toBeLessThan(ms);
  const result = f();
  if (result instanceof Promise) {
    return result.then((value) => {
      check();
      return value;
    }) as T;
  }
  check();
  return result;
};

/** Whether `within` checks its bounds (the heavy lane's run). */
export const isBounded = (within: Within): boolean => within !== unbounded;

/** Runs of a bounded test in the heavy lane: it passes if one of them holds its bounds. */
export const BoundedTries = 3;

/**
 * Registers `body` twice: in the quick lane with an unbounded `within`, and in the heavy lane, as
 * `<name>: within its time bounds`, with a bounded one, run up to `tries` times.
 */
export function itWithin(
  name: string,
  body: (within: Within) => unknown,
  timeout?: number,
  options: { readonly tries?: number } = {},
): void {
  it(name, { timeout }, () => body(unbounded));
  const retry = Math.max(0, (options.tries ?? BoundedTries) - 1);
  it(`${name}: within its time bounds`, { tags: ['heavy'], timeout, retry }, () => body(bounded));
}

const elapsed = (f: () => unknown) => {
  const start = performance.now();
  f();
  return performance.now() - start;
};

/** Checks `b` takes under `ratio` times `a`, the best of `rounds` alternating runs of each; runs each once unbounded. */
export function ratioWithin(within: Within, ratio: number, a: () => unknown, b: () => unknown, rounds = 5): void {
  if (!isBounded(within)) {
    a();
    b();
    return;
  }
  let bestA = Number.POSITIVE_INFINITY;
  let bestB = Number.POSITIVE_INFINITY;
  for (let k = 0; k < rounds; k++) {
    bestA = Math.min(bestA, elapsed(a));
    bestB = Math.min(bestB, elapsed(b));
  }
  expect(bestB, `best ${bestB.toFixed(3)} ms against ${ratio}× ${bestA.toFixed(3)} ms`).toBeLessThan(ratio * bestA);
}

/** `within(ms, f)` held by any of `tries` runs (the last failure thrown); unbounded, `f` once. */
export function bestOf<T>(within: Within, ms: number, f: () => T, tries = 3): T {
  if (!isBounded(within)) return f();
  let failure: unknown;
  for (let k = 0; k < tries; k++) {
    try {
      return within(ms, f);
    } catch (e) {
      failure = e;
    }
  }
  throw failure;
}

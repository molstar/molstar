/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

// The scaling tier: a bulk operation at size n and at `factor` n, its fastest time and its median allocation at each.
// Linear work grows both about `factor` times and passes a band of twice that; quadratic work grows them `factor`²
// times and fails it (`quadraticControl` proves the check can fail).

import { appendFileSync } from 'node:fs';
import { GCProfiler, getHeapStatistics } from 'node:v8';
import { expect } from 'vitest';
import { gainedThrough, usedHeap } from './gc-account.js';

export interface BulkCase<S> {
  /** Builds the state for size `n`, unmeasured. */
  setup(n: number): S;
  /** The measured operation. */
  run(state: S): void;
  /** Checks or frees the state, unmeasured. */
  teardown?(state: S): void;
}

export interface Scaling {
  n: number;
  factor: number;
  /** Fastest run at n and at factor n. */
  ms: [number, number];
  /** Median bytes allocated at n and at factor n. */
  bytes: [number, number];
  timeRatio: number;
  allocRatio: number;
}

export interface AsyncBulkCase<S> {
  setup(n: number): Promise<S> | S;
  run(state: S): Promise<void> | void;
  teardown?(state: S): Promise<void> | void;
}

const heapUsed = () => getHeapStatistics().used_heap_size;

/** Bytes `fn` allocated, collections included. */
export function allocated(fn: () => void): number {
  const profiler = new GCProfiler();
  profiler.start();
  const start = heapUsed();
  fn();
  const end = heapUsed();
  return gainedThrough(start, end, profiler.stop()?.statistics ?? [], usedHeap);
}

/** Bytes allocated while `fn` ran, collections included; other tasks' allocation meanwhile counts too. */
export async function allocatedAsync(fn: () => Promise<void>): Promise<number> {
  const profiler = new GCProfiler();
  profiler.start();
  const start = heapUsed();
  await fn();
  const end = heapUsed();
  return gainedThrough(start, end, profiler.stop()?.statistics ?? [], usedHeap);
}

const median = (xs: readonly number[]) => [...xs].sort((a, b) => a - b)[Math.floor(xs.length / 2)];

function result(
  n: number,
  factor: number,
  a: { ms: number; bytes: number },
  b: { ms: number; bytes: number },
): Scaling {
  return {
    n,
    factor,
    ms: [a.ms, b.ms],
    bytes: [a.bytes, b.bytes],
    timeRatio: b.ms / Math.max(a.ms, 1e-3),
    allocRatio: b.bytes / Math.max(a.bytes, 1),
  };
}

/** `c` at n and at factor n (4), `reps` runs each (5) after a warm run of each. */
export function scaling<S>(c: BulkCase<S>, n: number, options: { factor?: number; reps?: number } = {}): Scaling {
  const factor = options.factor ?? 4;
  const reps = options.reps ?? 5;
  const at = (size: number, runs: number) => {
    const times: number[] = [];
    const bytes: number[] = [];
    for (let k = 0; k < runs; k++) {
      const state = c.setup(size);
      let ms = 0;
      bytes.push(
        allocated(() => {
          const start = performance.now();
          c.run(state);
          ms = performance.now() - start;
        }),
      );
      times.push(ms);
      c.teardown?.(state);
    }
    return { ms: Math.min(...times), bytes: median(bytes) };
  };
  at(n, 1);
  at(factor * n, 1);
  const a = at(n, reps);
  const b = at(factor * n, reps);
  return result(n, factor, a, b);
}

/** `scaling` for an asynchronous case: reps 3; allocation only with `alloc` (otherwise 1 byte at either size). */
export async function scalingAsync<S>(
  c: AsyncBulkCase<S>,
  n: number,
  options: { factor?: number; reps?: number; alloc?: boolean } = {},
): Promise<Scaling> {
  const factor = options.factor ?? 4;
  const reps = options.reps ?? 3;
  const at = async (size: number, runs: number) => {
    let best = Number.POSITIVE_INFINITY;
    const bytes: number[] = [];
    for (let k = 0; k < runs; k++) {
      const state = await c.setup(size);
      let ms = 0;
      const timed = async () => {
        const start = performance.now();
        await c.run(state);
        ms = performance.now() - start;
      };
      if (options.alloc) bytes.push(await allocatedAsync(timed));
      else await timed();
      best = Math.min(best, ms);
      await c.teardown?.(state);
    }
    return { ms: best, bytes: bytes.length ? median(bytes) : 1 };
  };
  await at(n, 1);
  await at(factor * n, 1);
  const a = await at(n, reps);
  const b = await at(factor * n, reps);
  return result(n, factor, a, b);
}

/** Both ratios under `band` (twice the factor). */
export function isLinear(s: Scaling, band = 2 * s.factor): boolean {
  return s.timeRatio < band && s.allocRatio < band;
}

const kb = (bytes: number) => (bytes / 1024).toFixed(0);

/** One line for a report. */
export const describeScaling = (s: Scaling): string =>
  `n ${s.n} → ${s.factor * s.n}: ${s.ms[0].toFixed(2)} → ${s.ms[1].toFixed(2)} ms (×${s.timeRatio.toFixed(1)}), ` +
  `${kb(s.bytes[0])} → ${kb(s.bytes[1])} KB (×${s.allocRatio.toFixed(1)})`;

/** The positive control: a list built by copying it whole for every item, quadratic in time and allocation. */
export const quadraticControl: BulkCase<number> = {
  setup: (n) => n,
  run: (n) => {
    let list: number[] = [];
    for (let i = 0; i < n; i++) list = [...list, i];
    if (list.length !== n) throw new Error('control');
  },
};

/** Asserts `s` is linear (or, for a control, that it is not); appends its line to `SCALING_REPORT` when set. */
export function checkLinear(name: string, s: Scaling, linear = true): void {
  const report = process.env.SCALING_REPORT;
  if (report) appendFileSync(report, `${name} | ${describeScaling(s)}\n`);
  expect(isLinear(s), `${name}: ${describeScaling(s)}`).toBe(linear);
}

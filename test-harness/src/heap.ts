/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

// The heap tier's guards (_spec §7): what a run leaves on the heap once collected around it, and how that grows with the run's
// length. A measured run must see no collection (the heap config fixes a 64 MB young generation, `heapTests` in
// `vitest.mjs`); one that does is run again, and refused the second time. `leak` is the positive control every guard
// runs: a step that keeps one more small object proves the guard can see it.

import { GCProfiler } from 'node:v8';

/** Bytes a guarded run may grow the heap by. */
export const LIMIT = 1 << 20;
/** Bytes the longer run of `heapScaling` may grow the heap by over the shorter. */
export const SCALED_LIMIT = 64 << 10;

/** Looked up once: the heap config exposes it. */
const collect = (globalThis as { gc?: () => void }).gc;

const NoGc = 'Run with --expose-gc (the heap config: pnpm test:heap).';
const Refused = 'GC(s) ran during the measured run, twice: it hides allocation. Make the run shorter.';
const RefusedPattern = /GC\(s\) ran during the measured run/;

function requireGc(): () => void {
  if (!collect) throw new Error(NoGc);
  return collect;
}

/** Heap growth of `body` after a warm call, or the number of collections that spoilt the reading. */
function growthOf(gc: () => void, warm: () => void, body: () => void): { bytes: number; collections: number } {
  gc();
  warm();
  gc();
  gc();
  const profiler = new GCProfiler();
  profiler.start();
  const before = process.memoryUsage().heapUsed;
  body();
  const after = process.memoryUsage().heapUsed;
  const collections = profiler.stop()?.statistics.length ?? 0;
  return { bytes: after - before, collections };
}

/** Bytes the heap grows by over one call of `run`, after a warm call; collected before and after. */
export function heapGrowth(run: () => void): number {
  const gc = requireGc();
  let collections = 0;
  for (let attempt = 0; attempt < 2; attempt++) {
    const g = growthOf(gc, run, run);
    if (g.collections === 0) return g.bytes;
    collections = g.collections;
  }
  throw new Error(`${collections} ${Refused}`);
}

export interface Scaling {
  /** Growth over `n` steps. */
  short: number;
  /** Growth over `4n` steps. */
  long: number;
  /** `long - short`: what a step keeps, three `n` of them (what a run keeps once cancels). */
  scaled: number;
}

/** Heap growth of `n` steps (indices from 0), after a warm pass of the same; undefined if a collection ran. */
function stepsGrowth(gc: () => void, n: number, step: (i: number) => void): number | undefined {
  const steps = () => {
    for (let i = 0; i < n; i++) step(i);
  };
  const g = growthOf(gc, steps, steps);
  return g.collections === 0 ? g.bytes : undefined;
}

/** Heap growth over `n` and over `4n` steps, each after a warm pass. */
export function heapScaling(n: number, step: (i: number) => void): Scaling {
  const gc = requireGc();
  for (let attempt = 0; attempt < 2; attempt++) {
    const short = stepsGrowth(gc, n, step);
    if (short === undefined) continue;
    const long = stepsGrowth(gc, 4 * n, step);
    if (long === undefined) continue;
    return { short, long, scaled: long - short };
  }
  throw new Error(Refused);
}

const kept: object[] = [{}];

/**
 * The control's leak: one object of eight small-integer fields (88 bytes in V8) replaces the previous one, which
 * becomes garbage. Its shape is what `LEAK_BYTES` in `quick.ts` counts on.
 */
export function leak(k: number): void {
  kept[0] = { a: k, b: k, c: k, d: k, e: k, f: k, g: k, h: k };
}

/** Under every limit. */
export const isFlat = (r: Scaling): boolean => r.short < LIMIT && r.long < LIMIT && r.scaled < SCALED_LIMIT;

/** The control of a guard's step: the step, then `leak`. */
export const leaking =
  (step: (i: number) => void) =>
  (i: number): void => {
    step(i);
    leak(i);
  };

/**
 * Whether a guard sees its control: a growth of at least `limit`, a scaling that is not flat, or a run refused for its
 * collections (a leak that filled the young generation was seen too). Any other failure is the guard's own: rethrown.
 */
export function controlCaught(measure: () => Scaling | number, limit = LIMIT): boolean {
  let r: Scaling | number;
  try {
    r = measure();
  } catch (e) {
    if (e instanceof Error && RefusedPattern.test(e.message)) return true;
    throw e;
  }
  return typeof r === 'number' ? r >= limit : !isFlat(r);
}

const kb = (bytes: number) => (bytes / 1024).toFixed(1);

/** One line for a report. */
export const describeScaling = (r: Scaling, n: number): string =>
  `short ${kb(r.short)} KB, long ${kb(r.long)} KB, scaled ${kb(r.scaled)} KB (${(r.scaled / (3 * n)).toFixed(1)} bytes a step)`;

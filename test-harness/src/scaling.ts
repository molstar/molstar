/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

// The scaling tier (_spec §5): a bulk operation timed and weighed at a small size and at `factor` times it. Work that
// grows linearly grows about `factor` times; a band of twice that passes it and fails work that grows `factor`² times.
// Time is the fastest run (noise only adds), allocation the median run.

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

export interface AsyncBulkCase<S> {
  setup(n: number): Promise<S> | S;
  run(state: S): Promise<void> | void;
  teardown?(state: S): Promise<void> | void;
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

/** Counts the heap bytes allocated from its creation to `finish`, collections included. */
class AllocationProbe {
  private readonly profiler = new GCProfiler();
  private readonly start: number;

  constructor() {
    this.profiler.start();
    this.start = getHeapStatistics().used_heap_size;
  }

  finish(): number {
    const end = getHeapStatistics().used_heap_size;
    const collections = this.profiler.stop()?.statistics ?? [];
    return gainedThrough(this.start, end, collections, usedHeap);
  }
}

/** Bytes `fn` allocated, collections included. */
export function allocated(fn: () => void): number {
  const probe = new AllocationProbe();
  fn();
  return probe.finish();
}

/** Bytes allocated while `fn` ran, collections included: what other tasks allocate meanwhile counts too. */
export async function allocatedAsync(fn: () => Promise<void>): Promise<number> {
  const probe = new AllocationProbe();
  await fn();
  return probe.finish();
}

/** The runs a measurement makes: one warm run at each size (not counted), then `reps` at each. */
interface Run {
  /** 0: the small size, 1: the large one. */
  side: 0 | 1;
  size: number;
  counted: boolean;
}

function runsOf(n: number, factor: number, reps: number): Run[] {
  const runs: Run[] = [
    { side: 0, size: n, counted: false },
    { side: 1, size: factor * n, counted: false },
  ];
  for (const side of [0, 1] as const) {
    for (let k = 0; k < reps; k++) runs.push({ side, size: side ? factor * n : n, counted: true });
  }
  return runs;
}

/** What the counted runs of each side read, and the result they make. */
class Tally {
  private readonly ms: [number[], number[]] = [[], []];
  private readonly bytes: [number[], number[]] = [[], []];

  constructor(
    private readonly n: number,
    private readonly factor: number,
  ) {}

  add(run: Run, ms: number, bytes: number | undefined) {
    if (!run.counted) return;
    this.ms[run.side].push(ms);
    if (bytes !== undefined) this.bytes[run.side].push(bytes);
  }

  private fastest(side: 0 | 1) {
    return Math.min(...this.ms[side]);
  }

  /** The median reading (the upper one of an even count); 1 when allocation was not read. */
  private typical(side: 0 | 1) {
    const xs = [...this.bytes[side]].sort((a, b) => a - b);
    return xs.length ? xs[xs.length >> 1] : 1;
  }

  result(): Scaling {
    const ms: [number, number] = [this.fastest(0), this.fastest(1)];
    const bytes: [number, number] = [this.typical(0), this.typical(1)];
    return {
      n: this.n,
      factor: this.factor,
      ms,
      bytes,
      timeRatio: ms[1] / Math.max(ms[0], 1e-3),
      allocRatio: bytes[1] / Math.max(bytes[0], 1),
    };
  }
}

/** `c` at n and at factor n (4), `reps` runs each (5), allocation read on every run. */
export function scaling<S>(c: BulkCase<S>, n: number, options: { factor?: number; reps?: number } = {}): Scaling {
  const tally = new Tally(n, options.factor ?? 4);
  for (const run of runsOf(n, options.factor ?? 4, options.reps ?? 5)) {
    const state = c.setup(run.size);
    let ms = 0;
    const bytes = allocated(() => {
      const t0 = performance.now();
      c.run(state);
      ms = performance.now() - t0;
    });
    tally.add(run, ms, bytes);
    c.teardown?.(state);
  }
  return tally.result();
}

/** `scaling` for an asynchronous case: reps 3, allocation read only with `alloc` (else 1 byte at either size). */
export async function scalingAsync<S>(
  c: AsyncBulkCase<S>,
  n: number,
  options: { factor?: number; reps?: number; alloc?: boolean } = {},
): Promise<Scaling> {
  const tally = new Tally(n, options.factor ?? 4);
  for (const run of runsOf(n, options.factor ?? 4, options.reps ?? 3)) {
    const state = await c.setup(run.size);
    let ms = 0;
    const timed = async () => {
      const t0 = performance.now();
      await c.run(state);
      ms = performance.now() - t0;
    };
    const bytes = options.alloc ? await allocatedAsync(timed) : (await timed(), undefined);
    tally.add(run, ms, bytes);
    await c.teardown?.(state);
  }
  return tally.result();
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

/**
 * The positive control: for every k up to n, a fresh row of k + 1 slots, counted and dropped. Work and garbage grow as
 * n², so the check must fail it.
 */
export const quadraticControl: BulkCase<number> = {
  setup: (n) => n,
  run: (n) => {
    let slots = 0;
    for (let k = 0; k < n; k++) {
      const row = new Array<number>(k + 1).fill(k);
      slots += row.length;
    }
    if (slots !== (n * (n + 1)) / 2) throw new Error(`the quadratic control counted ${slots} slots for n = ${n}`);
  },
};

/** Asserts `s` is linear (or, for a control, that it is not); appends its line to `SCALING_REPORT` when set. */
export function checkLinear(name: string, s: Scaling, linear = true): void {
  const report = process.env.SCALING_REPORT;
  if (report) appendFileSync(report, `${name} | ${describeScaling(s)}\n`);
  expect(isLinear(s), `${name}: ${describeScaling(s)}`).toBe(linear);
}

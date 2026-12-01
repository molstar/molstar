/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

// Bytes of JavaScript objects one call of a step allocates, read from the collector's accounts (`gc-account.ts`), so
// a window may hold collections and still add up. Compiled code grows other spaces and is counted apart: a window that
// compiles is not yet warm. The reading's own cost (the statistics objects it builds) is measured once per process on
// empty windows and taken off every window. Meant for the quick tier's flags (`perfTests` in `vitest.mjs`), correct
// under any.

import { GCProfiler, getHeapSpaceStatistics, getHeapStatistics } from 'node:v8';
import { codeBytes, gainedThrough, usedCode, usedHeap } from './gc-account.js';

/** Bytes a step under which a window allocates nothing. */
export const QUIET = 0.5;
/** A window reading below minus this (bytes a step) lost a collection's account: it is measured again. */
export const TOLERANCE = 1;

export interface AllocOptions {
  /** Steps run first, unmeasured (2,000). */
  warmSteps?: number;
  /** Steps in a window (1,000). */
  steps?: number;
  /** Windows measured once warm; their median is the reading (3). */
  windows?: number;
  /** The warm-up runs to at least this step index (0). */
  minWarmSteps?: number;
  /** The warm-up stops at this step index at the latest (30,000). */
  maxWarmSteps?: number;
}

export interface Alloc {
  /** The median window, bytes of objects a step. */
  bytesPerStep: number;
  /** Every window kept, in the order measured. */
  windows: number[];
  /** The largest window less the smallest. */
  spread: number;
  /** Code bytes a step over the measured windows. */
  codePerStep: number;
  /** The step index the measured windows started at. */
  warmed: number;
  /** `quiet`: the warm-up saw two still windows; `capped`: it ran to `maxWarmSteps`. */
  settled: 'quiet' | 'capped';
  /** Collections inside the windows kept. */
  collections: number;
  /** One line for a report. */
  note: string;
}

/** Code growth in a window above which the window compiled something. */
const Compiled = 512;
/** The shortest still span `settleByCount` accepts, in steps. */
const SettleSpan = 6_000;
/** Resumed warm-ups at most, when a measured window compiles after a quiet warm-up. */
const MaxResumes = 4;

interface Window {
  bytes: number;
  code: number;
  collections: number;
}

/** Runs `step` for indices `from … from + count - 1` and accounts for what it allocated. */
function window(step: (i: number) => void, from: number, count: number): Window {
  const profiler = new GCProfiler();
  const code0 = codeBytes(getHeapSpaceStatistics());
  const heap0 = getHeapStatistics().used_heap_size;
  profiler.start();
  for (let i = from, end = from + count; i < end; i++) step(i);
  const heap1 = getHeapStatistics().used_heap_size;
  const entries = profiler.stop()?.statistics ?? [];
  const code1 = codeBytes(getHeapSpaceStatistics());
  const code = gainedThrough(code0, code1, entries, usedCode);
  return { bytes: gainedThrough(heap0, heap1, entries, usedHeap) - code, code, collections: entries.length };
}

let overhead = Number.NaN;

/** The bytes an empty window reads: the median of the last 101 of 300, once per process. */
function windowOverhead(): number {
  if (Number.isNaN(overhead)) {
    const idle = () => {};
    const readings: number[] = [];
    for (let k = 0; k < 300; k++) readings.push(window(idle, 0, 0).bytes);
    const tail = readings.slice(-101).sort((a, b) => a - b);
    overhead = tail[50];
  }
  return overhead;
}

/** Bytes a step of a window, the reading's own cost taken off. */
const perStep = (w: Window, count: number) => (w.bytes - windowOverhead()) / count;

/**
 * Warms `step` by count, for the deep heap guards: windows of `n` from `start` until a still span (each window under
 * `quiet` bytes a step, none compiling) of `max(3n, 6000)` steps, or until `cap` steps ran.
 */
export function settleByCount(
  step: (i: number) => void,
  start: number,
  n: number,
  quiet: number,
  cap: number,
): { next: number; settled: boolean } {
  windowOverhead();
  const needed = Math.max(3 * n, SettleSpan);
  let at = start;
  let still = 0;
  while (at - start < cap) {
    const w = window(step, at, n);
    at += n;
    still = perStep(w, n) < quiet && w.code <= Compiled ? still + n : 0;
    if (still >= needed) return { next: at, settled: true };
  }
  return { next: at, settled: false };
}

const median = (xs: readonly number[]) => [...xs].sort((a, b) => a - b)[Math.floor(xs.length / 2)];
const fixed = (x: number) => x.toFixed(2);

/**
 * Bytes of objects a call of `step` allocates once it is warm. Indices run on through the whole measurement: the
 * unmeasured steps, the warm-up windows and the measured ones. The warm-up ends on two consecutive windows that
 * allocate nothing and compile nothing, or at `maxWarmSteps`; when a measured window then compiles after all, the
 * warm-up resumes from there (a few times at most) and the windows are measured again.
 */
export function measureBytesPerStep(step: (i: number) => void, options: AllocOptions = {}): Alloc {
  const warmSteps = options.warmSteps ?? 2_000;
  const steps = options.steps ?? 1_000;
  const count = options.windows ?? 3;
  const minWarm = options.minWarmSteps ?? 0;
  const maxWarm = options.maxWarmSteps ?? 30_000;
  windowOverhead();

  let i = 0;
  for (; i < warmSteps; i++) step(i);

  const next = () => {
    const w = window(step, i, steps);
    i += steps;
    return { w, perStep: perStep(w, steps), compiled: w.code > Compiled };
  };

  let resumes = 0;
  for (;;) {
    // warm up: two still windows in a row, past `minWarm`, or the cap
    let settled: Alloc['settled'] = 'capped';
    let before = { perStep: Number.NaN, compiled: true };
    while (i < maxWarm) {
      const now = next();
      const still = (x: { perStep: number; compiled: boolean }) => !x.compiled && x.perStep < QUIET;
      if (i >= minWarm && still(now) && still(before)) {
        settled = 'quiet';
        break;
      }
      before = now;
    }
    const warmed = i;

    // measure: a window far below zero lost an account and is measured again (up to `count` times a pass)
    const kept: number[] = [];
    let code = 0;
    let collections = 0;
    let rejected = 0;
    let recompiled = false;
    while (kept.length < count) {
      const m = next();
      if (m.perStep < -TOLERANCE && rejected < count) {
        rejected++;
        continue;
      }
      kept.push(m.perStep);
      code += m.w.code;
      collections += m.w.collections;
      recompiled ||= m.compiled;
    }

    if (settled === 'quiet' && recompiled && i < maxWarm && resumes < MaxResumes) {
      resumes++;
      continue;
    }

    const sorted = [...kept].sort((a, b) => a - b);
    const codePerStep = code / (count * steps);
    let note =
      `windows ${kept.map(fixed).join(' / ')} B (${steps} steps each), warmed ${warmed} steps (${settled}), ` +
      `${collections} GC(s) accounted, code ${fixed(codePerStep)} B`;
    if (rejected) note += `, ${rejected} negative window(s) re-run`;
    if (resumes) note += `, warmed on ${resumes} time(s) after a lull`;
    return {
      bytesPerStep: median(kept),
      windows: kept,
      spread: sorted[sorted.length - 1] - sorted[0],
      codePerStep,
      warmed,
      settled,
      collections,
      note,
    };
  }
}

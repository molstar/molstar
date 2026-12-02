/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

// The test run's memory bounds, by lane (the root `vitest.config.ts`; why, in its comment and the slice-8 MEMORY
// measurements): a worker's heap and the workers the machine's memory affords. Only the lanes without heavy tests:
// `heavy` and `all` run the heavy lane's full-size fixtures, which keep V8's own limit and the heavy lane's workers.

import { availableParallelism, totalmem } from 'node:os';

export const WorkerHeapMB = 1024;
export const WorkerPeakBytes = 1.25 * 1024 ** 3;
export const MemoryShare = 0.4;
export const BoundedLanes = ['quick', 'medium', 'pr'];

/** The workers as many as the cores allow and as a share of the memory affords, at a worker's peak each. */
export function memoryWorkers(cores = availableParallelism(), memory = totalmem()) {
  return Math.max(1, Math.min(cores - 1, Math.floor((memory * MemoryShare) / WorkerPeakBytes)));
}

/** The config's part for a lane: `maxWorkers` and the workers' heap limit, or nothing. */
export function memoryBounds(lane, cores, memory) {
  if (!BoundedLanes.includes(lane)) return {};
  return { maxWorkers: memoryWorkers(cores, memory), execArgv: [`--max-old-space-size=${WorkerHeapMB}`] };
}

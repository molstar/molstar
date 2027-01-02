/**
 * Copyright (c) 2026-2027 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 * @author Alexander Rose <alexander.rose@weirdbyte.de>
 */

// The test run's memory bounds, by lane (the root `vitest.config.ts`; why, in its comment and the slice-8 MEMORY
// measurements): a worker's heap and the workers the machine's memory affords. Only the lanes without heavy tests:
// `heavy` and `all` run the heavy lane's full-size fixtures, which keep V8's own limit and the heavy lane's workers.

import { availableParallelism, totalmem } from 'node:os';

/** A worker's heap limit: its share of the memory, within these. Fewer workers hold more of the modules each. */
export const WorkerHeapMB = { least: 1024, most: 2048 };
export const WorkerPeakBytes = 1.25 * 1024 ** 3;
export const MemoryShare = 0.4;
export const BoundedLanes = ['quick', 'medium', 'pr'];

/** The workers as many as the cores allow and as a share of the memory affords, at a worker's peak each. */
export function memoryWorkers(cores = availableParallelism(), memory = totalmem()) {
  return Math.max(1, Math.min(cores - 1, Math.floor((memory * MemoryShare) / WorkerPeakBytes)));
}

/** A worker's heap limit, MB: what the share of the memory gives each of the workers. */
export function workerHeapMB(workers, memory = totalmem()) {
  const each = Math.floor((memory * MemoryShare) / workers / 1024 ** 2);
  return Math.min(WorkerHeapMB.most, Math.max(WorkerHeapMB.least, each));
}

/**
 * The config's part for a lane: `maxWorkers` and the workers' heap limit, or nothing. `webgpu` keeps the least limit: on
 * CI its devices' memory is the machine's (a software renderer), and its two workers come near all of the 8 GB with it.
 */
export function memoryBounds(lane, cores, memory) {
  if (lane === 'webgpu')
    return { maxWorkers: memoryWorkers(cores, memory), execArgv: [`--max-old-space-size=${WorkerHeapMB.least}`] };
  if (!BoundedLanes.includes(lane)) return {};
  const maxWorkers = memoryWorkers(cores, memory);
  return { maxWorkers, execArgv: [`--max-old-space-size=${workerHeapMB(maxWorkers, memory)}`] };
}

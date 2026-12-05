/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

// Allocation read from the collector's own books (_spec §1). Between two readings of a heap quantity, every collection the
// `GCProfiler` saw splits the span: what the quantity gained up to each collection was allocated, what the collection
// freed was not. So a span with any number of collections still adds up exactly.

import type { GCProfilerResult } from 'node:v8';

export type GcEntry = GCProfilerResult['statistics'][number];
export type GcSnapshot = GcEntry['beforeGC'];

/** A heap space as either reader spells it: `getHeapSpaceStatistics` (snake case) or the profiler (camel case). */
export interface AnySpace {
  readonly spaceName?: string;
  readonly spaceUsedSize?: number;
  readonly space_name?: string;
  readonly space_used_size?: number;
}

const CodeSpace = /code|trusted|read_only|shared/;

/** Bytes used by the spaces that hold compiled code and its metadata, not the program's objects. */
export function codeBytes(spaces: readonly AnySpace[]): number {
  let total = 0;
  for (const s of spaces) {
    if (CodeSpace.test(s.spaceName ?? s.space_name ?? '')) total += s.spaceUsedSize ?? s.space_used_size ?? 0;
  }
  return total;
}

/** What a quantity (`read` of a snapshot) gained from `start` to `end`, through the collections in between. */
export function gainedThrough(
  start: number,
  end: number,
  collections: readonly GcEntry[],
  read: (s: GcSnapshot) => number,
): number {
  let gained = 0;
  let level = start;
  for (const c of collections) {
    gained += read(c.beforeGC) - level;
    level = read(c.afterGC);
  }
  return gained + end - level;
}

/** Heap bytes in use, as a profiler snapshot reports them. */
export const usedHeap = (s: GcSnapshot): number => s.heapStatistics.usedHeapSize;

/** Code bytes, as a profiler snapshot reports them. */
export const usedCode = (s: GcSnapshot): number => codeBytes(s.heapSpaceStatistics);

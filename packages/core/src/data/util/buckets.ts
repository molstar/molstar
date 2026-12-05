/**
 * Copyright (c) 2018-2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 * @author Alexander Rose <alexander.rose@weirdbyte.de>
 */

import { sort, arraySwap } from './sort.js';
import type { AssignableArrayLike } from '@molstar/core/util/type-helpers';

type Bucket = {
  key: any;
  count: number;
  offset: number;
  /** position in the bucket list before any sort */
  ordinal: number;
};

function sortAsc(bs: Bucket[], i: number, j: number) {
  return bs[i].key < bs[j].key ? -1 : 1;
}

function _makeBuckets(
  indices: AssignableArrayLike<number>,
  getKey: (i: number) => any,
  sortBuckets: boolean,
  start: number,
  end: number,
) {
  const buckets = new Map<any, Bucket>();
  const bucketList: Bucket[] = [];
  // the bucket ordinal of each index, so that the reorder pass needs no getKey or map lookup; a run of one key reuses
  // its bucket without a lookup (perf-audit-2 01/P4)
  const ordinals = new Int32Array(end - start);

  let prev: Bucket | undefined;
  let isBucketed = true;
  for (let i = start; i < end; i++) {
    const key = getKey(indices[i]);
    let bucket = prev !== undefined && prev.key === key ? prev : buckets.get(key);
    if (bucket === undefined) {
      bucket = { key, count: 0, offset: i, ordinal: bucketList.length };
      buckets.set(key, bucket);
      bucketList[bucketList.length] = bucket;
    } else if (bucket !== prev) {
      isBucketed = false;
    }
    bucket.count++;
    ordinals[i - start] = bucket.ordinal;
    prev = bucket;
  }

  const bucketOffsets = new Int32Array(bucketList.length + 1);
  bucketOffsets[bucketList.length] = end;

  let sorted = true;
  if (sortBuckets) {
    for (let i = 1, _i = bucketList.length; i < _i; i++) {
      if (bucketList[i - 1].key > bucketList[i].key) {
        sorted = false;
        break;
      }
    }
  }

  if (isBucketed && sorted) {
    for (let i = 0; i < bucketList.length; i++) bucketOffsets[i] = bucketList[i].offset;
    return bucketOffsets;
  }

  const byOrdinal = sortBuckets && !sorted ? bucketList.slice() : bucketList;
  if (sortBuckets && !sorted) {
    sort(bucketList, 0, bucketList.length, sortAsc, arraySwap);
  }

  let offset = 0;
  for (let i = 0; i < bucketList.length; i++) {
    const b = bucketList[i];
    b.offset = offset;
    offset += b.count;
  }

  const reorderedIndices = new Int32Array(end - start);
  for (let i = start; i < end; i++) {
    const bucket = byOrdinal[ordinals[i - start]];
    reorderedIndices[bucket.offset++] = indices[i];
  }

  for (let i = 0, _i = reorderedIndices.length; i < _i; i++) {
    indices[i + start] = reorderedIndices[i];
  }

  bucketOffsets[0] = start;
  for (let i = 1; i < bucketList.length; i++) bucketOffsets[i] = bucketList[i - 1].offset + start;

  return bucketOffsets;
}

export interface MakeBucketsOptions<K> {
  // If specified, will be sorted
  sort?: boolean;
  // inclusive start indidex
  start?: number;
  // exclusive end index
  end?: number;
}

/**
 * Reorders indices so that the same keys are next to each other, [start, end)
 * Returns the offsets of buckets. So that [offsets[i], offsets[i + 1]) determines the range.
 */
export function makeBuckets<K extends string | number>(
  indices: AssignableArrayLike<number>,
  getKey: (i: number) => K,
  options?: MakeBucketsOptions<K>,
): ArrayLike<number> {
  const s = (options && options.start) || 0;
  const e = (options && options.end) || indices.length;
  if (e - s <= 0) throw new Error('Can only bucket non-empty collections.');

  return _makeBuckets(indices, getKey, !!(options && options.sort), s, e);
}

/**
 * The indices `0` to `labels.length - 1` grouped by label, for dense integer labels in
 * `[0, labelCount)`: a stable counting sort, O(labels.length + labelCount), where `makeBuckets`
 * keys any value through a `Map`. The indices labelled `l` are `array[start[l]]` to
 * `array[start[l + 1] - 1]`, in increasing order. An index with a label outside `[0, labelCount)`
 * (-1: in no group) is left out: `array` holds `start[labelCount]` indices.
 */
export function bucketsByLabel(
  labels: ArrayLike<number>,
  labelCount: number,
): { array: Int32Array; start: Int32Array } {
  const n = labels.length;
  const start = new Int32Array(labelCount + 1);
  for (let i = 0; i < n; ++i) {
    const l = labels[i];
    if (l >= 0 && l < labelCount) start[l + 1]++;
  }
  for (let l = 0; l < labelCount; ++l) start[l + 1] += start[l];
  const array = new Int32Array(start[labelCount]);
  const fill = start.slice(0, labelCount);
  for (let i = 0; i < n; ++i) {
    const l = labels[i];
    if (l >= 0 && l < labelCount) array[fill[l]++] = i;
  }
  return { array, start };
}

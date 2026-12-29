/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author Alexander Rose <alexander.rose@weirdbyte.de>
 */

import { SortedArray } from '@molstar/core/data/int/sorted-array';
import type { MultiDrawBaseData } from '../render-item.js';
import type { Merged } from './merged.js';
import type { MergedCuller } from './merged-culler.js';

/** The last segment whose instances start (`bases`) at or before `instance` (one without starts where the next does) */
export function findInstanceSegment(bases: ArrayLike<number>, instance: number) {
  return Math.max(0, SortedArray.findPredecessorIndex(bases as unknown as SortedArray, instance + 1) - 1);
}

/** The lists of the CPU's culling of an object culled on the GPU too, as drawn from the compacted attributes */
export function createMergedListShift(
  merged: Merged,
  culler: Pick<MergedCuller, 'identityBase' | 'slotDeltas' | 'slotsVersion'>,
) {
  /**
   * per list its shifted one: the same object each call, its fields the list's now; a level's draw block is made once a
   * level object (WebGPU's), a new one each call would leave one behind each call
   */
  const shiftedOf = new WeakMap<MultiDrawBaseData, MultiDrawBaseData>();

  /**
   * `lists` shifted to the identity region of the compacted attributes (`culler.identityBase`) into `out`, a draw's
   * instances (of one member) by their slots (`culler.slotDeltas`)
   */
  function shift(lists: readonly MultiDrawBaseData[], out: MultiDrawBaseData[]) {
    const base = culler.identityBase;
    const deltas = culler.slotDeltas;
    const { instanceBases, instanceCounts } = merged.segments;
    // the segment of the draw before: most follow in it
    let s = 0;
    const slotDeltaOf = (instance: number) => {
      const k = instance - instanceBases[s];
      if (!(k >= 0 && k < instanceCounts[s])) s = findInstanceSegment(instanceBases, instance);
      return deltas![s];
    };
    out.length = lists.length;
    for (let j = 0, jl = lists.length; j < jl; ++j) {
      const l = lists[j];
      let shifted = shiftedOf.get(l);
      const baseInstances =
        shifted && shifted.baseInstances.length >= l.count
          ? shifted.baseInstances
          : new Uint32Array(l.baseInstances.length);
      for (let i = 0; i < l.count; ++i) {
        const first = l.baseInstances[i];
        // u32, wrapping
        baseInstances[i] = first + base + (deltas ? slotDeltaOf(first) : 0);
      }
      if (shifted) {
        Object.assign(shifted, l);
        shifted.baseInstances = baseInstances;
      } else {
        shiftedOf.set(l, (shifted = { ...l, baseInstances }));
      }
      out[j] = shifted;
    }
    return out;
  }

  /**
   * `shift`, kept while its lists are of the same version, and what it shifts them by: the identity region's base (moves
   * with the ghost's and raster regions) and the slots of the members' instances
   */
  function createKept() {
    const kept: MultiDrawBaseData[] = [];
    let version = -1;
    let base = -1;
    let slots = -1;
    return (lists: readonly MultiDrawBaseData[], listsVersion: number) => {
      const slotsNow = culler.slotsVersion ?? 0;
      if (
        version === listsVersion &&
        base === culler.identityBase &&
        slots === slotsNow &&
        kept.length === lists.length
      ) {
        return kept;
      }
      version = listsVersion;
      base = culler.identityBase;
      slots = slotsNow;
      return shift(lists, kept);
    };
  }

  return { shift, createKept };
}

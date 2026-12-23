/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author Alexander Rose <alexander.rose@weirdbyte.de>
 * @author David Sehnal <david.sehnal@gmail.com>
 */

import { ValueCell } from '@molstar/core/util';
import type { MergeRecord } from './merge-key.js';
import type { MergedInstanceSource } from './merged.js';

/** What a merged object's aggregates (`createMergedAggregates`) read of it */
export interface MergedAggregatesHost {
  readonly members: readonly MergeRecord[];
  readonly source: MergedInstanceSource | undefined;
  /** the merged object's own cells: its aggregates written */
  readonly own: { readonly [k: string]: ValueCell<any> };
  /** member `i`'s instance count (a paged source's copy, else its cell) */
  memberInstanceCount(i: number): number;
}

/**
 * A merged object's aggregates of its members': their markers' (average, status, the marked members) and their
 * transparency, emission, wiggle and reflection
 */
export function createMergedAggregates(host: MergedAggregatesHost) {
  const { members, source, own, memberInstanceCount } = host;
  const n = members.length;

  /**
   * per member its marker average by its weight, its weight and its status, their sums and the members by status: a
   * sync of a few members (a mark) updates theirs (`updateMarkerAggregates`), not a pass over every member (a hover over
   * 100k members: a tenth of its frame)
   */
  const markerSums = new Float64Array(n);
  const markerWeights = new Float64Array(n);
  /** `NoStatus`: not counted yet */
  const markerStatuses = new Int8Array(n);
  const NoStatus = 127;
  const markerStatusCounts = new Map<number, number>();
  let markerSum = 0;
  let markerWeight = 0;
  /** members with a marker average other than 0: none, the object's average 0 whatever the sums' rounding */
  let markedMembers = 0;
  let markerAggregatesInit = false;
  /** the members with a marker average other than 0 (`Merged.getMarkedMembers`), their list made where read */
  const markedSet = new Set<number>();
  let markedList: number[] | undefined;
  function getMarkedMembers() {
    return (markedList ??= Array.from(markedSet).sort((a, b) => a - b));
  }
  function setMarkerAggregate(i: number) {
    const v = members[i];
    const count = memberInstanceCount(i);
    const w = Math.max(1, v.markerType.ref.value === 'instance' ? count : count * v.uGroupCount.ref.value);
    const sum = v.markerAverage.ref.value * w;
    const status = v.markerStatus.ref.value;
    const previous = markerStatuses[i];
    if (previous !== NoStatus) markerStatusCounts.set(previous, markerStatusCounts.get(previous)! - 1);
    if (markerStatusCounts.get(previous) === 0) markerStatusCounts.delete(previous);
    markerStatusCounts.set(status, (markerStatusCounts.get(status) ?? 0) + 1);
    markerStatuses[i] = status;
    if ((sum !== 0) !== (markerSums[i] !== 0)) {
      markedMembers += sum !== 0 ? 1 : -1;
      if (sum !== 0) markedSet.add(i);
      else markedSet.delete(i);
      markedList = undefined;
    }
    markerSum += sum - markerSums[i];
    markerWeight += w - markerWeights[i];
    markerSums[i] = sum;
    markerWeights[i] = w;
  }

  /** the object's marker aggregates by its members': those of `list` changed alone (all where none given) */
  function updateMarkerAggregates(list?: ArrayLike<number>) {
    // a source's: set where its layer is marked
    if (source?.markers) return;
    // all of them, summed again: no rounding carried over from the updates of a few
    if (!list || list.length * 8 > n || !markerAggregatesInit) {
      markerAggregatesInit = true;
      markerSums.fill(0);
      markerWeights.fill(0);
      markerStatuses.fill(NoStatus);
      markerStatusCounts.clear();
      markedSet.clear();
      markedList = undefined;
      markerSum = markerWeight = markedMembers = 0;
      for (let i = 0; i < n; ++i) setMarkerAggregate(i);
    } else {
      for (let k = 0, kl = list.length; k < kl; ++k) setMarkerAggregate(list[k]);
    }
    let status = -1;
    if (markerStatusCounts.size === 1) for (const s of markerStatusCounts.keys()) status = s;
    ValueCell.updateIfChanged(own.markerAverage, markedMembers > 0 && markerWeight > 0 ? markerSum / markerWeight : 0);
    ValueCell.updateIfChanged(own.markerStatus, status);
    ValueCell.updateIfChanged(own.uMarker, status);
  }

  /**
   * per member whether its aggregates' values are the defaults (no transparency, emission, wiggle nor reflection), and
   * how many are not: none, the object's aggregates the defaults whatever the weights (`updateAggregates`, a pass over
   * every member, not a member's geometry filled: a tile set's new targets as its first tiles load)
   */
  const aggregatesOther = new Uint8Array(n);
  let aggregatesOtherCount = 0;
  /** every member's read once (the first `updateAggregates`, before a layout read them all) */
  let aggregatesInit = false;
  function setAggregatesDefault(i: number) {
    const v = members[i];
    const other =
      v.transparencyAverage.ref.value !== 0 ||
      v.emissiveAverage.ref.value !== 0 ||
      v.wiggleAverage.ref.value !== 0 ||
      v.transparencyMin.ref.value !== 1 ||
      !!v.hasReflection.ref.value
        ? 1
        : 0;
    aggregatesOtherCount += other - aggregatesOther[i];
    aggregatesOther[i] = other;
  }

  function updateAggregates() {
    if (!aggregatesInit) {
      aggregatesInit = true;
      for (let i = 0; i < n; ++i) setAggregatesDefault(i);
    }
    if (aggregatesOtherCount === 0) {
      ValueCell.updateIfChanged(own.transparencyAverage, 0);
      ValueCell.updateIfChanged(own.transparencyMin, 1);
      ValueCell.updateIfChanged(own.emissiveAverage, 0);
      ValueCell.updateIfChanged(own.wiggleAverage, 0);
      ValueCell.updateIfChanged(own.hasReflection, false);
      return;
    }
    let transparencyAverage = 0;
    let transparencyMin = 1;
    let emissiveAverage = 0;
    let wiggleAverage = 0;
    let hasReflection = false;
    let weight = 0;
    for (let i = 0; i < n; ++i) {
      const v = members[i];
      const w = Math.max(1, memberInstanceCount(i) * v.uGroupCount.ref.value);
      transparencyAverage += v.transparencyAverage.ref.value * w;
      emissiveAverage += v.emissiveAverage.ref.value * w;
      wiggleAverage += v.wiggleAverage.ref.value * w;
      transparencyMin = Math.min(transparencyMin, v.transparencyMin.ref.value);
      hasReflection = hasReflection || v.hasReflection.ref.value;
      weight += w;
    }
    ValueCell.updateIfChanged(own.transparencyAverage, weight > 0 ? transparencyAverage / weight : 0);
    ValueCell.updateIfChanged(own.transparencyMin, transparencyMin);
    ValueCell.updateIfChanged(own.emissiveAverage, weight > 0 ? emissiveAverage / weight : 0);
    ValueCell.updateIfChanged(own.wiggleAverage, weight > 0 ? wiggleAverage / weight : 0);
    ValueCell.updateIfChanged(own.hasReflection, hasReflection);
  }

  return { getMarkedMembers, updateMarkerAggregates, setAggregatesDefault, updateAggregates };
}

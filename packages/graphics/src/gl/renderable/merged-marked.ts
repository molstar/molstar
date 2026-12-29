/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author Alexander Rose <alexander.rose@weirdbyte.de>
 * @author David Sehnal <david.sehnal@gmail.com>
 */

import type { ValueCell } from '@molstar/core/util';
import { Frustum3D } from '@molstar/core/math/geometry/primitives/frustum3d';
import { Plane3D } from '@molstar/core/math/geometry/primitives/plane3d';
import { getObjectTransforms, type TransformValues } from '../transform-parts.js';
import type { MultiDrawBaseData } from '../render-item.js';
import {
  appendMdbDrawKey,
  createDrawVersion,
  createInstancePositions,
  createMarkedKey,
  createSegmentedMdbList,
  type CullSegment,
  type CullValues,
  isMarkedFew,
  type LodLevelsValue,
  type LodView,
} from '../renderable.js';
import type { MergeRecord } from './merge-key.js';
import type { MergedCuller } from './merged-culler.js';
import type { createMergedListShift } from './merged-list-shift.js';
import type { Merged } from './merged.js';

/** What a merged renderable's marked lists (`createMergedMarkedLists`) read of it */
export interface MergedMarkedHost {
  readonly merged: Merged;
  readonly members: readonly MergeRecord[];
  /** the members' cells culling reads (`memberCull`) */
  readonly memberCull: readonly CullValues[];
  readonly culler: MergedCuller | undefined;
  /** a paged source's members' counts as the CPU cull reads them, synced */
  syncCullCounts(): void;
  /** member i's segment (`CullSegment`) */
  setSegment(i: number): CullSegment;
  /** member i's levels made the object's levels `cull` */
  getMemberLod(i: number, cull: ValueCell<LodLevelsValue> | undefined): LodLevelsValue | undefined;
  /** whether member i's pending grid is built (`ensureIndexes`) */
  isIndexBuilt(i: number): boolean;
  /** the order of a member's built grid (`indexOrders`) */
  readonly indexOrders: readonly (ValueCell<Uint32Array> | undefined)[];
  /** with a culler: the lists shifted to the identity region of the compacted attributes */
  readonly listShift: ReturnType<typeof createMergedListShift> | undefined;
}

/** A merged renderable's marked instances alone (`Renderable.renderMarked`), at the levels of the view of the last cull */
export function createMergedMarkedLists(host: MergedMarkedHost) {
  const { merged, members, memberCull, culler, syncCullCounts, setSegment, getMemberLod } = host;
  const { isIndexBuilt, indexOrders, listShift } = host;

  /** the view of the last cull for the marked lists (`renderMarked`), undefined where not culled by it */
  let markedLod: LodView | undefined;
  const markedPlane = Plane3D();
  const markedFrustum = Frustum3D();
  function setMarkedView(cameraPlane: Plane3D, frustum: Frustum3D, lod: LodView) {
    markedLod = lod;
    Plane3D.copy(markedPlane, cameraPlane);
    Frustum3D.copy(markedFrustum, frustum);
  }

  // the marked instances alone (`renderMarked`), at the levels of the view of the last cull
  const markedMdb = createSegmentedMdbList();
  const shiftedMarked: MultiDrawBaseData[] = [];
  let markedLists: MultiDrawBaseData[] = [];
  let markedUsed = false;
  const markedKey = createMarkedKey();
  /** per member the draw slots of its instances (`createInstancePositions`), made as a member is first marked */
  const markedPositions: (ReturnType<typeof createInstancePositions> | undefined)[] = new Array(members.length);
  const getMarkedVersion = createDrawVersion((out) => appendMdbDrawKey(markedLists, out));
  let markedVersion = 0;
  /** the marked lists for the members' markers and the view, where they are few (`isMarkedFew`) */
  function updateMarked() {
    syncCullCounts();
    const lod = markedLod;
    if (!lod) {
      markedUsed = false;
      markedKey.reset();
      return;
    }
    markedKey.begin(lod);
    markedKey.add(merged.markerVersion.ref.value);
    markedKey.add(merged.cullVersion.ref.value);
    markedKey.add(merged.values.uObjectTransform.ref.version);
    // shifted to the identity region (`listShift`): moved where the ghost's or raster regions are added
    markedKey.add(culler ? culler.identityBase : -1);
    markedKey.add(culler?.slotsVersion ?? 0);
    if (markedKey.isSame()) return;

    const levelCount = (merged.cullLevels()?.ref.value as LodLevelsValue | undefined)?.length ?? 0;
    let marked = 0;
    // a source's markers have no counts a member: not known where
    markedUsed = !merged.source;
    // the marked members, not a pass over all (100k members: half a hover's frame)
    const markedMembers = merged.getMarkedMembers?.();
    if (!markedUsed || !markedMembers) {
      markedUsed = false;
      return;
    }
    for (let k = 0, kl = markedMembers.length; k < kl; ++k) {
      const v = members[markedMembers[k]];
      // markers without counts: not known where
      if (!v.markerInstanceCounts) {
        markedUsed = false;
        break;
      }
      marked += v.markedInstanceCount!.ref.value;
    }
    if (markedUsed) markedUsed = isMarkedFew(marked, levelCount, merged.values.instanceCount.ref.value as number);
    if (!markedUsed) return;

    const markedCull = merged.cullLevels();
    const markedLevels = markedMdb.prepare(markedCull, Math.max(1, marked), true, lod) ? markedCull : undefined;
    for (let k = 0, kl = markedMembers.length; k < kl; ++k) {
      const i = markedMembers[k];
      const v = members[i];
      markedMdb.markedSegment(
        memberCull[i],
        setSegment(i),
        getMemberLod(i, markedLevels),
        v.markerInstanceCounts!.ref.value,
        // the draw slots of the identity region: a built grid's order where a pending member's was built
        (markedPositions[i] ??= createInstancePositions())(
          isIndexBuilt(i) ? indexOrders[i]! : v.aInstance,
          v.instanceCount.ref.value,
        ),
        getObjectTransforms(v as unknown as TransformValues),
        v.invariantBoundingSphere.ref.value,
        markedPlane,
        markedFrustum,
      );
    }
    markedLists = listShift ? listShift.shift(markedMdb.list, shiftedMarked) : markedMdb.list;
    markedVersion = getMarkedVersion();
  }

  return {
    setMarkedView,
    /** not culled by the view of the last cull (`buildFullList`) */
    clearView() {
      markedLod = undefined;
    },
    updateMarked,
    /** whether the marked lists are drawn (`isMarkedFew`) */
    get used() {
      return markedUsed;
    },
    get lists() {
      return markedLists;
    },
    get version() {
      return markedVersion;
    },
  };
}

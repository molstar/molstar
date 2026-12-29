/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author Alexander Rose <alexander.rose@weirdbyte.de>
 * @author David Sehnal <david.sehnal@gmail.com>
 */

import type { ValueCell } from '@molstar/core/util';
import { Mat4 } from '@molstar/core/math/linear-algebra';
import {
  buildPendingGrid,
  getObjectTransforms,
  hasInstanceCells,
  type InstanceGridValues,
  type TransformValues,
} from '../transform-parts.js';
import {
  type CullValues,
  getCullGrid,
  type MemberGrid,
  setInstanceSpheres,
  setInstanceSpreads,
} from '../renderable.js';
import type { MergeRecord } from './merge-key.js';
import type { Merged } from './merged.js';

/** a member of more instances looked at by a grid of its own where its grid is pending (`getMemberGrid`) */
const MemberGridInstances = 256;

/** What a merged renderable's members' instance spheres and grids (`createMemberInstanceSpheres`) read of it */
export interface MemberInstanceSpheresHost {
  readonly merged: Merged;
  readonly members: readonly MergeRecord[];
  /** the members' cells culling reads (`memberCull`) */
  readonly memberCull: readonly CullValues[];
  /** per member whether its grid is pending, culled on the GPU (`pending`) */
  readonly pending: readonly boolean[];
  /** the order of a member's built grid (`indexOrders`) */
  readonly indexOrders: readonly (ValueCell<Uint32Array> | undefined)[];
  /** whether member i's pending grid is built (`ensureIndexes`) */
  isIndexBuilt(i: number): boolean;
}

/**
 * A merged renderable's members' own grids while theirs are pending (`getMemberGrid`), and their instances' spheres and
 * factors on their distances as drawn (`getCutSpheres`, `getCutSpreads`)
 */
export function createMemberInstanceSpheres(host: MemberInstanceSpheresHost) {
  const { merged, members, memberCull, pending, indexOrders, isIndexBuilt } = host;

  /**
   * per member its own grid while its grid is pending (culled on the GPU: `ensureIndexes` builds them all, for a CPU
   * cull), by the versions of its instances: a member of many looked at by its cells (`getNearestInstance`, a cap's
   * `cutSegment`) instead of every instance a frame, built again only where its own instances changed (a near object's
   * members change one by one: all built again at each change is seconds of millions)
   */
  const memberGrids = new WeakMap<
    object,
    MemberGrid & { transform: number; poses: number; sphere: number; count: number }
  >();
  function getMemberGrid(i: number): MemberGrid | undefined {
    const v = members[i];
    const count = v.instanceCount.ref.value;
    if (count <= MemberGridInstances || !hasInstanceCells(v)) return undefined;
    // built: its instances stored in its cells' order (`applyPendingGrid`), or built for a CPU cull (`ensureIndexes`,
    // the spheres then in that order, `getCutSpheres`)
    if (!pending[i] || isIndexBuilt(i)) {
      const grid = getCullGrid(memberCull[i]);
      return grid.batchCount > 0 && !grid.pending ? { grid } : undefined;
    }
    // in the members' space: the object's transform would move the cells' spheres (`getCullGrid`)
    if (!Mat4.isIdentity(merged.values.uObjectTransform.ref.value)) return undefined;
    const values = v as unknown as TransformValues;
    const transform = values.aTransform.ref.version;
    const poses = values.instancePoses?.ref.version ?? -1;
    const sphere = v.invariantBoundingSphere.ref.version;
    const kept = memberGrids.get(v);
    if (
      kept &&
      kept.transform === transform &&
      kept.poses === poses &&
      kept.sphere === sphere &&
      kept.count === count
    ) {
      return kept;
    }
    const grid = buildPendingGrid(v as unknown as InstanceGridValues);
    const own = { grid, order: grid.cellInstance, transform, poses, sphere, count };
    memberGrids.set(v, own);
    return own;
  }

  /**
   * per member its instances' spheres as drawn (`setInstanceSpheres`), by draw slot (a pending member's built grid's
   * order, `indexOrders`: its data stays in its own), and what they were made of: the member's own cells, so a change
   * of other members (one added, `cullVersion`) leaves them
   */
  const cutSpheres = new WeakMap<
    object,
    {
      stored: Float32Array;
      spheres: Float32Array;
      /** the instances' factors on their distances in the same order (`setInstanceSpreads`), made as asked */
      spreads?: Float32Array;
      /** the share they are spread over (`LodView.spread`) */
      spread?: number;
      transform: number;
      poses: number;
      sphere: number;
      object: number;
      count: number;
      order: ValueCell<Uint32Array> | undefined;
      orderVersion: number;
    }
  >();
  const NoSpheres = new Float32Array(0);
  function getCutSpheres(i: number) {
    const v = members[i];
    const values = v as unknown as TransformValues;
    const objectTransform = merged.values.uObjectTransform;
    const count = v.instanceCount.ref.value;
    const transform = values.aTransform.ref.version;
    const poses = values.instancePoses?.ref.version ?? -1;
    const sphere = v.invariantBoundingSphere.ref.version;
    const object = objectTransform.ref.version;
    const order = isIndexBuilt(i) ? indexOrders[i] : undefined;
    const orderVersion = order?.ref.version ?? -1;
    let kept = cutSpheres.get(v);
    if (
      !kept ||
      kept.transform !== transform ||
      kept.poses !== poses ||
      kept.sphere !== sphere ||
      kept.object !== object ||
      kept.count !== count ||
      kept.order !== order ||
      kept.orderVersion !== orderVersion
    ) {
      const stored = setInstanceSpheres(
        kept?.stored ?? NoSpheres,
        getObjectTransforms(values),
        count,
        v.invariantBoundingSphere.ref.value,
        objectTransform.ref.value,
      );
      let spheres = stored;
      if (order) {
        // slot k draws the instance the order names there: its sphere
        const cells = order.ref.value;
        spheres =
          kept && kept.spheres !== kept.stored && kept.spheres.length >= count * 4
            ? kept.spheres
            : new Float32Array(count * 4);
        for (let k = 0; k < count; ++k) {
          const o = cells[k] * 4;
          spheres[k * 4] = stored[o];
          spheres[k * 4 + 1] = stored[o + 1];
          spheres[k * 4 + 2] = stored[o + 2];
          spheres[k * 4 + 3] = stored[o + 3];
        }
      }
      kept = { stored, spheres, transform, poses, sphere, object, count, order, orderVersion };
      cutSpheres.set(v, kept);
    }
    return kept.spheres;
  }
  /** member i's instances' factors on their distances by `spread` (`LodView.spread`), in the order of its spheres (`getCutSpheres`) */
  function getCutSpreads(i: number, spread: number) {
    getCutSpheres(i);
    const kept = cutSpheres.get(members[i])!;
    if (!kept.spreads || kept.spread !== spread) {
      kept.spread = spread;
      const values = members[i] as unknown as TransformValues;
      const stored = setInstanceSpreads(NoSpheres, getObjectTransforms(values), kept.count, spread);
      const cells = kept.order?.ref.value;
      kept.spreads = cells ? Float32Array.from({ length: kept.count }, (_, k) => stored[cells[k]]) : stored;
    }
    return kept.spreads;
  }

  return { getMemberGrid, getCutSpheres, getCutSpreads };
}

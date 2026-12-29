/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author Alexander Rose <alexander.rose@weirdbyte.de>
 */

import { Mat4 } from '@molstar/core/math/linear-algebra/3d/mat4';
import { Vec3 } from '@molstar/core/math/linear-algebra/3d/vec3';
import { Sphere3D } from '@molstar/core/math/geometry/primitives/sphere3d';
import { Clip } from '@molstar/core/util/clip';
import type { InstanceCut } from '../renderable.js';

/** The pages a cap's cut is tested against (`cutsPages`) */
export interface CutPages {
  /**
   * per page the box its copies' particles are in (min, max: six a page), NaN for none: as last synced, what the GPU
   * draws (a store's records are ahead of it while an update waits for its surfaces)
   */
  readonly boxes: Float32Array;
  readonly pageCount: number;
  /** a copy's sphere at most, about its particle */
  readonly reach: number;
  /** the object's transient transform */
  readonly transform: Mat4;
}

const normal = Vec3();
const sphere = Sphere3D();

/**
 * Whether a cap's surface may cut a copy: a page's box, grown by the copies' `reach`, at the near plane, or its sphere
 * at the clip object. A page's box, not a member's sphere: a target's copies are all over a scene, their box's sphere
 * past its front where no copy is
 */
export function cutsPages(pages: CutPages, cut: InstanceCut): boolean {
  const { boxes, pageCount, transform: t } = pages;
  const { clipObjects, clipIndex, ownPlane, distance } = cut;
  const scale = Mat4.getMaxScaleOnAxis(t);
  const reach = pages.reach * scale;
  // the plane in the pages' frame: a box's extent along it by its corners there
  const { normal: n, constant } = ownPlane;
  const nx = n[0] * t[0] + n[1] * t[1] + n[2] * t[2];
  const ny = n[0] * t[4] + n[1] * t[5] + n[2] * t[6];
  const nz = n[0] * t[8] + n[1] * t[9] + n[2] * t[10];
  Vec3.set(normal, nx, ny, nz);
  const offset = n[0] * t[12] + n[1] * t[13] + n[2] * t[14] + constant;
  // as a sphere's (`cutsNear`): the camera fits near to the front of the scene
  const least = distance * (1 - 1e-4);
  for (let p = 0; p < pageCount; ++p) {
    const lo = p * 6;
    const hi = lo + 3;
    if (!(boxes[lo] <= boxes[hi])) continue;
    if (clipObjects) {
      const c = sphere.center;
      Vec3.set(
        c,
        (boxes[lo] + boxes[hi]) / 2,
        (boxes[lo + 1] + boxes[hi + 1]) / 2,
        (boxes[lo + 2] + boxes[hi + 2]) / 2,
      );
      Vec3.transformMat4(c, c, t);
      const size = Math.hypot(boxes[hi] - boxes[lo], boxes[hi + 1] - boxes[lo + 1], boxes[hi + 2] - boxes[lo + 2]);
      sphere.radius = (size / 2) * scale + reach;
      if (Clip.canIntersectSphere(clipObjects, clipIndex, sphere)) return true;
      continue;
    }
    let min = offset - reach;
    let max = offset + reach;
    for (let a = 0; a < 3; ++a) {
      const u = normal[a] * boxes[lo + a];
      const v = normal[a] * boxes[hi + a];
      min += u < v ? u : v;
      max += u < v ? v : u;
    }
    if (min < least && max >= distance) return true;
  }
  return false;
}

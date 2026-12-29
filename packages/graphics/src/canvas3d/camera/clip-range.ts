/**
 * Copyright (c) 2018-2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 * @author Alexander Rose <alexander.rose@weirdbyte.de>
 * @author Tadej Satler <tadej.satler@gmail.com>
 */

import { Vec3 } from '@molstar/core/math/linear-algebra/3d/vec3';
import type { Camera } from '../camera.js';

const tmpPosition = Vec3();
const tmpTarget = Vec3();

/**
 * The near and far planes' distances of a camera in `state` (`Camera.update`, `Camera.getClipDistances`), in a world
 * scaled by `scale`; `forceFull`: all of the scene's radius
 */
export function getClipRange(
  state: Pick<
    Camera.Snapshot,
    'position' | 'target' | 'radius' | 'radiusMax' | 'clipNear' | 'clipFar' | 'minNear' | 'minFar'
  >,
  scale: number,
  forceFull: boolean,
) {
  let { radius, radiusMax, clipNear, clipFar, minNear, minFar } = state;
  radiusMax *= scale;
  minFar *= scale;
  minNear *= scale;
  radius *= scale;
  if (forceFull) radius = radiusMax;

  const minRadius = 0.01 * scale;
  if (radius < minRadius) radius = minRadius;

  const normalizedFar = Math.max(clipFar ? radius : radiusMax, minFar);
  Vec3.scale(tmpTarget, state.target, scale);
  Vec3.scale(tmpPosition, state.position, scale);
  const cameraDistance = Vec3.distance(tmpPosition, tmpTarget);
  let near = forceFull ? 0.01 : cameraDistance - (clipNear ? radius : radiusMax);
  let far = cameraDistance + normalizedFar;
  if (forceFull) minNear = near;

  // perspective: at least `minNear` (5 by default) to avoid slow sphere impostor rendering; orthographic: not too
  // close to 0 as it causes issues with outline rendering
  near = Math.max(Math.min(radiusMax, minNear), near);
  far = Math.max(minNear, far);

  if (near === far) {
    // make sure near and far are not identical to avoid Infinity in the projection matrix
    far = near + 0.01 * scale;
  }
  return { near, far, cameraDistance, normalizedFar };
}

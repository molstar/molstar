/**
 * Copyright (c) 2018-2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author Alexander Rose <alexander.rose@weirdbyte.de>
 */

import { Mat4 } from '@molstar/core/math/linear-algebra/3d/mat4';
import { Vec3 } from '@molstar/core/math/linear-algebra/3d/vec3';
import { Vec4 } from '@molstar/core/math/linear-algebra/3d/vec4';

import { Viewport } from '@molstar/core/util/viewport';
export { Viewport };

//

const tmpVec4 = Vec4();

/** Transform point into 2D window coordinates (top-left origin, y down, as the viewport). */
export function cameraProject(out: Vec4, point: Vec3, viewport: Viewport, projectionView: Mat4) {
  const { x, y, width, height } = viewport;

  // clip space -> NDC -> window coordinates, implicit 1.0 for w component
  Vec4.set(tmpVec4, point[0], point[1], point[2], 1.0);

  // transform into clip space
  Vec4.transformMat4(tmpVec4, tmpVec4, projectionView);

  // transform into NDC
  const w = tmpVec4[3];
  if (w !== 0) {
    tmpVec4[0] /= w;
    tmpVec4[1] /= w;
    tmpVec4[2] /= w;
  }

  // transform into window coordinates, set fourth component to 1 / clip.w as in gl_FragCoord.w
  out[0] = (tmpVec4[0] + 1) * width * 0.5 + x;
  out[1] = (1 - tmpVec4[1]) * height * 0.5 + y;
  out[2] = (tmpVec4[2] + 1) * 0.5;
  out[3] = w === 0 ? 0 : 1 / w;
  return out;
}

/**
 * Transform point from screen space to 3D coordinates.
 * The point must have `x` and `y` set to 2D window coordinates (top-left origin, y down, as the viewport)
 * and `z` between 0 (near) and 1 (far); the optional `w` is not used.
 */
export function cameraUnproject(out: Vec3, point: Vec3 | Vec4, viewport: Viewport, inverseProjectionView: Mat4) {
  const { x, y, width, height } = viewport;

  const px = point[0] - x;
  const py = point[1] - y;
  const pz = point[2];

  out[0] = (2 * px) / width - 1;
  out[1] = 1 - (2 * py) / height;
  out[2] = 2 * pz - 1;
  return Vec3.transformMat4(out, out, inverseProjectionView);
}

const tmpViewToTarget = Mat4();

/**
 * `projection` onto the whole of a target of `width` × `height` pixels instead of onto `viewport`, the part of it a view
 * draws in: what a full-screen pass turns the target's uv into positions of the view with, and back
 */
export function getTargetProjection(
  out: Mat4,
  projection: Mat4,
  viewport: Viewport,
  width: number,
  height: number,
): Mat4 {
  const { x, y, width: w, height: h } = viewport;
  const m = Mat4.setIdentity(tmpViewToTarget);
  m[0] = w / width;
  m[5] = h / height;
  // the viewport's y goes down, clip space's up
  m[12] = (2 * x + w) / width - 1;
  m[13] = 1 - (2 * y + h) / height;
  return Mat4.mul(out, m, projection);
}

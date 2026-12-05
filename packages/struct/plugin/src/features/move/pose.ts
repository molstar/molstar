/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

// A model's pose (plugin › Tools › Move, Pose): a rigid move is a turn about the model's center as loaded, then a move,
// `M = T(position) R T(−center)`: `position` is where the center is now, `rotation` how it is turned. What a matrix
// has beyond a rigid move (a scale or shear given as v5's matrix) is kept under a new pose (`withPose`). Pure math:
// the handles and the commands agree.

import { Mat4, Quat, Vec3 } from '@molstar/core/math/linear-algebra';

/** A model's placement: the matrix on top of where it was loaded, and its center there. */
export interface Placement {
  readonly matrix: Mat4;
  readonly center: Vec3;
}

/** A pose as read and written: where the center is, the turn about it (axis, degrees). */
export interface MovePose {
  readonly position: readonly [number, number, number];
  readonly rotation: { readonly axis: readonly [number, number, number]; readonly angle: number };
}

/** The pose's quaternion and position (the gizmo library's `GizmoPose` without a scale). */
export function placementPose(p: Placement): { position: Vec3; rotation: Quat } {
  const position = Vec3.transformMat4(Vec3(), p.center, p.matrix);
  // a matrix with a scale: its rotation part normalized first (`fromMat4` reads a pure rotation)
  const r = Mat4.extractRotation(Mat4(), p.matrix);
  const rotation = Quat.normalize(Quat(), Quat.fromMat4(Quat(), r));
  return { position, rotation };
}

/** The matrix a pose makes of a model: turned about its center, then moved there. */
export function poseMatrix(position: Vec3, rotation: Quat, center: Vec3): Mat4 {
  const out = Mat4.fromTranslation(Mat4(), position);
  Mat4.mul(out, out, Mat4.fromQuat(Mat4(), rotation));
  return Mat4.mul(out, out, Mat4.fromTranslation(Mat4(), Vec3.negate(Vec3(), center)));
}

/** The placement at a new pose: what the matrix has beyond a rigid move kept under it. */
export function withPose(from: Placement, position: Vec3, rotation: Quat): Mat4 {
  const base = placementPose(from);
  const residual = Mat4.mul(
    Mat4(),
    Mat4.invert(Mat4(), poseMatrix(base.position, base.rotation, from.center)),
    from.matrix,
  );
  return Mat4.mul(Mat4(), poseMatrix(position, rotation, from.center), residual);
}

const round = (x: number, digits = 6) => {
  const f = 10 ** digits;
  const r = Math.round(x * f) / f;
  return Object.is(r, -0) ? 0 : r;
};

/** A placement's pose in numbers: the position in Å, the turn as an axis and degrees (no turn: about +Z, 0). */
export function readPose(p: Placement): MovePose {
  const { position, rotation } = placementPose(p);
  const axis = Vec3();
  let angle = (Quat.getAxisAngle(axis, rotation) * 180) / Math.PI;
  if (angle > 180) {
    angle = 360 - angle;
    Vec3.negate(axis, axis);
  }
  if (round(angle, 4) === 0) return { position: vec(position), rotation: { axis: [0, 0, 1], angle: 0 } };
  return { position: vec(position), rotation: { axis: vec(axis), angle: round(angle, 4) } };
}

const vec = (v: Vec3): [number, number, number] => [round(v[0], 4), round(v[1], 4), round(v[2], 4)];

/** A turn of `angle` degrees about `axis` (normalized; a zero axis or a zero angle: none). */
export function turnOf(axis: readonly number[], angle: number): Quat {
  const a = Vec3.create(axis[0], axis[1], axis[2]);
  if (Vec3.magnitude(a) === 0 || angle === 0) return Quat.identity();
  return Quat.setAxisAngle(Quat(), Vec3.normalize(a, a), (angle * Math.PI) / 180);
}

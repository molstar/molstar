/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

// The camera's moves as values (_spec §12, The camera): a view to a view, by the engine's and the plugin's own math.

import type { Sphere3D } from '@molstar/core/math/geometry';
import { Mat3, Mat4, Vec3 } from '@molstar/core/math/linear-algebra';
import { Camera } from '@molstar/graphics/canvas3d/camera';
import type { Structure } from '@molstar/model/model/structure';
import {
  changeCameraRotation,
  headlessFrame,
  structureLayingTransform,
} from '@molstar/struct-plugin/features/camera/headless';

/** Where the camera is and looks; its projection is the look's. */
export interface View {
  readonly position: Vec3;
  readonly target: Vec3;
  readonly up: Vec3;
  readonly radius: number;
}

/** What a view is framed for: the projection, and the frame it fills (pixels: only their ratio counts). */
export interface Lens {
  readonly mode: Camera.Mode;
  /** In radians. */
  readonly fov: number;
  readonly size: readonly [number, number];
}

export function viewOf(
  s: Readonly<Record<'position' | 'target' | 'up', ArrayLike<number>>> & { radius: number },
): View {
  const v = (x: ArrayLike<number>) => Vec3.create(x[0], x[1], x[2]);
  return { position: v(s.position), target: v(s.target), up: v(s.up), radius: s.radius };
}

/** `sphere` framed at `radius`, the direction kept. */
export function framed(view: View, sphere: Sphere3D, radius: number, { mode, fov, size }: Lens): View {
  const s = headlessFrame({ ...view, mode, fov }, sphere, size, () => radius);
  return viewOf({ ...view, ...s });
}

const rotated = (view: View, by: Mat3) =>
  viewOf(changeCameraRotation({ ...Camera.createDefaultSnapshot(), ...view }, by));

/** The structures' principal axes along the screen's, the distance kept. */
export const oriented = (view: View, structures: Structure[]) =>
  rotated(view, structureLayingTransform(structures).rotation);

/** The Cartesian axes along the screen's. */
export const alongAxes = (view: View) => rotated(view, Mat3.Identity);

/** Looking at `target`, at the same distance. */
export function centered(view: View, target: Vec3): View {
  const by = Vec3.sub(Vec3(), target, view.target);
  return { ...view, target: Vec3.clone(target), position: Vec3.add(Vec3(), view.position, by) };
}

/** `factor` times as near. */
export function zoomed(view: View, factor: number): View {
  const away = Vec3.sub(Vec3(), view.position, view.target);
  return { ...view, position: Vec3.scaleAndAdd(Vec3(), view.target, away, 1 / factor) };
}

/** A screen axis, toward the right, the top and the viewer. */
function axisOf({ position, target, up }: View, axis: 'x' | 'y' | 'z'): Vec3 {
  if (axis === 'y') return Vec3.normalize(Vec3(), up);
  const back = Vec3.normalize(Vec3(), Vec3.sub(Vec3(), position, target));
  return axis === 'z' ? back : Vec3.normalize(Vec3(), Vec3.cross(Vec3(), up, back));
}

/** The scene turned by degrees about a screen axis: the camera the other way about what it looks at. */
export function turned(view: View, axis: 'x' | 'y' | 'z', angle: number): View {
  const m = Mat4.fromRotation(Mat4(), (-angle * Math.PI) / 180, axisOf(view, axis));
  const away = Vec3.sub(Vec3(), view.position, view.target);
  return {
    ...view,
    position: Vec3.add(Vec3(), view.target, Vec3.transformMat4(away, away, m)),
    up: Vec3.transformMat4(Vec3(), view.up, m),
  };
}

/** The scene moved along a screen axis (Å): the camera the other way. */
export function moved(view: View, axis: 'x' | 'y' | 'z', distance: number): View {
  return centered(view, Vec3.scaleAndAdd(Vec3(), view.target, axisOf(view, axis), -distance));
}

/** Whether two views show the same, to a rounding. */
export const sameView = (a: View, b: View) =>
  (['position', 'target', 'up'] as const).every((k) => Vec3.distance(a[k], b[k]) < 1e-3);

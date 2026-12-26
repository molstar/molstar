/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

// Whether what a load made is out of view (plugin › Loading, `loaded`): by the bounding spheres of what it read, known
// before anything of it is drawn.

import type { Sphere3D } from '@molstar/core/math/geometry';
import { Vec3 } from '@molstar/core/math/linear-algebra';
import type { PluginContext } from '@molstar/engine/context';
import { PluginStateObject } from '@molstar/engine/state/objects';
import { Camera } from '@molstar/graphics/canvas3d/camera';
import { CameraResetMargin } from '@molstar/graphics/canvas3d/camera-reset';
import { Loci } from '@molstar/model/model/loci';
import { Grid } from '@molstar/model/model/volume/grid';
import { frameSphere } from '../features/camera/headless.js';
import type { Ref } from '../models/scene-types.js';

/** The structures' spheres of the nodes `has` takes (not their components', inside them). */
function structureSpheres({ state }: PluginContext, has: (ref: Ref) => boolean): Sphere3D[] {
  const { cells } = state.data;
  const out: Sphere3D[] = [];
  for (const [ref, { obj, transform }] of cells) {
    if (!has(ref) || !PluginStateObject.Molecule.Structure.is(obj) || !obj.data.elementCount) continue;
    if (!PluginStateObject.Molecule.Structure.is(cells.get(transform.parent)?.obj)) out.push(obj.data.boundary.sphere);
  }
  return out;
}

/** The spheres of the shapes, the particles and, `maps`, the maps of the nodes `has` takes. */
function otherSpheres({ state }: PluginContext, has: (ref: Ref) => boolean, maps: boolean): Sphere3D[] {
  const out: Sphere3D[] = [];
  for (const [ref, { obj }] of state.data.cells) {
    if (!has(ref)) continue;
    if (PluginStateObject.Volume.Data.is(obj)) {
      if (maps) out.push(Grid.getBoundingSphere(obj.data.grid));
      continue;
    }
    // (what draws a structure or a map is inside it)
    const isInside = [PluginStateObject.Molecule.Structure.Representation3D, PluginStateObject.Volume.Representation3D];
    if (PluginStateObject.isRepresentation3D(obj) && !isInside.some((t) => t.is(obj)))
      for (const l of obj.data.repr.getAllLoci()) {
        const s = Loci.getBoundingSphere(l);
        if (s) out.push(s);
      }
  }
  return out;
}

/**
 * Whether all of `s` is in the frame of a camera, but for `CameraResetMargin` of its radius (the sphere is loose), and,
 * where the camera `clips` what comes (`Canvas3D.clipsWhatComes`), between its near and far planes.
 */
export function isInFrame(view: Camera.Snapshot, aspect: number, { center, radius }: Sphere3D, clips = false): boolean {
  const { position, target, up, fov, mode } = view;
  const ahead = Vec3.normalize(Vec3(), Vec3.sub(Vec3(), target, position));
  const right = Vec3.normalize(Vec3(), Vec3.cross(Vec3(), ahead, up));
  const above = Vec3.cross(Vec3(), right, ahead);
  const at = Vec3.sub(Vec3(), center, position);
  const depth = Vec3.dot(at, ahead);
  if (depth <= 0) return false;
  // (an orthographic frame is as wide at every depth as at the target)
  const half = Math.tan(fov / 2) * (mode === 'orthographic' ? Vec3.distance(position, target) : depth);
  const r = radius * (1 - CameraResetMargin);
  if (clips) {
    const { near, far } = Camera.getClipDistances(view);
    if (depth - r < near || depth + r > far) return false;
  }
  return Math.abs(Vec3.dot(at, above)) + r <= half && Math.abs(Vec3.dot(at, right)) + r <= half * aspect;
}

/**
 * Whether what a load made is out of view, or part of it, and the canvas leaves the camera, as somebody placed it. What
 * lies over what was there before, the camera on it, is in view however near the camera is; so is a map beside a
 * structure (the canvas's additions).
 */
export function isOutOfView(engine: PluginContext, made: readonly { readonly ref: Ref }[]): boolean {
  const canvas = engine.canvas3d;
  if (!canvas?.isCameraPlaced) return false;
  const refs = new Set(made.map((m) => m.ref));
  const isMade = (ref: Ref) => refs.has(ref);
  const isEarlier = (ref: Ref) => !refs.has(ref);
  const earlier = structureSpheres(engine, isEarlier);
  const structures = structureSpheres(engine, isMade);
  const s = frameSphere(structures.length ? structures : otherSpheres(engine, isMade, !earlier.length));
  if (!s) return false;
  const view = canvas.camera.getSettledSnapshot();
  const { width, height } = canvas.camera.viewport;
  if (isInFrame(view, width / height, s, canvas.clipsWhatComes)) return false;
  const before = frameSphere(earlier.length ? earlier : otherSpheres(engine, isEarlier, true));
  if (!before || Vec3.distance(view.target, s.center) > s.radius) return true;
  const past = Vec3.distance(before.center, s.center) + s.radius - before.radius;
  return past > CameraResetMargin * Math.min(before.radius, s.radius);
}

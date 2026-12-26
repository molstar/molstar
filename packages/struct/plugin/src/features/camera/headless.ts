/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

// Framing with no view (plugin › Canvas › Camera, Headless): `camera.frame` writes the pending camera as the engine's
// focus would, from the bounding spheres of what it frames, on a frame of `config.camera.headlessSize`. An extension
// that makes its camera as a value (the command language's texts) does it by these.

import { Sphere3D } from '@molstar/core/math/geometry';
import { BoundaryHelper } from '@molstar/core/math/geometry/boundary-helper';
import { Camera } from '@molstar/graphics/canvas3d/camera';
import { Viewport } from '@molstar/graphics/canvas3d/camera/util';
import { Loci } from '@molstar/model/model/loci';
import { Grid } from '@molstar/model/model/volume/grid';
import type { PluginContext } from '@molstar/engine/context';
import { DefaultCameraFocusOptions } from '@molstar/engine/state/manager/camera';
import { PluginStateObject } from '@molstar/engine/state/objects';

export { changeCameraRotation, structureLayingTransform } from '@molstar/engine/state/manager/focus-camera/orient-axes';
export type { CameraState } from './model.js';
/** The engine as these read it. */
export type FramedEngine = PluginContext;

/**
 * The spheres `camera.frame` frames: those of `loci`, else every structure's (not its components', inside it), else,
 * with no structure, every volume's.
 */
export function frameSpheres(engine: PluginContext, loci: readonly Loci[] | undefined): Sphere3D[] {
  const spheres: Sphere3D[] = [];
  if (loci) {
    for (const l of loci) {
      const s = Loci.getBoundingSphere(l);
      if (s) spheres.push(s);
    }
    return spheres;
  }
  const cells = engine.state.data.cells;
  for (const cell of cells.values()) {
    if (!PluginStateObject.Molecule.Structure.is(cell.obj) || cell.obj.data.elementCount === 0) continue;
    if (PluginStateObject.Molecule.Structure.is(cells.get(cell.transform.parent)?.obj)) continue;
    spheres.push(cell.obj.data.boundary.sphere);
  }
  if (spheres.length) return spheres;
  // a map moved or drawn at several places is a decorator's on the one read, as its custom properties are: the last of
  // each chain is what is drawn
  const decorated = new Set<string>();
  for (const { transform, obj } of cells.values())
    if (transform.transformer.definition.isDecorator && PluginStateObject.Volume.Data.is(obj))
      decorated.add(transform.parent);
  for (const [ref, cell] of cells) {
    if (!PluginStateObject.Volume.Data.is(cell.obj) || decorated.has(ref)) continue;
    const { grid, instances } = cell.obj.data;
    const sphere = Grid.getBoundingSphere(grid);
    for (const { transform } of instances) spheres.push(Sphere3D.transform(Sphere3D(), sphere, transform));
  }
  return spheres;
}

/** The one sphere around `spheres` (the engine's focus combines them so: `focusSpheres`); none when there is none. */
export function frameSphere(spheres: readonly Sphere3D[]): Sphere3D | undefined {
  if (spheres.length <= 1) return spheres[0];
  const helper = new BoundaryHelper('98');
  for (const s of spheres) helper.includeSphere(s);
  helper.finishedIncludeStep();
  for (const s of spheres) helper.radiusSphere(s);
  return helper.getSphere();
}

/**
 * The radius a frame of a sphere of radius `r` takes (plugin › Canvas › Camera, Framing): a target's v5's focus
 * (`r` + 4 Å, at least 1: the engine's `extraRadius` and `minRadius`), the whole scene's v5's reset (`r`); `padding`
 * (`config.camera.framePadding`, 0 by default) adds `r × padding` on top of either.
 */
export function framedRadius(r: number, padding: number, target: boolean): number {
  const { extraRadius, minRadius } = DefaultCameraFocusOptions;
  return target ? Math.max(r + extraRadius + r * padding, minRadius) : r * (1 + padding);
}

/**
 * The camera that frames `sphere` from `from` (its direction kept) on a `size` frame at `radius` (the engine's focus:
 * `getFocus`); none when there is nothing.
 */
export function headlessFrame(
  from: Partial<Camera.Snapshot>,
  sphere: Sphere3D | undefined,
  size: readonly [number, number],
  radius: (r: number) => number,
): Partial<Camera.Snapshot> | undefined {
  if (!sphere) return;
  const camera = new Camera({ ...Camera.createDefaultSnapshot(), ...from }, Viewport.create(0, 0, size[0], size[1]));
  return camera.getFocus(sphere.center, radius(sphere.radius));
}

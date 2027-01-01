/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author Alexander Rose <alexander.rose@weirdbyte.de>
 */

import { Mat4, Vec3, Vec4 } from '@molstar/core/math/linear-algebra';
import { now } from '@molstar/core/util/now';
import { Color } from '@molstar/core/util/color';
import { ParamDefinition as PD } from '@molstar/core/util/param-definition';
import type { PluginContext } from '@molstar/engine/context';
import type { Canvas3DPrecompileProps } from '@molstar/graphics/canvas3d/canvas3d';
import { Canvas3DParams } from '@molstar/graphics/canvas3d/canvas3d';
import { ClipGhostParams } from '@molstar/graphics/canvas3d/passes/params';
import { int32ToFloatBits } from '@molstar/graphics/geo/geometry/center-group';
import { GaussianSplats } from '@molstar/graphics/geo/geometry/gaussian-splats/gaussian-splats';
import { setSplat } from '@molstar/graphics/geo/geometry/gaussian-splats/splat-data';
import * as Shape from '@molstar/graphics/geo/shape/shape';
import { setOccluderGrid } from '@molstar/graphics/gl/occluder-grid';
import { getRenderObjectSignature, type ObjectSignature } from '@molstar/graphics/gl/precompile';
import { ShapeRepresentation } from '@molstar/graphics/repr/shape/representation';
import { DirectVolumeRepresentationProvider } from '@molstar/graphics/repr/volume/direct-volume';
import { blobVolume, volumeRepr } from '../visual/scenes/volume.js';

// What neither a preset, a MolViewSpec document nor a mesoscale scene draws, but a program of its own does: Gaussian
// splats, blended and adding light, the ghost of what clip objects remove, and spheres culled on the GPU that hide what
// is behind them by a density grid, or without one by illumination's farthest backs. What only a view asks for: a direct
// volume drawn by its coarser levels, and those made. And what only an object drawn compiles on WebGL: a direct volume on WebGL1 (its step count, which the data gives, is a define there: a precompile
// list has none), and the colors of a surface smoothed on the GPU, which WebGL computes there up to a resolution of 1

/** Two splats, blended or adding light */
async function createSplats(addsLight: boolean) {
  const count = 2;
  const { positionGroup, splatData } = GaussianSplats.createArrays(count);
  for (let i = 0; i < count; ++i) {
    positionGroup.set([i * 4, 0, 0, int32ToFloatBits(i)], i * 4);
    setSplat(splatData, i, 0, 0, 0, 0, 0, 0, 1, 0.8);
  }
  const light = { density: new Float32Array(count * 4).fill(1), scale: Vec4.create(1, 1, 1, 1) };
  const splats = GaussianSplats.create(
    positionGroup,
    splatData,
    count,
    undefined,
    undefined,
    addsLight ? light : undefined,
  );
  const repr = ShapeRepresentation(
    () =>
      Shape.create(
        'splats',
        {},
        splats,
        () => Color(0xffffff),
        () => 1,
        (g) => `splat ${g}`,
      ),
    GaussianSplats.Utils,
  );
  const channel = { window: [0, 1] as [number, number], color: Color(0xffffff) };
  await repr.createOrUpdate(addsLight ? { light: { name: 'on', params: { channels: [channel] } } } : {}, {}).run();
  return repr;
}

const createAllSplats = async () => [await createSplats(false), await createSplats(true)];

/** The signatures of the scene's objects no other source has */
export async function getFeatureSignatures(): Promise<ObjectSignature[]> {
  const signatures: ObjectSignature[] = [];
  for (const repr of await createAllSplats()) {
    for (const o of repr.renderObjects) {
      const signature = getRenderObjectSignature(o);
      if (signature) signatures.push(signature);
    }
    repr.destroy();
  }
  return signatures;
}

/** The canvas props the scene is drawn with, those that turn its programs on */
export function getFeatureProps(): Canvas3DPrecompileProps[] {
  const defaults = PD.getDefaultValues(Canvas3DParams);
  const illumination = { ...defaults.illumination, enabled: true };
  return [
    { clipGhost: { name: 'on', params: PD.getDefaultValues(ClipGhostParams) } },
    { illumination },
    // without the grid what illumination traces is as thick as to its farthest backs, culled by their own levels
    { illumination, hiZ: { ...defaults.hiZ, occluderGrid: false } },
  ];
}

/** frames a program needs until it is drawn: each compiled while its draw is skipped, the next by what that one left */
const FramesPerProps = 4;

/** Draws the scene, of the structure of `structureRef`, with each of its props; what it adds is removed after */
export async function drawFeatureScene(plugin: PluginContext, structureRef: string) {
  const canvas = plugin.canvas3d!;
  const { pending } = canvas.graphics.resources;
  const { representation } = plugin.builders.structure;
  const { center, radius } = plugin.state.data.cells.get(structureRef)!.obj!.data.boundary.sphere;

  const spheres = await representation.addRepresentation(structureRef, {
    type: 'spacefill',
    typeParams: { gpuCulling: true },
  });
  const clipped = await representation.addRepresentation(structureRef, {
    type: 'ball-and-stick',
    typeParams: {
      clip: {
        variant: 'pixel',
        objects: [
          {
            type: 'plane',
            invert: false,
            position: center,
            rotation: { axis: Vec3.create(1, 0, 0), angle: 0 },
            scale: Vec3.create(1, 1, 1),
            transform: Mat4.identity(),
          },
        ],
      },
    },
  });
  const volume = await representation.addRepresentation(structureRef, {
    type: 'gaussian-volume',
    typeParams: { resolution: 1 },
  });
  const surface = await representation.addRepresentation(structureRef, {
    type: 'gaussian-surface',
    typeParams: {
      resolution: 1,
      smoothColors: { name: 'on', params: { resolutionFactor: 2, sampleStride: 3 } },
    },
    color: 'element-symbol',
  });
  // its levels drawn at any distance
  const levels = await volumeRepr(canvas.graphics, DirectVolumeRepresentationProvider, blobVolume(40), {
    lodTolerance: 100,
  });
  const added = [...(await createAllSplats()), levels];
  const corner = Vec3.create(radius, radius, radius);
  const grid = {
    min: Vec3.sub(Vec3(), center, corner),
    max: Vec3.add(Vec3(), center, corner),
    dimensions: [1, 1, 1] as const,
    density: Float32Array.of(0.5),
  };
  for (const { state } of spheres.obj!.data.repr.renderObjects) setOccluderGrid(state, grid);

  const initial = canvas.props;
  try {
    for (const repr of added) canvas.add(repr);
    canvas.commit(true);
    canvas.handleResize();
    canvas.requestCameraReset();
    for (const p of getFeatureProps()) {
      canvas.setProps({ ...initial, ...p });
      for (let i = 0; i < FramesPerProps; ++i) {
        canvas.requestDraw();
        canvas.tick(now(), { isSynchronous: true });
        await pending.whenReady();
      }
    }
  } finally {
    canvas.setProps(initial);
    for (const repr of added) {
      canvas.remove(repr);
      repr.destroy();
    }
    const update = plugin.build();
    for (const { ref } of [spheres, clipped, volume, surface]) update.delete(ref);
    await update.commit();
  }
}

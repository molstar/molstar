/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author Alexander Rose <alexander.rose@weirdbyte.de>
 */

import { Color } from '@molstar/core/util/color';
import { ParamDefinition as PD } from '@molstar/core/util/param-definition';
import {
  BloomParams,
  CasParams,
  DofParams,
  FxaaParams,
  GlowLightParams,
  OutlineParams,
  ShadowParams,
  SmaaParams,
  SsaoMultiScaleParams,
  SsaoParams,
} from '@molstar/graphics/canvas3d/passes/params';
import { ClipGhostParams } from '@molstar/graphics/canvas3d/passes/clip-ghost';
import { DirectVolumeRepresentationProvider } from '@molstar/graphics/repr/volume/direct-volume';
import { IsosurfaceRepresentationProvider } from '@molstar/graphics/repr/volume/isosurface';
import { Volume } from '@molstar/model/model/volume';
import { Mat4, Vec3 } from '@molstar/core/math/linear-algebra';
import { BallAndStickRepresentationProvider } from '@molstar/graphics/repr/structure/representation/ball-and-stick';
import { CartoonRepresentationProvider } from '@molstar/graphics/repr/structure/representation/cartoon';
import { MolecularSurfaceRepresentationProvider } from '@molstar/graphics/repr/structure/representation/molecular-surface';
import type { PartialCanvas3DProps } from '@molstar/graphics/canvas3d/canvas3d';
import type { SceneContext, VisualTestCase } from '../framework/test-case.js';
import { exampleStructure, structureRepr } from '../scenes/structure.js';
import { blobVolume, volumeRepr } from '../scenes/volume.js';
import { meshPrimitives, shapeRepr } from '../scenes/primitives.js';

// A tiled image equals the frame rendered whole, on every backend: the image of 256² rendered again as tiles of 128 a
// side (`VisualTestCase.tiled`), on WebGL with its targets' texels from the bottom-left. Multi-scale occlusion and bloom
// at its largest reach read past what a tile overlaps: occlusion's far levels from the frame's context (`FrameContext`),
// bloom's coarser levels the frame's

const ssao = PD.getDefaultValues(SsaoParams);
const bloom = PD.getDefaultValues(BloomParams);

/**
 * 1cbs as a cartoon in its molecular surface, half transparent; the surface on the CPU with either backend: WebGPU's
 * compute surface is framed a fraction of a pixel apart from the CPU one (its bounding sphere the atoms' grown by the
 * largest radius, `geometry/texture-mesh/molecular-surface-gpu`), and the cartoon the built mesh (WebGPU's tubes differ
 * at its edges), the backends compared here by their tiles
 */
async function proteinScene({ graphics }: SceneContext) {
  const structure = await exampleStructure('1cbs_updated.cif');
  return [
    await structureRepr(graphics, CartoonRepresentationProvider, structure, { tryUseGpu: false }),
    await structureRepr(
      graphics,
      MolecularSurfaceRepresentationProvider,
      structure,
      { alpha: 0.6, tryUseGpu: false },
      { name: 'uniform', params: { value: Color(0x88aaff) } },
    ),
  ];
}

/** 1cbs as a cartoon lit by its atoms, thin emissive balls and sticks */
async function glowScene({ graphics }: SceneContext) {
  const structure = await exampleStructure('1cbs_updated.cif');
  return [
    await structureRepr(graphics, CartoonRepresentationProvider, structure, {}),
    await structureRepr(graphics, BallAndStickRepresentationProvider, structure, { emissive: 1, sizeFactor: 0.1 }),
  ];
}

/** blobs drawn as a direct volume around an opaque isosurface: the rays stop at its depth */
async function volumeScene({ graphics }: SceneContext) {
  const volume = blobVolume(32);
  return [
    await volumeRepr(graphics, IsosurfaceRepresentationProvider, volume, { isoValue: Volume.IsoValue.absolute(1.15) }),
    await volumeRepr(graphics, DirectVolumeRepresentationProvider, volume, {}),
  ];
}

/** mesh primitives, a tilted plane through their middle removing the half nearer the view */
async function clipScene() {
  const clip = {
    variant: 'pixel' as const,
    objects: [
      {
        type: 'plane' as const,
        invert: false,
        position: Vec3.create(0, 0, 0),
        rotation: { axis: Vec3.create(0, 1, 0), angle: 60 },
        scale: Vec3.create(1, 1, 1),
        transform: Mat4.identity(),
      },
    ],
  };
  return [await shapeRepr('mesh', meshPrimitives(), { props: { clip } })];
}

function tiles(id: string, canvasProps: PartialCanvas3DProps = {}, extra?: Partial<VisualTestCase>): VisualTestCase {
  return {
    id: `tiles/${id}`,
    canvasProps,
    size: { width: 256, height: 256 },
    tiled: { maxTargetSize: 128 },
    scene: proteinScene,
    ...extra,
  };
}

/** A tiles case with the guard band on (`ImageParams.guardBand`: `auto`) */
function banded(id: string, canvasProps: PartialCanvas3DProps): VisualTestCase {
  return tiles(`guard-band/${id}`, canvasProps, { guardBand: { name: 'auto', params: {} } });
}

const pp = (postprocessing: PartialCanvas3DProps['postprocessing']) => ({ postprocessing });

export const TileCases: VisualTestCase[] = [
  tiles('plain'),
  tiles('orthographic', { camera: { mode: 'orthographic' } }),
  // a small radius: its reach within the overlap; at half and a quarter of the resolution, the tiles on its grid
  tiles(
    'occlusion/small-radius',
    pp({ occlusion: { name: 'on', params: { ...ssao, distance: 2, blurReach: 0.016 } } }),
  ),
  tiles(
    'occlusion/quarter-scale',
    pp({ occlusion: { name: 'on', params: { ...ssao, distance: 2, blurReach: 0.016, resolutionScale: 0.25 } } }),
  ),
  // a side no multiple of a texel (62.5 at a quarter): the frame's last texel in part, the tiles' texels the frame's
  tiles(
    'occlusion/odd-size',
    pp({ occlusion: { name: 'on', params: { ...ssao, distance: 2, blurReach: 0.016, resolutionScale: 0.25 } } }),
    { size: { width: 250, height: 250 } },
  ),
  // a direct volume and the clip ghost at a quarter of the resolution, a side no multiple of a texel (62.5): their
  // texels the frame's, the last in part, upsampled by the frame's grid. The ghost's rows odd in neither: its texels
  // (nearest) start at the frame's top on WebGPU, its bottom on WebGL, half a texel apart at an odd height
  tiles(
    'direct-volume/odd-size',
    { volumeResolutionScale: 0.25 },
    { scene: volumeScene, size: { width: 250, height: 250 } },
  ),
  tiles(
    'clip-ghost/odd-size',
    { clipGhost: { name: 'on', params: { ...PD.getDefaultValues(ClipGhostParams), resolution: 0.25 } } },
    { scene: clipScene, size: { width: 250, height: 256 } },
  ),
  tiles(
    'occlusion/multi-scale',
    pp({
      occlusion: {
        name: 'on',
        params: { ...ssao, multiScale: { name: 'on', params: PD.getDefaultValues(SsaoMultiScaleParams) } },
      },
    }),
  ),
  tiles('shadow', pp({ shadow: { name: 'on', params: { ...PD.getDefaultValues(ShadowParams), steps: 16 } } })),
  tiles('outline', pp({ outline: { name: 'on', params: PD.getDefaultValues(OutlineParams) } })),
  tiles('fxaa', pp({ antialiasing: { name: 'fxaa', params: PD.getDefaultValues(FxaaParams) } })),
  tiles('smaa', pp({ antialiasing: { name: 'smaa', params: PD.getDefaultValues(SmaaParams) } })),
  tiles('sharpening', pp({ sharpening: { name: 'on', params: PD.getDefaultValues(CasParams) } })),
  tiles('dof', pp({ dof: { name: 'on', params: PD.getDefaultValues(DofParams) } })),
  // its chain's levels the frame's, its output (half-float) dithered at the frame's pixel
  tiles('bloom', pp({ bloom: { name: 'on', params: { ...bloom, mode: 'luminosity', threshold: 0, reach: 0.02 } } })),
  // its largest reach, far past the overlap: its coarser levels the frame's, gathered by a first pass over the tiles
  tiles(
    'bloom/largest-reach',
    pp({ bloom: { name: 'on', params: { ...bloom, mode: 'luminosity', threshold: 0, reach: 0.25 } } }),
  ),
  // the glow light's cells the frame's in every tile (32 pixels at this radius: halved from the frame's grid), its reach
  // within the overlap of tiles of 384
  tiles(
    'glow-light',
    {
      renderer: { backgroundColor: Color(0x000000) },
      postprocessing: {
        glowLight: { name: 'on', params: { ...PD.getDefaultValues(GlowLightParams), intensity: 2, radius: 2 } },
        bloom: { name: 'off', params: {} },
      },
    },
    { scene: glowScene, size: { width: 512, height: 512 }, tiled: { maxTargetSize: 384 } },
  ),
  // the dither of a gradient, and the output step's in linear light, at the frame's pixel
  tiles('gradient', pp({ background: { variant: { name: 'horizontalGradient', params: {} } } as never })),
  tiles('linear-light', { renderer: { colorSpace: 'linear' } }),
  // its noise the frame's pixels', its quality the iteration's; its paths past the tile read the frame's context's
  // tracing input, coarser: a pixel's sample off here and there, within the bar
  tiles(
    'illumination',
    { illumination: { enabled: true, maxIterations: 3, rayDistance: 4 } },
    { tiled: { maxTargetSize: 128 } },
  ),
  // the guard band: the frame rendered past its edges as far as the effects reach, the tiles on its edges too
  banded('occlusion', pp({ occlusion: { name: 'on', params: { ...ssao, distance: 2, blurReach: 0.016 } } })),
  banded('shadow', pp({ shadow: { name: 'on', params: { ...PD.getDefaultValues(ShadowParams), steps: 16 } } })),
  banded('outline', pp({ outline: { name: 'on', params: PD.getDefaultValues(OutlineParams) } })),
  banded('dof', pp({ dof: { name: 'on', params: PD.getDefaultValues(DofParams) } })),
  // the band (32: an eighth) in bloom's period no coarser than it: the same whole and tiled, its frame levels cover it
  banded('bloom', pp({ bloom: { name: 'on', params: { ...bloom, mode: 'luminosity', threshold: 0, reach: 0.25 } } })),
];

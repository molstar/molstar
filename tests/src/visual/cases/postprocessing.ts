/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author Alexander Rose <alexander.rose@weirdbyte.de>
 */

import { effectProps, type PartialCanvas3DProps } from '@molstar/graphics/canvas3d/canvas3d';
import {
  ChromaticAberrationEffect,
  ChromaticAberrationParams,
  ColorGradingEffect,
  ColorGradingParams,
  MotionBlurEffect,
  MotionBlurParams,
  VignetteEffect,
  VignetteParams,
  ColorVisionEffect,
  ColorVisionParams,
  PixelateEffect,
  PixelateParams,
} from '@molstar/screen-effects-extension/index';
import { type ToneMappingOperator, ToneMappingParams } from '@molstar/graphics/canvas3d/effects/params';
import { ToneMappingEffect } from '@molstar/graphics/canvas3d/effects/tone-mapping';
import { BloomParams } from '@molstar/graphics/canvas3d/passes/bloom';
import { GlowLightParams } from '@molstar/graphics/canvas3d/passes/glow-light';
import { CasParams } from '@molstar/graphics/canvas3d/passes/cas';
import { DofParams } from '@molstar/graphics/canvas3d/passes/dof';
import { FxaaParams } from '@molstar/graphics/canvas3d/passes/fxaa';
import { OutlineParams } from '@molstar/graphics/canvas3d/passes/outline';
import { ShadowParams } from '@molstar/graphics/canvas3d/passes/shadow';
import { SmaaParams } from '@molstar/graphics/canvas3d/passes/smaa';
import { SsaoParams } from '@molstar/graphics/canvas3d/passes/ssao';
import { Color } from '@molstar/core/util/color';
import { ParamDefinition as PD } from '@molstar/core/util/param-definition';
import { type VisualTestCase } from '../framework/test-case.js';
import {
  meshBackdrop,
  meshBox,
  meshDistanceLadder,
  meshPrimitives,
  shapeRepr,
  sphereGrid,
} from '../scenes/primitives.js';
import { exampleStructure, structureRepr } from '../scenes/structure.js';
import type { SceneContext } from '../framework/test-case.js';
import { BallAndStickRepresentationProvider } from '@molstar/graphics/repr/structure/representation/ball-and-stick';
import { CartoonRepresentationProvider } from '@molstar/graphics/repr/structure/representation/cartoon';
import { MolecularSurfaceRepresentationProvider } from '@molstar/graphics/repr/structure/representation/molecular-surface';
import { Mat4, Vec3 } from '@molstar/core/math/linear-algebra';
import type { Clip } from '@molstar/core/util/clip';
import { Queries, StructureQuery, StructureSelection } from '@molstar/model/model/structure/query';
import { StructureProperties } from '@molstar/model/model/structure/structure/properties';
import { Impostor, ObliqueView } from './geometry.js';

const ssao = PD.getDefaultValues(SsaoParams);
const shadow = PD.getDefaultValues(ShadowParams);
const outline = PD.getDefaultValues(OutlineParams);
const dof = PD.getDefaultValues(DofParams);
const bloom = PD.getDefaultValues(BloomParams);
const glowLight = PD.getDefaultValues(GlowLightParams);
/** an effect outside graphics (the screen-effects extension), its value set with `effectProps` */
const chromaticAberration = effectProps(ChromaticAberrationEffect, {
  name: 'on',
  params: { ...PD.getDefaultValues(ChromaticAberrationParams), strength: 3 },
});
/** colour grading (the screen-effects extension): every control off its default, the result a clear shift */
const colorGrading = effectProps(ColorGradingEffect, {
  name: 'on',
  params: { ...PD.getDefaultValues(ColorGradingParams), exposure: 0.2, contrast: 1.15, saturation: 0.5, gamma: 1.1 },
});
/** a vignette (the screen-effects extension): a clear darkening from half the view's radius outward */
const vignette = effectProps(VignetteEffect, {
  name: 'on',
  params: { ...PD.getDefaultValues(VignetteParams), strength: 0.8, radius: 0.5, softness: 0.7 },
});
/** colour vision simulation (the screen-effects extension), a deficiency at full severity */
const colorVision = (deficiency: 'deutan' | 'achromatopsia') =>
  effectProps(ColorVisionEffect, {
    name: 'on',
    params: { ...PD.getDefaultValues(ColorVisionParams), deficiency, severity: 1 },
  });
/** pixelate (the screen-effects extension): blocks of `blockSize` heights of the image, `levels` per channel */
const pixelate = (blockSize: number, levels: number) =>
  effectProps(PixelateEffect, { name: 'on', params: { ...PD.getDefaultValues(PixelateParams), blockSize, levels } });
/** tone mapping (the built-in output step) by an operator, at its default exposure */
const toneMapping = (operator: ToneMappingOperator) =>
  effectProps(ToneMappingEffect, {
    name: 'on',
    params: { ...PD.getDefaultValues(ToneMappingParams), operator },
  });
/** motion blur (the screen-effects extension), all of the motion since the last frame */
const motionBlur = effectProps(MotionBlurEffect, {
  name: 'on',
  params: { ...PD.getDefaultValues(MotionBlurParams), shutter: 1 },
});
const Stereo = { name: 'on', params: { eyeSeparation: 0.062, focus: 10 } } as const;
/** the canvas (the eyes side by side), wide */
const StereoCapture = { capture: 'canvas', size: { width: 384, height: 192 } } as const;
const multiScale: (typeof ssao)['multiScale'] = {
  name: 'on',
  params: {
    baseDistance: 4,
    spacing: 3,
    reach: 3,
  },
};

/**
 * Multi-scale SSAO by the distance (`meshDistanceLadder`, 24 to 6144 from the camera, times `2^(step / 4)`): the cells
 * look alike but for the levels that run; at 384 px (the field of view 45°) a CSS pixel is about `0.0022 * distance`
 * wide, so a level of the lattice (4, 32, 256, 2048 ...) runs at full weight from 32 px (faded in from 16, the SSAO
 * texture's 8 texels at half resolution) to 576 px (faded out by 1152, three viewport heights), the largest cells by
 * levels beyond the old list's; the `step`s a quarter octave apart, as frames of a zoom, change little
 */
function multiScaleLadderCase(step: number): VisualTestCase {
  const fov = Math.PI / 4;
  return {
    id: `postprocessing/occlusion/multi-scale-ladder${step === 0 ? '' : `-zoom-${step}`}`,
    canvasProps: { postprocessing: { occlusion: { name: 'on', params: { ...ssao, multiScale } } } },
    size: { width: 384, height: 384 },
    camera: {
      position: Vec3.create(0, 0, 0),
      target: Vec3.create(0, 0, -7000),
      up: Vec3.create(0, 1, 0),
      radius: 7000,
      radiusMax: 7000,
      fov,
    },
    scene: async () => [
      await shapeRepr('mesh', meshDistanceLadder(24 * Math.pow(2, step / 4), fov), { colors: [Color(0xeeeeee)] }),
    ],
  };
}

/**
 * Spheres and a solid box in a slab of the scene, cut by the near plane: what the plane cuts (the spheres' interiors,
 * the box's cap) is not occluded, the surfaces behind are
 */
const nearPlaneCase: VisualTestCase = {
  id: 'postprocessing/occlusion/near-plane',
  canvasProps: { postprocessing: { occlusion: { name: 'on', params: ssao } } },
  requires: Impostor,
  camera: { radius: 1.5, radiusMax: 1.5 },
  scene: async () => [
    await shapeRepr('spheres', sphereGrid(3, 2.5), { size: 1.4 }),
    await shapeRepr('box', meshBox(4), {
      colors: [Color(0x999999)],
      transforms: [Mat4.fromTranslation(Mat4(), Vec3.create(7, 0, 0))],
      props: { solidInterior: true },
    }),
  ],
};

/**
 * A slab of 4000 Å seen at 60° to its normal, 9 Å a pixel, and a box on it: the slab does not occlude itself (a depth
 * is read up to half a pixel off its sample, nearer by the slope), the box occludes it
 */
const flatSlantCase: VisualTestCase = {
  id: 'postprocessing/occlusion/flat-slant',
  canvasProps: { postprocessing: { occlusion: { name: 'on', params: ssao } } },
  size: { width: 384, height: 384 },
  camera: {
    position: Vec3.create(4000 * Math.sin(Math.PI / 3), 0, 4000 * Math.cos(Math.PI / 3)),
    target: Vec3.create(0, 0, 0),
    up: Vec3.create(0, 1, 0),
    radius: 3000,
    radiusMax: 3000,
  },
  scene: async () => [
    await shapeRepr('slab', meshBackdrop(4000, 0), { colors: [Color(0xeeeeee)] }),
    await shapeRepr('box', meshBox(400), {
      colors: [Color(0x999999)],
      transforms: [Mat4.fromTranslation(Mat4(), Vec3.create(0, 0, 200))],
    }),
  ],
};

async function primitivesScene() {
  return [
    await shapeRepr('mesh', meshPrimitives()),
    await shapeRepr('backdrop', meshBackdrop(12, -2), { colors: [Color(0xcccccc)] }),
  ];
}

async function transparentScene() {
  return [
    await shapeRepr('mesh', meshPrimitives()),
    await shapeRepr('spheres', sphereGrid(2, 3), { props: { alpha: 0.5 } }),
  ];
}

/** the mesh primitives transparent (receivers) and emissive spheres, half of them transparent (emitters) */
async function transparentGlowScene() {
  return [
    await shapeRepr('mesh', meshPrimitives(), { props: { alpha: 0.5 } }),
    await shapeRepr('spheres', sphereGrid(2, 3), { size: 0.6, colors: [Color(0xffaa00)], props: { emissive: 0.8 } }),
    await shapeRepr('spheres-transparent', sphereGrid(1, 3), {
      size: 0.4,
      colors: [Color(0x00aaff)],
      props: { emissive: 0.8, alpha: 0.5 },
    }),
  ];
}

/** 1cbs's retinoic acid (REA) emissive as ball-and-stick (thin emitters) in its protein, a white cartoon */
async function ligandScene({ graphics }: SceneContext) {
  const structure = await exampleStructure('1cbs_updated.cif');
  const ligand = StructureSelection.unionStructure(
    StructureQuery.run(
      Queries.generators.atoms({
        residueTest: (ctx) => StructureProperties.atom.label_comp_id(ctx.element) === 'REA',
      }),
      structure,
    ),
  );
  return [
    await structureRepr(
      graphics,
      CartoonRepresentationProvider,
      structure,
      {},
      {
        name: 'uniform',
        params: { value: Color(0xffffff) },
      },
    ),
    await structureRepr(graphics, BallAndStickRepresentationProvider, ligand, { emissive: 1 }),
  ];
}

/** the center of 1cbs's retinoic acid (REA) */
const Rea = Vec3.create(22.07, 26.28, 20.21);
/** looking down -z at REA from 45 Å: the ligand at the center of the view */
const reaCamera = {
  target: Vec3.clone(Rea),
  position: Vec3.create(Rea[0], Rea[1], Rea[2] + 45),
  up: Vec3.create(0, 1, 0),
};

/**
 * 1cbs as a white cartoon in its molecular surface (a solid interior: caps where it is cut), REA emissive; with `clip`
 * a plane through REA facing the camera (the half toward it removed: a clip cap around the ligand), with
 * `emissiveSurface` the surface emissive too
 */
async function reaSurfaceScene({ graphics }: SceneContext, options: { clip?: boolean; emissiveSurface?: boolean }) {
  const structure = await exampleStructure('1cbs_updated.cif');
  const query = (test: (ctx: any) => boolean) =>
    StructureSelection.unionStructure(StructureQuery.run(Queries.generators.atoms({ residueTest: test }), structure));
  const ligand = query((ctx) => StructureProperties.atom.label_comp_id(ctx.element) === 'REA');
  const protein = StructureSelection.unionStructure(
    StructureQuery.run(
      Queries.generators.atoms({ entityTest: (ctx) => StructureProperties.entity.type(ctx.element) === 'polymer' }),
      structure,
    ),
  );
  const clip: Clip.Props = {
    variant: 'pixel',
    objects: options.clip
      ? [
          {
            type: 'plane',
            invert: false,
            position: Vec3.clone(Rea),
            rotation: { axis: Vec3.create(1, 0, 0), angle: 90 },
            scale: Vec3.create(1, 1, 1),
            transform: Mat4.identity(),
          },
        ]
      : [],
  };
  return [
    await structureRepr(
      graphics,
      CartoonRepresentationProvider,
      protein,
      {},
      {
        name: 'uniform',
        params: { value: Color(0xffffff) },
      },
    ),
    await structureRepr(
      graphics,
      MolecularSurfaceRepresentationProvider,
      protein,
      { clip, emissive: options.emissiveSurface ? 0.5 : 0 },
      { name: 'uniform', params: { value: Color(0xff3399) } },
    ),
    await structureRepr(graphics, BallAndStickRepresentationProvider, ligand, { emissive: 1 }),
  ];
}

/** transparent emissive spheres among the mesh primitives (bloom's transparent emitters) */
async function transparentEmissiveScene() {
  return [
    await shapeRepr('mesh', meshPrimitives()),
    await shapeRepr('spheres', sphereGrid(2, 3), {
      size: 0.6,
      colors: [Color(0x33aaff)],
      props: { emissive: 0.8, alpha: 0.5 },
    }),
  ];
}

async function emissiveScene() {
  return [
    await shapeRepr('mesh', meshPrimitives()),
    await shapeRepr('spheres', sphereGrid(2, 3), { size: 0.6, colors: [Color(0xffaa00)], props: { emissive: 0.8 } }),
  ];
}

/** Of six colors */
export const SkyboxFaceUrls = () => ({
  nx: colorImageUrl('#cc4444'),
  ny: colorImageUrl('#44cc44'),
  nz: colorImageUrl('#4444cc'),
  px: colorImageUrl('#cccc44'),
  py: colorImageUrl('#cc44cc'),
  pz: colorImageUrl('#44cccc'),
});

/** 8x8 PNG, split diagonally into two colors if `color2` is given */
export function colorImageUrl(color: string, color2?: string) {
  const canvas = document.createElement('canvas');
  canvas.width = canvas.height = 8;
  const ctx = canvas.getContext('2d')!;
  ctx.fillStyle = color;
  ctx.fillRect(0, 0, 8, 8);
  if (color2) {
    ctx.fillStyle = color2;
    ctx.beginPath();
    ctx.moveTo(8, 0);
    ctx.lineTo(8, 8);
    ctx.lineTo(0, 8);
    ctx.fill();
  }
  return canvas.toDataURL('image/png');
}

function pp(
  id: string,
  postprocessing: PartialCanvas3DProps['postprocessing'],
  scene = primitivesScene,
  extra?: Partial<VisualTestCase>,
): VisualTestCase {
  return {
    id: `postprocessing/${id}`,
    canvasProps: { postprocessing },
    view: ObliqueView,
    scene,
    ...extra,
  };
}

export const PostprocessingCases: VisualTestCase[] = [
  pp('none/primitives', {}),
  pp('occlusion/default', { occlusion: { name: 'on', params: ssao } }, primitivesScene, { tags: ['smoke'] }),
  pp('occlusion/multi-scale', { occlusion: { name: 'on', params: { ...ssao, multiScale } } }),
  // half resolution by default, upsampled with the depth
  pp('occlusion/multi-scale-full-resolution', {
    occlusion: { name: 'on', params: { ...ssao, multiScale, resolutionScale: 1 } },
  }),
  multiScaleLadderCase(0),
  multiScaleLadderCase(1),
  multiScaleLadderCase(2),
  multiScaleLadderCase(3),
  // a depth bias of 0 blurs nothing: the blur passes are skipped
  pp('occlusion/no-blur', { occlusion: { name: 'on', params: { ...ssao, blurDepthBias: 0 } } }),
  nearPlaneCase,
  flatSlantCase,
  pp('occlusion/transparent', { occlusion: { name: 'on', params: ssao } }, transparentScene, { requires: Impostor }),
  pp('shadow/default', { shadow: { name: 'on', params: { ...shadow, steps: 4 } } }),
  pp('outline/default', { outline: { name: 'on', params: outline } }, primitivesScene, { tags: ['smoke'] }),
  pp(
    'outline/transparent',
    { outline: { name: 'on', params: { ...outline, includeTransparent: true } } },
    transparentScene,
    { requires: Impostor },
  ),
  pp('dof/plane', { dof: { name: 'on', params: { ...dof, mode: 'plane' } } }),
  pp('dof/sphere', { dof: { name: 'on', params: { ...dof, mode: 'sphere' } } }),
  // no reach: the one sample on the pixel
  pp('dof/no-spread', { dof: { name: 'on', params: { ...dof, blurReach: 0 } } }),
  // straight to the drawing buffer, by a draw pass never resized (its texture size from its creation)
  pp('dof/canvas', { dof: { name: 'on', params: { ...dof, mode: 'plane' } } }, primitivesScene, { capture: 'canvas' }),
  // with antialiasing, which runs after DOF
  pp('dof/antialiasing', {
    dof: { name: 'on', params: { ...dof, mode: 'plane' } },
    antialiasing: { name: 'fxaa', params: PD.getDefaultValues(FxaaParams) },
  }),
  pp('antialiasing/fxaa', { antialiasing: { name: 'fxaa', params: PD.getDefaultValues(FxaaParams) } }),
  pp('antialiasing/smaa', { antialiasing: { name: 'smaa', params: PD.getDefaultValues(SmaaParams) } }),
  pp('sharpening/cas', { sharpening: { name: 'on', params: PD.getDefaultValues(CasParams) } }),
  pp('bloom/luminosity', { bloom: { name: 'on', params: { ...bloom, mode: 'luminosity', threshold: 0.5 } } }),
  pp('bloom/emissive', { bloom: { name: 'on', params: { ...bloom, mode: 'emissive' } } }, emissiveScene, {
    tags: ['smoke'],
    requires: Impostor,
  }),
  // on black, every level (radius 1): the glow's reach, a wide halo around the emissive spheres
  {
    ...pp('bloom/emissive-wide', {}, emissiveScene, { requires: Impostor }),
    canvasProps: {
      renderer: { backgroundColor: Color(0x000000) },
      postprocessing: { bloom: { name: 'on', params: { ...bloom, mode: 'emissive', reach: 0.25 } } },
    },
  },
  // transparent emitters: their glow (emissive mode, `transparency` on, the default), and the luminosity of the
  // composited transparent layer (luminosity mode), on black
  {
    ...pp('bloom/transparent-emissive', {}, transparentEmissiveScene, { requires: Impostor }),
    canvasProps: {
      renderer: { backgroundColor: Color(0x000000) },
      postprocessing: { bloom: { name: 'on', params: { ...bloom, mode: 'emissive', reach: 0.035 } } },
    },
  },
  {
    ...pp('bloom/transparent-luminosity', {}, transparentEmissiveScene, { requires: Impostor }),
    canvasProps: {
      renderer: { backgroundColor: Color(0x000000) },
      postprocessing: { bloom: { name: 'on', params: { ...bloom, mode: 'luminosity', threshold: 0.4 } } },
    },
  },
  // the emissive spheres' light on the geometry near them, alone and with a wide bloom on black
  pp(
    'glow-light/emissive',
    {
      glowLight: { name: 'on', params: { ...glowLight, intensity: 2, radius: 1 } },
      bloom: { name: 'off', params: {} },
    },
    emissiveScene,
    { requires: Impostor },
  ),
  // transparent emitters (blue) and receivers (the mesh primitives), per transparency mode: the light of the
  // transparent emitters at their own depth, the transparent surfaces' own at their front, on black
  ...(['blended', 'wboit', 'dpoit'] as const).map(
    (transparency): VisualTestCase => ({
      ...pp(`glow-light/transparent-${transparency}`, {}, transparentGlowScene, { requires: Impostor }),
      contextProps: { transparency },
      canvasProps: {
        renderer: { backgroundColor: Color(0x000000) },
        postprocessing: {
          glowLight: { name: 'on', params: { ...glowLight, intensity: 3, radius: 1.5 } },
          bloom: { name: 'off', params: {} },
        },
      },
    }),
  ),
  // a ligand's glow on its protein at the defaults (thin emitters: every pixel of theirs in the cells), on black
  {
    ...pp('glow-light/ligand', {}),
    scene: ligandScene,
    view: { ...ObliqueView, zoom: 2 },
    canvasProps: {
      renderer: { backgroundColor: Color(0x000000) },
      postprocessing: { glowLight: { name: 'on', params: glowLight }, bloom: { name: 'off', params: {} } },
    },
  },
  // regressions of real scenes (each an artefact once): a clip cap lit around the ligand, smooth (no cell edges)
  {
    ...pp('glow-light/clip-cap', {}),
    scene: (ctx) => reaSurfaceScene(ctx, { clip: true }),
    camera: reaCamera,
    canvasProps: {
      renderer: { backgroundColor: Color(0x000000) },
      postprocessing: {
        glowLight: { name: 'on', params: { ...glowLight, intensity: 2, radius: 11 } },
        bloom: { name: 'off', params: {} },
      },
    },
  },
  // the near plane through the ligand: its cap (a solid interior) unlit, the pocket's walls and the ligand lit
  {
    ...pp('glow-light/near-cap', {}),
    scene: (ctx) => reaSurfaceScene(ctx, {}),
    // the near plane at the camera distance less the radius: 0.5 Å in front of the ligand's center (the far plane by
    // the scene, `clipFar` off)
    camera: { ...reaCamera, radius: 0.5, clipFar: false },
    canvasProps: {
      renderer: { backgroundColor: Color(0x000000) },
      postprocessing: {
        glowLight: { name: 'on', params: { ...glowLight, intensity: 2, radius: 11 } },
        bloom: { name: 'off', params: {} },
      },
    },
  },
  // a whole emissive surface: every cell lit, low intensity (it lights itself everywhere)
  {
    ...pp('glow-light/emissive-surface', {}),
    scene: (ctx) => reaSurfaceScene(ctx, { emissiveSurface: true }),
    canvasProps: {
      renderer: { backgroundColor: Color(0x000000) },
      postprocessing: {
        glowLight: { name: 'on', params: { ...glowLight, intensity: 0.2, radius: 11 } },
        bloom: { name: 'off', params: {} },
      },
    },
  },
  // a large radius zoomed in: the largest cells, the light still smooth
  {
    ...pp('glow-light/wide-zoom', {}),
    scene: ligandScene,
    view: { ...ObliqueView, zoom: 3 },
    canvasProps: {
      renderer: { backgroundColor: Color(0x000000) },
      postprocessing: {
        glowLight: { name: 'on', params: { ...glowLight, intensity: 0.5, radius: 30 } },
        bloom: { name: 'off', params: {} },
      },
    },
  },
  // gathered at the full resolution (the default half, upsampled by depth)
  pp(
    'glow-light/full-resolution',
    {
      glowLight: { name: 'on', params: { ...glowLight, intensity: 2, radius: 1, halfResolution: false } },
      bloom: { name: 'off', params: {} },
    },
    emissiveScene,
    { requires: Impostor },
  ),
  {
    ...pp('glow-light/bloom', {}, emissiveScene, { requires: Impostor }),
    canvasProps: {
      renderer: { backgroundColor: Color(0x000000) },
      postprocessing: {
        glowLight: { name: 'on', params: { ...glowLight, intensity: 2, radius: 1 } },
        bloom: { name: 'on', params: { ...bloom, mode: 'emissive', reach: 0.25 } },
      },
    },
  },
  // each eye its own projection and rectangle (its cells read within it)
  {
    ...pp('stereo/glow-light', {}, emissiveScene, { requires: Impostor }),
    canvasProps: {
      camera: { stereo: Stereo },
      postprocessing: {
        glowLight: { name: 'on', params: { ...glowLight, intensity: 2, radius: 1 } },
        bloom: { name: 'off', params: {} },
      },
    },
    ...StereoCapture,
  },
  // the transparent layer's SSAO under illumination (the opaque layer's traced), drawn with its input
  {
    ...pp('occlusion/illumination-transparent', {}, transparentScene),
    canvasProps: {
      illumination: { enabled: true, maxIterations: 3 },
      postprocessing: { occlusion: { name: 'on', params: ssao } },
    },
    requires: ['illumination', ...Impostor],
  },
  // outlines left out under illumination
  {
    ...pp('outline/illumination-ignored', {}),
    canvasProps: {
      illumination: { enabled: true, maxIterations: 3, ignoreOutline: true },
      postprocessing: { outline: { name: 'on', params: outline } },
    },
    requires: ['illumination'],
  },
  // bloom under illumination: its producer seeded from the lit colour
  {
    ...pp('bloom/illumination-luminosity', {
      bloom: { name: 'on', params: { ...bloom, mode: 'luminosity', threshold: 0.5 } },
    }),
    canvasProps: {
      illumination: { enabled: true, maxIterations: 3 },
      postprocessing: { bloom: { name: 'on', params: { ...bloom, mode: 'luminosity', threshold: 0.5 } } },
    },
    requires: ['illumination'],
  },
  {
    ...pp('bloom/illumination-emissive', {}, emissiveScene),
    canvasProps: {
      illumination: { enabled: true, maxIterations: 3 },
      postprocessing: { bloom: { name: 'on', params: { ...bloom, mode: 'emissive' } } },
    },
    requires: ['illumination', ...Impostor],
  },
  pp('background/horizontal-gradient', {
    background: {
      variant: {
        name: 'horizontalGradient',
        params: { topColor: Color(0x88aadd), bottomColor: Color(0xffffff), ratio: 0.5, coverage: 'viewport' },
      },
    },
  }),
  pp('background/radial-gradient', {
    background: {
      variant: {
        name: 'radialGradient',
        params: { centerColor: Color(0xffffff), edgeColor: Color(0x999999), ratio: 0.5, coverage: 'viewport' },
      },
    },
  }),
  pp('background/skybox', {
    background: {
      variant: {
        name: 'skybox',
        params: {
          faces: {
            name: 'urls',
            params: SkyboxFaceUrls(),
          },
          blur: 0,
          rotation: { x: 0, y: 0, z: 0 },
          opacity: 1,
          saturation: 0,
          lightness: 0,
        },
      },
    },
  }),
  pp('background/image', {
    background: {
      variant: {
        name: 'image',
        params: {
          source: { name: 'url', params: colorImageUrl('#88aadd', '#ffffff') },
          blur: 0,
          opacity: 1,
          saturation: 0,
          lightness: 0,
          coverage: 'viewport',
        },
      },
    },
  }),
  pp('background/image-blur', {
    background: {
      variant: {
        name: 'image',
        params: {
          source: { name: 'url', params: colorImageUrl('#88aadd', '#ffffff') },
          blur: 0.3,
          opacity: 1,
          saturation: 0,
          lightness: 0,
          coverage: 'viewport',
        },
      },
    },
  }),
  pp('combined/occlusion-outline-smaa', {
    occlusion: { name: 'on', params: ssao },
    outline: { name: 'on', params: outline },
    antialiasing: { name: 'smaa', params: PD.getDefaultValues(SmaaParams) },
  }),
  pp('combined/dof-fxaa-cas', {
    dof: { name: 'on', params: { ...dof, mode: 'plane' } },
    antialiasing: { name: 'fxaa', params: PD.getDefaultValues(FxaaParams) },
    sharpening: { name: 'on', params: PD.getDefaultValues(CasParams) },
  }),
  // the output chain under multi-sampling and illumination: antialiasing and DOF per sample, sharpening once on the
  // average
  ...chained('multi-sample', { multiSample: { mode: 'on', sampleLevel: 2 } }),
  ...chained('illumination', { illumination: { enabled: true, maxIterations: 3 } }, { requires: ['illumination'] }),
  ...chained(
    'illumination-multi-sample',
    { illumination: { enabled: true, maxIterations: 3 }, multiSample: { mode: 'on', sampleLevel: 2 } },
    { requires: ['illumination'] },
  ),
  // side-by-side stereo: the eyes' views share a target, each effect reads within its eye's (no bleed at the seam)
  ...chained('stereo', { camera: { stereo: Stereo } }, StereoCapture),
  // stereo with what reads its eye's rectangle besides the chain's bounds: spherical DOF's focus (its view's own uv),
  // the compose's widening of thick outlines (no outline of one eye widened into the other's at the seam)
  {
    ...pp('stereo/dof-sphere', { dof: { name: 'on', params: { ...dof, mode: 'sphere' } } }),
    canvasProps: {
      camera: { stereo: Stereo },
      postprocessing: { dof: { name: 'on', params: { ...dof, mode: 'sphere' } } },
    },
    ...StereoCapture,
  },
  {
    // 0.026 of 192 pixels: 5 pixels wide
    ...pp('stereo/outline-thick', { outline: { name: 'on', params: { ...outline, width: 0.026 } } }),
    canvasProps: {
      camera: { stereo: Stereo },
      postprocessing: { outline: { name: 'on', params: { ...outline, width: 0.026 } } },
    },
    ...StereoCapture,
  },
  pp('chromatic-aberration/on', chromaticAberration.postprocessing),
  pp('color-grading/on', colorGrading.postprocessing),
  pp('vignette/on', vignette.postprocessing),
  pp('color-vision/deuteranopia', colorVision('deutan').postprocessing),
  pp('color-vision/achromatopsia', colorVision('achromatopsia').postprocessing),
  pp('pixelate/on', pixelate(1 / 32, 0).postprocessing),
  pp('pixelate/levels', pixelate(6 / 256, 4).postprocessing),
  // each eye its own blocks, about its center (its rectangle's, `uBounds`)
  {
    ...pp('stereo/pixelate', pixelate(1 / 32, 0).postprocessing),
    canvasProps: { camera: { stereo: Stereo }, postprocessing: pixelate(1 / 32, 0).postprocessing },
    ...StereoCapture,
  },
  // a wide, faint bloom on black: its halo's 8-bit steps dithered by the output step (the light in half-float up to it)
  {
    ...pp('output/dither', {}, emissiveScene, { requires: Impostor }),
    canvasProps: {
      renderer: { backgroundColor: Color(0x000000) },
      postprocessing: { bloom: { name: 'on', params: { ...bloom, mode: 'emissive', reach: 0.25 } } },
    },
  },
  // a flat grey background with a bloom (the output step on half-float): the background one colour, not dithered (a
  // channel at an 8-bit value is left as it is)
  {
    ...pp('output/flat-background', {}, emissiveScene, { requires: Impostor }),
    canvasProps: {
      renderer: { backgroundColor: Color(0x808080) },
      postprocessing: { bloom: { name: 'on', params: { ...bloom, mode: 'emissive' } } },
    },
  },
  pp('tone-mapping/agx', toneMapping('agx').postprocessing),
  pp('tone-mapping/aces', toneMapping('aces').postprocessing),
  pp('tone-mapping/neutral', toneMapping('neutral').postprocessing),
  // extended Reinhard at white 1: the colours unchanged (as without tone mapping)
  pp('tone-mapping/reinhard', toneMapping('reinhard').postprocessing),
  // on black with a wide bloom, a stop up, AgX: the bright cores rolled off toward white (the neon look)
  {
    ...pp('tone-mapping/bloom', {}, emissiveScene, { requires: Impostor }),
    canvasProps: {
      renderer: { backgroundColor: Color(0x000000) },
      postprocessing: {
        bloom: { name: 'on', params: { ...bloom, mode: 'emissive', reach: 0.25 } },
        ...effectProps(ToneMappingEffect, {
          name: 'on',
          params: { ...PD.getDefaultValues(ToneMappingParams), operator: 'agx', exposure: 1 },
        }).postprocessing,
      },
    },
  },
  // the light above white kept to the output step (half-float), its white at 8, AgX: the emitters' cores and the bloom
  // rolled off within it, their hue kept, not clipped to white
  {
    ...pp('tone-mapping/bloom-white', {}, emissiveScene, { requires: Impostor }),
    canvasProps: {
      renderer: { backgroundColor: Color(0x000000) },
      postprocessing: {
        bloom: { name: 'on', params: { ...bloom, mode: 'emissive', reach: 0.25 } },
        ...effectProps(ToneMappingEffect, {
          name: 'on',
          params: { ...PD.getDefaultValues(ToneMappingParams), operator: 'agx', exposure: 1, white: 8 },
        }).postprocessing,
      },
    },
  },
  // as `bloom-white`, extended Reinhard: the emitters compressed by their luminance, their hue kept (not toward white)
  {
    ...pp('tone-mapping/bloom-white-reinhard', {}, emissiveScene, { requires: Impostor }),
    canvasProps: {
      renderer: { backgroundColor: Color(0x000000) },
      postprocessing: {
        bloom: { name: 'on', params: { ...bloom, mode: 'emissive', reach: 0.25 } },
        ...effectProps(ToneMappingEffect, {
          name: 'on',
          params: { ...PD.getDefaultValues(ToneMappingParams), operator: 'reinhard', exposure: 1, white: 8 },
        }).postprocessing,
      },
    },
  },
  // each eye its own vignette, round about its center (its rectangle's, `uBounds`)
  {
    ...pp('stereo/vignette', vignette.postprocessing),
    canvasProps: { camera: { stereo: Stereo }, postprocessing: vignette.postprocessing },
    ...StereoCapture,
  },
  // the frame after the camera turned: blurred along the motion, reprojected from depth (a canvas frame: an image pass
  // has no view, nor its previous frame)
  {
    ...pp('motion-blur/turn', motionBlur.postprocessing),
    capture: 'canvas',
    cameraMotion: { turn: 0.04 },
  },
  // the camera still: the image as without it
  { ...pp('motion-blur/still', motionBlur.postprocessing), capture: 'canvas' },
  // once on the average of the samples (`phase: 'output'`)
  {
    ...pp('chromatic-aberration/multi-sample', {}),
    canvasProps: { ...chromaticAberration, multiSample: { mode: 'on', sampleLevel: 2 } },
  },
  // each eye's centre the aberration's, its reads within the eye's view (no bleed at the seam)
  {
    ...pp('stereo/chromatic-aberration', {}),
    ...StereoCapture,
    canvasProps: { ...chromaticAberration, camera: { stereo: Stereo } },
  },
  {
    ...pp('stereo/bloom', {}),
    ...StereoCapture,
    canvasProps: {
      camera: { stereo: Stereo },
      postprocessing: { bloom: { name: 'on', params: { ...bloom, mode: 'luminosity', threshold: 0.5 } } },
    },
  },
];

/** The output chain's effects (antialiasing, sharpening, DOF; with SSAO and outlines) drawn with `canvasProps` */
function chained(id: string, canvasProps: PartialCanvas3DProps, extra?: Partial<VisualTestCase>): VisualTestCase[] {
  const chains: [string, PartialCanvas3DProps['postprocessing']][] = [
    [
      'fxaa-cas',
      {
        antialiasing: { name: 'fxaa', params: PD.getDefaultValues(FxaaParams) },
        sharpening: { name: 'on', params: PD.getDefaultValues(CasParams) },
      },
    ],
    [
      'smaa-dof',
      {
        dof: { name: 'on', params: { ...dof, mode: 'plane' } },
        antialiasing: { name: 'smaa', params: PD.getDefaultValues(SmaaParams) },
      },
    ],
    [
      'occlusion-outline-smaa-cas',
      {
        occlusion: { name: 'on', params: ssao },
        outline: { name: 'on', params: outline },
        antialiasing: { name: 'smaa', params: PD.getDefaultValues(SmaaParams) },
        sharpening: { name: 'on', params: PD.getDefaultValues(CasParams) },
      },
    ],
  ];
  return chains.map(([name, postprocessing]) => ({
    ...pp(`${id}/${name}`, postprocessing),
    canvasProps: { ...canvasProps, postprocessing },
    ...extra,
  }));
}

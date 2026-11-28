/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author Alexander Rose <alexander.rose@weirdbyte.de>
 */

import type { Canvas3DProps } from '@molstar/graphics/canvas3d/canvas3d';
import { BloomParams } from '@molstar/graphics/canvas3d/passes/bloom';
import { CasParams } from '@molstar/graphics/canvas3d/passes/cas';
import { DofParams } from '@molstar/graphics/canvas3d/passes/dof';
import { FxaaParams } from '@molstar/graphics/canvas3d/passes/fxaa';
import { GlowLightParams } from '@molstar/graphics/canvas3d/passes/params';
import { IlluminationParams } from '@molstar/graphics/canvas3d/passes/illumination';
import { OutlineParams } from '@molstar/graphics/canvas3d/passes/outline';
import { PostprocessingParams, type PostprocessingProps } from '@molstar/graphics/canvas3d/passes/postprocessing';
import { ShadowParams } from '@molstar/graphics/canvas3d/passes/shadow';
import { SmaaParams } from '@molstar/graphics/canvas3d/passes/smaa';
import { SsaoParams } from '@molstar/graphics/canvas3d/passes/ssao';
import type { RepresentationProvider } from '@molstar/graphics/repr/representation';
import { BallAndStickRepresentationProvider } from '@molstar/graphics/repr/structure/representation/ball-and-stick';
import { CartoonRepresentationProvider } from '@molstar/graphics/repr/structure/representation/cartoon';
import { GaussianSurfaceRepresentationProvider } from '@molstar/graphics/repr/structure/representation/gaussian-surface';
import { MolecularSurfaceRepresentationProvider } from '@molstar/graphics/repr/structure/representation/molecular-surface';
import { SpacefillRepresentationProvider } from '@molstar/graphics/repr/structure/representation/spacefill';
import { ParamDefinition as PD } from '@molstar/core/util/param-definition';
import { structureRepr } from '../visual/scenes/structure.js';
import type { BenchmarkCase } from './framework.js';
import { getStructure, LargeSize, type RenderInput, renderCase } from './render.js';

// GPU time per pass (`--gpu-timing`), not in the default runs (`--filter 'passes/*'`): each pass on its own over a
// scene filling a 2560x1440 canvas, so that full-screen passes stand out of the noise; the geometry cases draw the
// opaque pass alone (no postprocessing, no antialiasing), the others add one pass to `passes/spheres`

const ssao = PD.getDefaultValues(SsaoParams);

/** postprocessing with every pass off, `pass` on */
function postprocessing(pass: Partial<PostprocessingProps> = {}): Partial<Canvas3DProps> {
  return {
    postprocessing: {
      ...PD.getDefaultValues(PostprocessingParams),
      occlusion: { name: 'off', params: {} },
      antialiasing: { name: 'off', params: {} },
      bloom: { name: 'off', params: {} },
      ...pass,
    },
  };
}

/** 7qpd zoomed in to fill the canvas, as `providers` */
function scene(
  providers: { provider: RepresentationProvider<any, any, any>; props?: object }[],
  input: Partial<RenderInput> = {},
): () => Promise<RenderInput> {
  return async () => {
    const s = await getStructure();
    return {
      size: LargeSize,
      zoom: 0.6,
      scene: (g) => Promise.all(providers.map(({ provider, props }) => structureRepr(g, provider, s, props ?? {}))),
      props: postprocessing(),
      ...input,
    };
  };
}

const spheres = [{ provider: SpacefillRepresentationProvider }];
/** a cartoon inside a transparent molecular surface: the transparent passes over opaque geometry */
const transparent = [
  { provider: CartoonRepresentationProvider },
  { provider: MolecularSurfaceRepresentationProvider, props: { alpha: 0.5 } },
];

const pass = (id: string, description: string, props: Partial<PostprocessingProps>) =>
  renderCase(`passes/${id}`, `spacefill with ${description}`, scene(spheres, { props: postprocessing(props) }));

/** every atom emissive (the glow light's gather finds light in every cell: its most work) */
const emissiveSpheres = [{ provider: SpacefillRepresentationProvider, props: { emissive: 0.3 } }];
const glowLight = PD.getDefaultValues(GlowLightParams);
const glowPass = (id: string, description: string, props: Partial<PostprocessingProps>) =>
  renderCase(
    `passes/${id}`,
    `spacefill, every atom emissive, with ${description}`,
    scene(emissiveSpheres, { props: postprocessing(props) }),
  );

export const PassCases: BenchmarkCase<any>[] = [
  renderCase('passes/mesh', 'cartoon (meshes)', scene([{ provider: CartoonRepresentationProvider }])),
  renderCase('passes/spheres', 'spacefill (sphere impostors)', scene(spheres)),
  // the impostor's parts apart: its shading, and its ray-sphere hit and depth write
  renderCase(
    'passes/spheres-ignore-light',
    'spacefill (sphere impostors) without lighting',
    scene([{ provider: SpacefillRepresentationProvider, props: { ignoreLight: true } }]),
  ),
  renderCase(
    'passes/spheres-approximate',
    'spacefill as approximate impostors (no ray-sphere hit, no depth write)',
    scene([{ provider: SpacefillRepresentationProvider, props: { approximate: true } }]),
  ),
  renderCase(
    'passes/cylinders',
    'ball-and-stick (sphere and cylinder impostors)',
    scene([{ provider: BallAndStickRepresentationProvider }]),
  ),
  renderCase(
    'passes/gaussian-surface',
    'Gaussian surface (GPU texture meshes)',
    scene([{ provider: GaussianSurfaceRepresentationProvider }]),
  ),
  renderCase('passes/marking', 'spacefill, everything highlighted', scene(spheres, { highlight: true })),
  // a video frame's scene (`video/*`): cartoon and ball-and-stick at 1080p with the default postprocessing (SSAO,
  // SMAA), one sample: what the video export renders per sample, by pass
  renderCase(
    'passes/video-scene',
    'cartoon and ball-and-stick at 1920x1080, the default postprocessing',
    scene([{ provider: CartoonRepresentationProvider }, { provider: BallAndStickRepresentationProvider }], {
      size: { width: 1920, height: 1080 },
      zoom: 1,
      props: { postprocessing: PD.getDefaultValues(PostprocessingParams) },
    }),
  ),
  // a moving frame of temporal multi-sampling (each forced frame restarts it): the scene, its hold and compose
  renderCase(
    'passes/temporal-moving',
    'spacefill with temporal multi-sampling, every frame a moving one',
    scene(spheres, { multiSample: 'temporal' }),
  ),
  pass('ssao', 'SSAO', { occlusion: { name: 'on', params: ssao } }),
  pass('ssao-multiscale', 'multi-scale SSAO (four levels)', {
    occlusion: {
      name: 'on',
      params: { ...ssao, multiScale: { name: 'on', params: SsaoParams.multiScale.map('on').defaultValue } },
    },
  }),
  pass('outline', 'outlines', { outline: { name: 'on', params: PD.getDefaultValues(OutlineParams) } }),
  pass('shadow', 'shadows (4 steps)', {
    shadow: { name: 'on', params: { ...PD.getDefaultValues(ShadowParams), steps: 4 } },
  }),
  pass('dof', 'depth of field', { dof: { name: 'on', params: PD.getDefaultValues(DofParams) } }),
  pass('bloom', 'bloom (luminosity)', {
    bloom: { name: 'on', params: { ...PD.getDefaultValues(BloomParams), mode: 'luminosity', threshold: 0.5 } },
  }),
  // the glow light against SSAO's cost: the default radius (6 Å: small cells at this zoom), a wide one (the largest
  // cells, the cheapest reduction), and beside bloom (which draws the emitters again, into a target of its own)
  glowPass('emissive', 'no pass (the emissive spheres alone)', {}),
  glowPass('glow-light', 'the glow light', { glowLight: { name: 'on', params: glowLight } }),
  glowPass('glow-light-wide', 'the glow light, radius 30 Å', {
    glowLight: { name: 'on', params: { ...glowLight, radius: 30 } },
  }),
  glowPass('glow-light-bloom', 'the glow light and bloom (emissive)', {
    glowLight: { name: 'on', params: glowLight },
    bloom: { name: 'on', params: { ...PD.getDefaultValues(BloomParams), mode: 'emissive' } },
  }),
  // an emissive cartoon in a transparent molecular surface (wboit): the transparent receivers' second gather, with
  // transparency on and off
  ...([true, false] as const).map((transparency) =>
    renderCase(
      `passes/glow-light-transparent${transparency ? '' : '-off'}`,
      `emissive cartoon in a transparent molecular surface (wboit), the glow light, transparency ${transparency ? 'on' : 'off'}`,
      scene(
        [
          { provider: CartoonRepresentationProvider, props: { emissive: 0.3 } },
          { provider: MolecularSurfaceRepresentationProvider, props: { alpha: 0.5 } },
        ],
        {
          transparency: 'wboit',
          props: postprocessing({ glowLight: { name: 'on', params: { ...glowLight, transparency } } }),
        },
      ),
    ),
  ),
  glowPass('bloom-emissive', 'bloom (emissive)', {
    bloom: { name: 'on', params: { ...PD.getDefaultValues(BloomParams), mode: 'emissive' } },
  }),
  pass('fxaa', 'FXAA', { antialiasing: { name: 'fxaa', params: PD.getDefaultValues(FxaaParams) } }),
  pass('smaa', 'SMAA', { antialiasing: { name: 'smaa', params: PD.getDefaultValues(SmaaParams) } }),
  pass('cas', 'sharpening (CAS)', { sharpening: { name: 'on', params: PD.getDefaultValues(CasParams) } }),
  ...(['blended', 'wboit', 'dpoit'] as const).map((mode) =>
    renderCase(
      `passes/transparency-${mode}`,
      `cartoon in a transparent molecular surface, ${mode} transparency`,
      scene(transparent, { transparency: mode }),
    ),
  ),
  renderCase(
    'passes/illumination',
    'cartoon with illumination: the first tracing iteration per frame (fixed quality)',
    scene([{ provider: CartoonRepresentationProvider }], {
      props: {
        ...postprocessing(),
        illumination: { ...PD.getDefaultValues(IlluminationParams), enabled: true, rendersPerFrame: [4, 4] },
      },
    }),
  ),
];

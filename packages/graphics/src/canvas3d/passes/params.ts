/**
 * Copyright (c) 2019-2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author Alexander Rose <alexander.rose@weirdbyte.de>
 * @author Áron Samuel Kovács <aron.kovacs@mail.muni.cz>
 * @author Ludovic Autin <ludovic.autin@gmail.com>
 * @author Gianluca Tomasello <giagitom@gmail.com>
 * @author David Sehnal <david.sehnal@gmail.com>
 */

// The passes' params apart from the passes: what the canvas's params (`Canvas3DParams`) and the effects' descriptors
// import, without the passes' code (a bundle composing no effect or optional pass has none of it). Each pass module
// re-exports its own.

import { ParamDefinition as PD } from '@molstar/core/util/param-definition';
import { Color } from '@molstar/core/util/color';

export const FxaaParams = {
  edgeThresholdMin: PD.Numeric(
    0.0312,
    { min: 0.0312, max: 0.0833, step: 0.0001 },
    { description: 'Trims the algorithm from processing darks.' },
  ),
  edgeThresholdMax: PD.Numeric(
    0.063,
    { min: 0.063, max: 0.333, step: 0.001 },
    { description: 'The minimum amount of local contrast required to apply algorithm.' },
  ),
  iterations: PD.Numeric(12, { min: 0, max: 16, step: 1 }, { description: 'Number of edge exploration steps.' }),
  subpixelQuality: PD.Numeric(
    0.3,
    { min: 0.0, max: 1.0, step: 0.01 },
    { description: 'Choose the amount of sub-pixel aliasing removal.' },
  ),
};

export type FxaaProps = PD.Values<typeof FxaaParams>;

export const SmaaParams = {
  edgeThreshold: PD.Numeric(0.1, { min: 0.05, max: 0.15, step: 0.01 }),
  maxSearchSteps: PD.Numeric(16, { min: 0, max: 32, step: 1 }),
};

export type SmaaProps = PD.Values<typeof SmaaParams>;

export const CasParams = {
  sharpness: PD.Numeric(0.5, { min: 0, max: 1, step: 0.05 }),
  denoise: PD.Boolean(true),
};

export type CasProps = PD.Values<typeof CasParams>;

export const DofParams = {
  blurSize: PD.Numeric(9, { min: 1, max: 32, step: 1 }),
  blurSpread: PD.Numeric(1.0, { min: 0.0, max: 10.0, step: 0.1 }),
  inFocus: PD.Numeric(
    0.0,
    { min: -5000.0, max: 5000.0, step: 1.0 },
    { description: 'Distance from the scene center that will be in focus' },
  ),
  PPM: PD.Numeric(
    20.0,
    { min: 0.0, max: 5000.0, step: 0.1 },
    { description: 'Size of the area that will be in focus' },
  ),
  center: PD.Select('camera-target', PD.arrayToOptions(['scene-center', 'camera-target'])),
  mode: PD.Select('plane', PD.arrayToOptions(['plane', 'sphere'])),
};

export type DofProps = PD.Values<typeof DofParams>;

export const BloomParams = {
  strength: PD.Numeric(1, { min: 0, max: 5, step: 0.1 }),
  // not `radius`: master's, which mixed five fixed levels' weights (0 its default, a full bloom), would read as the
  // smallest reach; a saved `radius` is dropped, the default taken. A quantity of the image, not of the chain's levels
  // (graphics spec, effects.md §1)
  reach: PD.Numeric(
    0.035,
    { min: 0, max: 0.25, step: 0.005 },
    {
      description:
        "How far the glow reaches, in heights of the image (0.1: a tenth of it); at most a quarter, and a large image's limited by the chain's depth",
    },
  ),
  threshold: PD.Numeric(
    0,
    { min: 0, max: 1, step: 0.01 },
    { description: 'Luminosity threshold', hideIf: (p) => p.mode === 'emissive' },
  ),
  knee: PD.Numeric(
    0.5,
    { min: 0, max: 1, step: 0.01 },
    {
      description: 'The softness of the threshold: the part of it below which the glow fades in',
      hideIf: (p) => p.mode === 'emissive',
    },
  ),
  mode: PD.Select('emissive', [
    ['luminosity', 'Luminosity'],
    ['emissive', 'Emissive'],
  ] as const),
  transparency: PD.Boolean(true, {
    description: 'Include transparent objects in emissive bloom',
    hideIf: (p) => p.mode !== 'emissive',
  }),
};

export type BloomProps = PD.Values<typeof BloomParams>;

export const GlowLightParams = {
  intensity: PD.Numeric(
    1,
    { min: 0, max: 5, step: 0.05 },
    { description: 'How much light the emissive objects cast on the geometry near them' },
  ),
  radius: PD.Numeric(
    6,
    { min: 1, max: 30, step: 0.5 },
    { description: 'The distance the light falls to a quarter at, in scene units (Å); it ends at three times it' },
  ),
  halfResolution: PD.Boolean(true, {
    description: 'Gathered at half the resolution and upsampled by depth: about a quarter of the cost',
  }),
  transparency: PD.Boolean(true, {
    description: 'Transparent objects cast the light and receive it (at their front surface)',
  }),
};

export type GlowLightProps = PD.Values<typeof GlowLightParams>;

/** max. array lengths in uniform blocks, see `SsaoParams` */
export const MaxSamples = 256;

export const MaxBlurKernelSize = 25;

export const SsaoParams = {
  samples: PD.Numeric(32, { min: 1, max: MaxSamples, step: 1 }),
  multiScale: PD.MappedStatic(
    'off',
    {
      on: PD.Group({
        levels: PD.ObjectList(
          {
            radius: PD.Numeric(5, { min: 0, max: 20, step: 0.1 }, { description: 'Final occlusion radius is 2^x' }),
            bias: PD.Numeric(1, { min: 0, max: 3, step: 0.1 }),
          },
          (o) => `${o.radius}, ${o.bias}`,
          {
            defaultValue: [
              { radius: 2, bias: 1 },
              { radius: 5, bias: 1 },
              { radius: 8, bias: 1 },
              { radius: 11, bias: 1 },
            ],
          },
        ),
        nearThreshold: PD.Numeric(10, { min: 0, max: 50, step: 1 }),
        farThreshold: PD.Numeric(1500, { min: 0, max: 10000, step: 100 }),
      }),
      off: PD.Group({}),
    },
    { cycle: true },
  ),
  radius: PD.Numeric(
    5,
    { min: 0, max: 20, step: 0.1 },
    { description: 'Final occlusion radius is 2^x', hideIf: (p) => p?.multiScale.name === 'on' },
  ),
  bias: PD.Numeric(0.8, { min: 0, max: 3, step: 0.1 }),
  blurKernelSize: PD.Numeric(15, { min: 1, max: MaxBlurKernelSize, step: 2 }),
  blurDepthBias: PD.Numeric(0.5, { min: 0, max: 1, step: 0.01 }),
  resolutionScale: PD.Numeric(
    0.5,
    { min: 0.1, max: 1, step: 0.05 },
    {
      description:
        'Resolution of the occlusion relative to the drawing buffer, at most that of CSS pixels (high pixel ratios), ' +
        'upsampled with the depth',
    },
  ),
  color: PD.Color(Color(0x000000)),
  transparentThreshold: PD.Numeric(0.4, { min: 0, max: 1, step: 0.05 }),
};

export type SsaoProps = PD.Values<typeof SsaoParams>;

export const OutlineParams = {
  scale: PD.Numeric(1, { min: 1, max: 5, step: 1 }),
  threshold: PD.Numeric(0.33, { min: 0.01, max: 1, step: 0.01 }),
  color: PD.Color(Color(0x000000)),
  includeTransparent: PD.Boolean(true, { description: 'Whether to show outline for transparent objects' }),
};

export type OutlineProps = PD.Values<typeof OutlineParams>;

export const ShadowParams = {
  steps: PD.Numeric(1, { min: 1, max: 64, step: 1 }),
  maxDistance: PD.Numeric(3, { min: 0, max: 256, step: 1 }),
  tolerance: PD.Numeric(1.0, { min: 0.0, max: 10.0, step: 0.1 }),
};

export type ShadowProps = PD.Values<typeof ShadowParams>;

export const MultiSampleParams = {
  mode: PD.Select('temporal', [
    ['off', 'Off'],
    ['on', 'On'],
    ['temporal', 'Temporal'],
  ]),
  sampleLevel: PD.Numeric(2, { min: 0, max: 5, step: 1 }, { description: 'Take 2^level samples.' }),
  reduceFlicker: PD.Boolean(true, {
    description: 'Reduce flicker in "temporal" mode when marking is disabled (i.e. drawn as part of the scene).',
  }),
  reuseOcclusion: PD.Boolean(true, { description: 'Reuse occlusion data. It is faster but has some artefacts.' }),
};

export type MultiSampleProps = PD.Values<typeof MultiSampleParams>;

export const TracingParams = {
  rendersPerFrame: PD.Interval(
    [1, 16],
    { min: 1, max: 64, step: 1 },
    {
      description:
        'Number of rays per pixel each frame. May be adjusted to reach targetFps but will stay within given interval.',
    },
  ),
  targetFps: PD.Numeric(
    30,
    { min: 0, max: 120, step: 0.1 },
    { description: 'Target FPS per frame. If observed FPS is lower or higher, some parameters may get adjusted.' },
  ),
  steps: PD.Numeric(32, { min: 1, max: 1024, step: 1 }, { isEssential: true }),
  refineSteps: PD.Numeric(
    4,
    { min: 0, max: 8, step: 1 },
    { description: 'Number of refine steps per ray hit. May be lower to reach targetFps.' },
  ),
  rayDistance: PD.Numeric(
    256,
    { min: 1, max: 8192, step: 1 },
    { description: 'Maximum distance a ray can travel (in world units).' },
  ),
  thicknessMode: PD.Select('auto', PD.arrayToOptions(['auto', 'fixed'] as const)),
  minThickness: PD.Numeric(0.5, { min: 0.1, max: 16, step: 0.1 }, { hideIf: (p) => p.thicknessMode === 'fixed' }),
  thicknessFactor: PD.Numeric(1, { min: 0.1, max: 2, step: 0.05 }, { hideIf: (p) => p.thicknessMode === 'fixed' }),
  thickness: PD.Numeric(4, { min: 0.1, max: 512, step: 0.1 }, { hideIf: (p) => p.thicknessMode === 'auto' }),
  bounces: PD.Numeric(
    4,
    { min: 1, max: 32, step: 1 },
    { description: 'Number of bounces for each ray.', isEssential: true },
  ),
  shadowEnable: PD.Boolean(false),
  shadowSoftness: PD.Numeric(0.1, { min: 0.01, max: 1.0, step: 0.01 }),
  shadowThickness: PD.Numeric(
    0.5,
    { min: 0.0, max: 32, step: 0.1 },
    { description: 'Thickness of the shadow casting geometry. Set to 0.0 for automatic estimation.' },
  ),
};

export type TracingProps = PD.Values<typeof TracingParams>;

// A form shows the essential rows first, the rest under Advanced: the switch, then what a person tunes first (the
// quality of a ray, its bounces, the denoising). A form draws the group by its switch (`switchedBy: 'enabled'`, where
// the group is made).
export const IlluminationParams = {
  enabled: PD.Boolean(false, { isEssential: true }),
  maxIterations: PD.Numeric(
    5,
    { min: 0, max: 16, step: 1 },
    { description: 'Maximum number of tracing iterations. Final iteration count is 2^x.' },
  ),
  denoise: PD.Boolean(true, { isEssential: true }),
  denoiseThreshold: PD.Interval(
    [0.15, 1],
    { min: 0, max: 4, step: 0.01 },
    {
      description: 'Threshold for denoising. Automatically adjusted within given interval based on current iteration.',
    },
  ),
  ignoreOutline: PD.Boolean(true, {
    description:
      'Ignore outline in illumination pass where it is generally not needed for visual clarity. Useful when illumination is often toggled on/off.',
  }),
  ...TracingParams,
};

export type IlluminationProps = PD.Values<typeof IlluminationParams>;

export const ClipGhostParams = {
  color: PD.Color(Color(0x8c8c8c)),
  alpha: PD.Numeric(0.15, { min: 0, max: 1, step: 0.01 }, { description: 'Opacity of the ghost.' }),
  edgeAlpha: PD.Numeric(0.5, { min: 0, max: 1, step: 0.01 }, { description: 'Opacity of the ghost’s edges.' }),
  resolution: PD.Numeric(
    0.5,
    { min: 0.25, max: 1, step: 0.25 },
    { description: 'Resolution of the ghost relative to the drawing buffer (a ghost is faint, its cost per pixel).' },
  ),
};

export type ClipGhostProps = PD.Values<typeof ClipGhostParams>;

export const ClipGhostOptionParams = PD.MappedStatic(
  'off',
  { on: PD.Group(ClipGhostParams), off: PD.Group({}) },
  { cycle: true, description: 'What the clip objects remove drawn as a faint ghost: a tint and its edges.' },
);

export type ClipGhostOption = PD.Values<{ clipGhost: typeof ClipGhostOptionParams }>['clipGhost'];

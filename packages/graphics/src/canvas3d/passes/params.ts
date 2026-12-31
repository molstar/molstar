/**
 * Copyright (c) 2019-2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author Alexander Rose <alexander.rose@weirdbyte.de>
 * @author Áron Samuel Kovács <aron.kovacs@mail.muni.cz>
 * @author Ludovic Autin <ludovic.autin@gmail.com>
 * @author Gianluca Tomasello <giagitom@gmail.com>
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
  // not master's `blurSize` and `blurSpread` (taps in CSS pixels and their spacing): a size of the image (graphics
  // spec, effects.md §1), their saved values dropped and the default taken
  blurReach: PD.Numeric(
    0.004,
    { min: 0, max: 0.15, step: 0.0005 },
    {
      description:
        'How far the out-of-focus blur reaches, in heights of the image (0.004: about 4 pixels at 1080 pixels)',
    },
  ),
  inFocus: PD.Numeric(
    0.0,
    { min: -5000.0, max: 5000.0, step: 1.0 },
    { description: 'Distance from the scene center that will be in focus' },
  ),
  // not master's `PPM`: the same length, named for what it is (graphics spec, effects.md §1)
  focusRange: PD.Numeric(
    20.0,
    { min: 0.0, max: 5000.0, step: 0.1 },
    {
      description:
        'How far from the in-focus distance the blur grows to its full reach, in scene units (Å): the depth of the ' +
        'sharp region',
    },
  ),
  center: PD.Select('camera-target', PD.arrayToOptions(['scene-center', 'camera-target'])),
  mode: PD.Select('plane', PD.arrayToOptions(['plane', 'sphere'])),
};

export type DofProps = PD.Values<typeof DofParams>;

type ParamsRecord = Record<string, unknown>;

const isRecord = (v: unknown): v is ParamsRecord => typeof v === 'object' && v !== null && !Array.isArray(v);

/**
 * A renamed param whose old value converts exactly (graphics spec, effects.md §1): in a copy of the saved `params`,
 * `to` set from `from` when it is a finite number and `to` is not given; `from` is left for the normalization to drop
 * as any unknown key. `params` itself when there is nothing to map
 */
function mapRenamed(params: unknown, from: string, to: string, map: (v: number) => number): unknown {
  if (!isRecord(params)) return params;
  const v = params[from];
  if (typeof v !== 'number' || !Number.isFinite(v) || to in params) return params;
  return { ...params, [to]: map(v) };
}

const exp2 = (x: number) => 2 ** x;
const same = (x: number) => x;

/**
 * Saved depth-of-field params (a session, an MVS file) with master's `PPM` as `focusRange` (the same length). `params`
 * is not changed
 */
export function migrateDofParams(params: unknown): unknown {
  return mapRenamed(params, 'PPM', 'focusRange', same);
}

/**
 * Saved occlusion params (a session, an MVS file) with master's exponents as lengths: `radius` (2^x Å) as `distance`,
 * multi-scale `baseRadius` as `baseDistance`. `params` is not changed
 */
export function migrateSsaoParams(params: unknown): unknown {
  let p = mapRenamed(params, 'radius', 'distance', exp2);
  if (!isRecord(p)) return p;
  const multiScale = p.multiScale;
  if (isRecord(multiScale)) {
    const msParams = mapRenamed(multiScale.params, 'baseRadius', 'baseDistance', exp2);
    if (msParams !== multiScale.params) p = { ...p, multiScale: { ...multiScale, params: msParams } };
  }
  return p;
}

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

/**
 * The occlusion's blur at most this many of its texels a side (`SsaoParams.blurReach`): its loop's bound in the shaders
 * (`ssao-blur`); past it the blur is cut
 */
export const MaxBlurReach = 32;

/**
 * The occlusion's blur (`SsaoParams.blurReach`, in heights of the frame `frameHeight`, device pixels) in texels of
 * `1 / scale` pixels a side: whole texels (the blur reads its texels, nearest), at most `MaxBlurReach`
 */
export function getSsaoBlurTexels(blurReach: number, frameHeight: number, scale: number) {
  return Math.min(MaxBlurReach, Math.max(0, Math.round(blurReach * frameHeight * scale)));
}

/** The outlines' radius past their 1-pixel edges at most this many pixels: its loops' bound in the compose shaders */
export const MaxOutlineRadius = 16;

/**
 * The outlines' width (`OutlineParams.width`, in heights of the frame `frameHeight`, device pixels) as the radius in
 * pixels the compose program widens their 1-pixel edges by: `2r + 1` pixels wide, the odd width nearest it (at least a
 * pixel), at most `MaxOutlineRadius`
 */
export function getOutlineRadius(width: number, frameHeight: number) {
  return Math.min(MaxOutlineRadius, Math.max(0, Math.round((width * frameHeight - 1) / 2)));
}

/** Depth of field's blur at most this many samples a side, a row's or column's `2n + 1`: its loops' bound */
export const MaxDofSamples = 16;

/**
 * Depth of field's blur (`DofParams.blurReach`, in heights of the frame `frameHeight`, device pixels): `samples` a side,
 * a pixel apart (`spread`, in pixels) up to `MaxDofSamples`, then spread to reach it
 */
export function getDofSamples(blurReach: number, frameHeight: number) {
  const reach = Math.max(0, blurReach * frameHeight);
  const samples = Math.min(MaxDofSamples, Math.round(reach));
  return { samples, spread: samples > 0 ? reach / samples : 0 };
}

/** multi-scale SSAO's params, see `SsaoParams.multiScale` */
export const SsaoMultiScaleParams = {
  // not master's `baseRadius` (an exponent: 2^x Å): a length of the scene (graphics spec, effects.md §1)
  baseDistance: PD.Numeric(
    4,
    { min: 1 / 16, max: 2 ** 20 },
    {
      description:
        "A level's radius, in scene units (Å); the others this times 2^(k * spacing) for any whole k (the default 4)",
      scale: 'log',
    },
  ),
  spacing: PD.Numeric(3, { min: 1, max: 8, step: 0.5 }, { description: 'Octaves between the levels' }),
  reach: PD.Numeric(
    3,
    { min: 0.25, max: 3, step: 0.25 },
    {
      description:
        'The largest level on screen, in viewport heights: levels run at full weight up to half of it and fade ' +
        "out by it (beyond 3 most of a level's samples would fall off screen)",
    },
  ),
};

export const SsaoParams = {
  samples: PD.Numeric(32, { min: 1, max: MaxSamples, step: 1 }),
  multiScale: PD.MappedStatic(
    'off',
    {
      on: PD.Group(SsaoMultiScaleParams),
      off: PD.Group({}),
    },
    { cycle: true },
  ),
  // not master's `radius` (an exponent: 2^x Å): a length of the scene (graphics spec, effects.md §1)
  distance: PD.Numeric(
    32,
    { min: 1, max: 2 ** 20 },
    {
      description: 'How far the occlusion reaches, in scene units (Å; the default 32)',
      scale: 'log',
      hideIf: (p) => p?.multiScale.name === 'on',
    },
  ),
  bias: PD.Numeric(0.8, { min: 0, max: 3, step: 0.1 }),
  // not master's `blurKernelSize` (taps of the occlusion's texels): a size of the image (graphics spec, effects.md §1)
  // the range the blur can use: its `MaxBlurReach` texels are 0.03 of the height of a 2160 pixel frame at half the
  // resolution, 0.06 of a 1080 pixel one; a wider range leaves the slider a few steps of use
  blurReach: PD.Numeric(
    0.013,
    { min: 0, max: 0.05, step: 0.0005 },
    {
      description:
        'How far the blur of the occlusion reaches, in heights of the image (0.013: about 14 pixels at 1080 pixels); ' +
        `at most ${MaxBlurReach} of the occlusion's texels`,
    },
  ),
  blurDepthBias: PD.Numeric(
    0.5,
    { min: 0, max: 1, step: 0.01 },
    {
      description:
        'Depth difference the blur averages across; 0 turns the blur off. With multi-scale, the least: it grows ' +
        'on sloped surfaces',
    },
  ),
  resolutionScale: PD.Numeric(
    0.5,
    { min: 0.1, max: 1, step: 0.05 },
    {
      description:
        'Resolution of the occlusion relative to the drawing buffer, at most that of CSS pixels (high pixel ratios), ' +
        'rounded down to a power of two (1, 0.5, 0.25, ...), upsampled with the depth',
    },
  ),
  color: PD.Color(Color(0x000000)),
  transparentThreshold: PD.Numeric(0.4, { min: 0, max: 1, step: 0.05 }),
};

export type SsaoProps = PD.Values<typeof SsaoParams>;

export const OutlineParams = {
  // not master's `scale` (CSS pixels): a size of the image (graphics spec, effects.md §1)
  width: PD.Numeric(
    0.001,
    { min: 0, max: 0.01, step: 0.0005 },
    {
      description:
        'Width of the outline in heights of the image (0.001: a pixel at 1080 pixels), drawn the odd number of ' +
        `pixels nearest it: at least one, at most ${2 * MaxOutlineRadius + 1}`,
    },
  ),
  // not master's `threshold` (CSS pixels' widths): a size of the image, the smallest gap outlined the same in any image
  depthGap: PD.Numeric(
    0.015,
    { min: 0, max: 0.05, step: 0.0005 },
    {
      description:
        'The least depth step outlined as an edge, in heights of the image at its depth (0.015: about 16 pixels wide ' +
        'at 1080 pixels)',
    },
  ),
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
        'Number of rays per pixel each frame. Adjusted to reach targetFps, within the given interval; at most 4 while the ' +
        'view changes.',
    },
  ),
  targetFps: PD.Numeric(
    30,
    { min: 0, max: 120, step: 0.1 },
    {
      description:
        'Frames per second to stay interactive at: rays, steps and, while the view changes, the share of the pixels ' +
        'traced are adjusted to the time the GPU takes. With 0 they are not: every frame is traced at full quality, as ' +
        'those of an image.',
    },
  ),
  steps: PD.Numeric(
    32,
    { min: 1, max: 1024, step: 1 },
    {
      description:
        'How often a ray is looked at where it may hit something. Lower where a single ray takes too long for targetFps, and in the first views till that is known.',
    },
  ),
  refineSteps: PD.Numeric(
    4,
    { min: 0, max: 8, step: 1 },
    { description: 'Number of refine steps per ray hit. Lower while the view changes, and to reach targetFps.' },
  ),
  rayDistance: PD.Numeric(
    256,
    { min: 1, max: 8192, step: 1 },
    { description: 'Maximum distance a ray can travel (in world units).' },
  ),
  thicknessMode: PD.Select('auto', PD.arrayToOptions(['auto', 'fixed'] as const), {
    description:
      'How far behind its front a surface is taken to reach. Auto: as far as anything drawn behind it, or as the density grid of particles tells (WebGPU, hiZ.occluderGrid).',
  }),
  minThickness: PD.Numeric(0.5, { min: 0.1, max: 16, step: 0.1 }, { hideIf: (p) => p.thicknessMode === 'fixed' }),
  thicknessFactor: PD.Numeric(
    1,
    { min: 0.1, max: 2, step: 0.05 },
    {
      hideIf: (p) => p.thicknessMode === 'fixed',
      description:
        'Scales how far back things are taken to reach, where that is drawn: not with a density grid of particles (`frontThickness`).',
    },
  ),
  thickness: PD.Numeric(4, { min: 0.1, max: 512, step: 0.1 }, { hideIf: (p) => p.thicknessMode === 'auto' }),
  frontThickness: PD.Numeric(
    32,
    { min: 1, max: 512, step: 1 },
    {
      hideIf: (p) => p.thicknessMode === 'fixed',
      description:
        'With a density grid of particles: how far behind its front a solid surface blocks every ray (in world units), about as deep as the molecules are; less by a material density below 0.5, a cartoon a fifth of it. Farther behind, rays are dimmed by how crowded the grid says it is. Higher is darker.',
    },
  ),
  bounces: PD.Numeric(4, { min: 1, max: 32, step: 1 }, { description: 'Number of bounces for each ray.' }),
  shadowEnable: PD.Boolean(true, {
    description:
      'Trace the lights too: each casts shadows, and lights what it reaches however little ambient light arrives there.',
  }),
  shadowSoftness: PD.Numeric(0.1, { min: 0.01, max: 1.0, step: 0.01 }),
  shadowThickness: PD.Numeric(
    0,
    { min: 0.0, max: 32, step: 0.1 },
    {
      description:
        'Thickness of the shadow casting geometry. Set to 0.0 for automatic estimation. With a density grid of particles, what is likely farther behind casts shadows too.',
    },
  ),
};

export type TracingProps = PD.Values<typeof TracingParams>;

export const IlluminationParams = {
  enabled: PD.Boolean(false),
  maxIterations: PD.Numeric(
    5,
    { min: 0, max: 16, step: 1 },
    { description: 'Maximum number of tracing iterations. Final iteration count is 2^x.' },
  ),
  denoise: PD.Boolean(true),
  denoiseTolerance: PD.Interval(
    [0, 2],
    { min: 0, max: 4, step: 0.01 },
    {
      description:
        'How much the light may differ between the pixels denoising averages: the upper end after one ray per pixel, ' +
        'less with every ray, down to the lower end.',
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
    {
      description:
        'Resolution of the ghost relative to the drawing buffer, rounded down to a power of two (a ghost is faint, ' +
        'its cost per pixel).',
    },
  ),
};

export type ClipGhostProps = PD.Values<typeof ClipGhostParams>;

export const ClipGhostOptionParams = PD.MappedStatic(
  'off',
  { on: PD.Group(ClipGhostParams), off: PD.Group({}) },
  { cycle: true, description: 'What the clip objects remove drawn as a faint ghost: a tint and its edges.' },
);

export type ClipGhostOption = PD.Values<{ clipGhost: typeof ClipGhostOptionParams }>['clipGhost'];

/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author Alexander Rose <alexander.rose@weirdbyte.de>
 */

// The effects' and compose producers' values in the post-processing props apart from their descriptors: what the
// canvas's params (`PostprocessingParams`) import, without the effects' code. Each descriptor's module re-exports its
// own.

import { ParamDefinition as PD } from '@molstar/core/util/param-definition';
import type { Scene } from '@molstar/graphics/gl/scene';
import type { PostprocessingProps } from '../passes/postprocessing.js';
import {
  type SsaoProps,
  SsaoParams,
  ShadowParams,
  OutlineParams,
  DofParams,
  FxaaParams,
  SmaaParams,
  CasParams,
  BloomParams,
  GlowLightParams,
} from '../passes/params.js';

export const OcclusionParam = PD.MappedStatic(
  'on',
  {
    on: PD.Group(SsaoParams),
    off: PD.Group({}),
  },
  {
    cycle: true,
    description: 'Darken occluded crevices with the ambient occlusion effect',
    hideIf: (p) => p.enabled === false,
  },
);

export type OcclusionProps = PD.Values<{ v: typeof OcclusionParam }>['v'];

export const ShadowParam = PD.MappedStatic(
  'off',
  {
    on: PD.Group(ShadowParams),
    off: PD.Group({}),
  },
  { cycle: true, description: 'Simplistic shadows', hideIf: (p) => p.enabled === false },
);

export type ShadowEffectProps = PD.Values<{ v: typeof ShadowParam }>['v'];

export const OutlineParam = PD.MappedStatic(
  'off',
  {
    on: PD.Group(OutlineParams),
    off: PD.Group({}),
  },
  { cycle: true, description: 'Draw outline around 3D objects', hideIf: (p) => p.enabled === false },
);

export type OutlineEffectProps = PD.Values<{ v: typeof OutlineParam }>['v'];

export const DofParam = PD.MappedStatic(
  'off',
  {
    on: PD.Group(DofParams),
    off: PD.Group({}),
  },
  { cycle: true, description: 'DOF', hideIf: (p) => p.enabled === false },
);

export type DofEffectProps = PD.Values<{ v: typeof DofParam }>['v'];

export const AntialiasingParam = PD.MappedStatic(
  'smaa',
  {
    fxaa: PD.Group(FxaaParams),
    smaa: PD.Group(SmaaParams),
    off: PD.Group({}),
  },
  {
    options: [
      ['fxaa', 'FXAA'],
      ['smaa', 'SMAA'],
      ['off', 'Off'],
    ],
    description: 'Smooth pixel edges',
    hideIf: (p) => p.enabled === false,
  },
);

export type AntialiasingProps = PD.Values<{ v: typeof AntialiasingParam }>['v'];

export const SharpeningParam = PD.MappedStatic(
  'off',
  {
    on: PD.Group(CasParams),
    off: PD.Group({}),
  },
  { cycle: true, description: 'Contrast Adaptive Sharpening', hideIf: (p) => p.enabled === false },
);

export type SharpeningProps = PD.Values<{ v: typeof SharpeningParam }>['v'];

export const BloomParam = PD.MappedStatic(
  'on',
  {
    on: PD.Group(BloomParams),
    off: PD.Group({}),
  },
  { cycle: true, description: 'Bloom', hideIf: (p) => p.enabled === false },
);

export type BloomEffectProps = PD.Values<{ v: typeof BloomParam }>['v'];

export const GlowLightParam = PD.MappedStatic(
  'off',
  {
    on: PD.Group(GlowLightParams),
    off: PD.Group({}),
  },
  {
    cycle: true,
    label: 'Glow Light',
    description: 'Light the emissive objects cast on the geometry near them, falling off with distance',
    hideIf: (p) => p.enabled === false,
  },
);

export type GlowLightEffectProps = PD.Values<{ v: typeof GlowLightParam }>['v'];

/** The tone mapping operators, by their index in the programs (`uOperator`) */
export const ToneMappingOperators = ['agx', 'aces', 'neutral', 'reinhard'] as const;
export type ToneMappingOperator = (typeof ToneMappingOperators)[number];

export const ToneMappingParams = {
  operator: PD.Select<ToneMappingOperator>(
    'neutral',
    [
      ['neutral', 'Neutral'],
      ['reinhard', 'Reinhard (extended)'],
      ['agx', 'AgX'],
      ['aces', 'ACES'],
    ],
    {
      description:
        'Neutral (Khronos PBR Neutral): the hues kept, the brights rolled off toward white; Reinhard (extended, on luminance): with white at 1 the colours unchanged, above it the light compressed with its hue (for data colours); AgX: soft, the brights toward white; ACES: contrasty and saturated',
    },
  ),
  exposure: PD.Numeric(
    0,
    { min: -3, max: 3, step: 0.1 },
    {
      description:
        'Brightness in stops before the curve: 0 keeps middle grey, higher brightens and compresses the brights',
      immediateUpdate: true,
    },
  ),
  white: PD.Numeric(
    1,
    { min: 1, max: 16, step: 0.1 },
    {
      description:
        'The light shown as white (linear light): 1 keeps a white background white; higher rolls off the light of emitters, bloom and the glow light up to it (above it clipped), the mid-tones kept',
      immediateUpdate: true,
    },
  ),
};

export type ToneMappingParamsProps = PD.Values<typeof ToneMappingParams>;

/**
 * The output step's curve: off, the light clamped at 1 where it is kept above (as an 8-bit image is);
 * on, mapped by a curve. Before the colour stage's looks, antialiasing and grain, which see display values
 */
export const ToneMappingParam = PD.MappedStatic(
  'off',
  {
    on: PD.Group(ToneMappingParams),
    off: PD.Group({}),
  },
  {
    cycle: true,
    label: 'Tone Mapping',
    description: 'A curve from the light to the screen (neutral, Reinhard, AgX, ACES), its white kept white',
    hideIf: (p) => p.enabled === false,
  },
);

export type ToneMappingProps = PD.Values<{ v: typeof ToneMappingParam }>['v'];

// What the props draw, as the passes and their checks (`PostprocessingPass`) read them: the values of the effects not
// listed are off where drawn (`EffectList.apply`)

export function isSsaoEnabled(props: PostprocessingProps) {
  return props.enabled && props.occlusion.name !== 'off';
}

/** Whether the occlusion of the transparent layer is drawn with SSAO's `props` in `scene` */
export function isTransparentSsaoEnabled(scene: Scene, props: SsaoProps) {
  return scene.opacityAverage < 1 && scene.transparencyMin < props.transparentThreshold;
}

export function isShadowEnabled(props: PostprocessingProps) {
  return props.enabled && props.shadow.name !== 'off';
}

export function isOutlineEnabled(props: PostprocessingProps) {
  return props.enabled && props.outline.name !== 'off';
}

export function isDofEnabled(props: PostprocessingProps) {
  return props.enabled && props.dof.name !== 'off';
}

export function isBloomEnabled(props: PostprocessingProps) {
  return props.enabled && props.bloom.name === 'on';
}

/**
 * Whether the glow light draws: enabled, and something in the scene is emissive (props of before the glow light, e.g. a
 * session's, have none: off)
 */
export function isGlowLightActive(scene: Scene, props: PostprocessingProps) {
  return props.enabled && props.glowLight?.name === 'on' && scene.emissiveAverage > 0;
}

/**
 * Whether the glow light (`props`, the producer's value) casts and receives on the transparent layer too: on, its
 * `transparency`, and the scene's transparency blended in the compose (`blendTransparency`, a transparent scene)
 */
export function isGlowLightTransparent(scene: Scene, props: GlowLightEffectProps, blendTransparency: boolean) {
  return props.name === 'on' && props.params.transparency && blendTransparency && scene.opacityAverage < 1;
}

/** The most levels of bloom's chain: a 1080p image's at about 4 texels high */
export const BloomMaxLevels = 7;

/** The coarsest level's texel of bloom's chain in frame pixels: the grid a tile keeps (`ImagePass.tileAlign`) */
export const BloomPeriod = 2 ** BloomMaxLevels;

/** Whether bloom draws: enabled, and in emissive mode (the default) something in the scene is emissive */
export function isBloomActive(scene: Scene, props: PostprocessingProps) {
  return (
    props.enabled &&
    props.bloom.name === 'on' &&
    !(props.bloom.params.mode === 'emissive' && scene.emissiveAverage === 0)
  );
}

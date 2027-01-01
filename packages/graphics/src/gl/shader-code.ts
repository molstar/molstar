/**
 * Copyright (c) 2018-2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author Alexander Rose <alexander.rose@weirdbyte.de>
 * @author Gianluca Tomasello <giagitom@gmail.com>
 */

import type { ValueCell } from '@molstar/core/util';
import { idFactory } from '@molstar/core/util/id-factory';
import { type ItemIndexPattern, LineItems, QuadItems, TubeCountItems } from './quad-indices.js';

export type DefineKind = 'boolean' | 'string' | 'number';
export type DefineType = boolean | string;
export type DefineValues = { [k: string]: ValueCell<DefineType> };

export type ShaderDefines = {
  [k: string]: ValueCell<DefineType>;
};

const shaderCodeId = idFactory();

type ShaderExtensionsValue = 'required' | 'optional';
export interface ShaderExtensions {
  readonly fragDepth?: ShaderExtensionsValue;
  readonly drawBuffers?: ShaderExtensionsValue;
  readonly shaderTextureLod?: ShaderExtensionsValue;
  /** Needed to enable the `gl_DrawID` built-in */
  readonly multiDraw?: ShaderExtensionsValue;
  readonly clipCullDistance?: ShaderExtensionsValue;
  readonly conservativeDepth?: ShaderExtensionsValue;
  /** Needed to enable the `gl_ViewID_OVR` built-in */
  readonly multiview2?: ShaderExtensionsValue;
}

/** Whether a define has no effect in a render variant: left out of its program's key and source, on both backends */
export type IgnoreDefine = (name: string, variant: string, defines: ShaderDefines) => boolean;

/**
 * A program, without sources: each backend looks its sources up by `name` (GLSL in `gl/webgl/programs.ts`, WGSL in
 * `gl/webgpu/shader/programs.ts`), so names are unique
 */
export interface ShaderCode {
  readonly id: number;
  readonly name: string;
  /** feature requirements, e.g. frag depth or draw buffers on WebGL */
  readonly extensions: ShaderExtensions;
  readonly ignoreDefine?: IgnoreDefine;
  /**
   * The pattern of items of six vertex ids without elements (quads, lines): drawn indexed by the context's shared
   * indices of the pattern (`quad-indices.ts`)
   */
  readonly itemIndices?: ItemIndexPattern;
}

export function ShaderCode(
  name: string,
  extensions: ShaderExtensions = {},
  ignoreDefine?: IgnoreDefine,
  itemIndices?: ItemIndexPattern,
): ShaderCode {
  return { id: shaderCodeId(), name, extensions, ignoreDefine, itemIndices };
}

// Note: `drawBuffers` need to be 'optional' for wboit

function ignoreDefine(name: string, variant: string, defines: ShaderDefines): boolean {
  if (variant.startsWith('color') || variant === 'tracing') {
    if (name === 'dLightCount' || name === 'dEnvironment') {
      return !!defines.dIgnoreLight?.ref.value;
    }
  } else {
    const ignore = ['dSubstanceType', 'dSubstance', 'dColorMarker', 'dCelShaded', 'dLightCount', 'dEnvironment'];
    if (variant !== 'emissive') {
      // emissive bloom seeds from the object's color, so keep the color/overpaint/emissive defines for it
      ignore.push(
        'dColorType',
        'dUsePalette',
        'dOverpaintType',
        'dOverpaint',
        'dEmissiveType',
        'dEmissive',
        'dLinearColor',
      );
    }
    return ignore.includes(name);
  }
  return false;
}

function ignoreDefineUnlit(name: string, variant: string, defines: ShaderDefines): boolean {
  if (name === 'dLightCount' || name === 'dEnvironment') return true;
  return ignoreDefine(name, variant, defines);
}

function ignoreDefineImage(name: string, variant: string, defines: ShaderDefines): boolean {
  // filtered by more than the nearest texel, a palette's empty texels are read unfiltered: their alpha too
  if (name === 'dUsePalette' && defines.dInterpolation?.ref.value !== 'nearest') return false;
  return ignoreDefineUnlit(name, variant, defines);
}

function ignoreDefineVolume(name: string, variant: string, defines: ShaderDefines): boolean {
  // the coarser levels are of what blends or sums opacities, not of what looks for a sample
  if (name === 'dLevels') {
    const mode = defines.dRenderMode?.ref.value;
    return !variant.startsWith('color') || mode === 'maximum' || mode === 'attenuated';
  }
  return ignoreDefine(name, variant, defines);
}

export const PointsShaderCode = ShaderCode('points', { drawBuffers: 'optional' }, ignoreDefineUnlit, QuadItems);
export const GaussianSplatsShaderCode = ShaderCode(
  'gaussian-splats',
  { drawBuffers: 'optional' },
  ignoreDefineUnlit,
  QuadItems,
);
export const SpheresShaderCode = ShaderCode(
  'spheres',
  { fragDepth: 'required', drawBuffers: 'optional', shaderTextureLod: 'optional' },
  ignoreDefine,
  QuadItems,
);
export const CylindersShaderCode = ShaderCode(
  'cylinders',
  { fragDepth: 'required', drawBuffers: 'optional', shaderTextureLod: 'optional' },
  ignoreDefine,
  QuadItems,
);
/** tubes: counted by their coarsest grid's pattern, drawn by a level's (`ItemLevelsSchema`); WGSL's alone */
export const TubesShaderCode = ShaderCode(
  'tubes',
  { fragDepth: 'required', drawBuffers: 'optional' },
  ignoreDefine,
  TubeCountItems,
);
export const TextShaderCode = ShaderCode(
  'text',
  { fragDepth: 'optional', drawBuffers: 'optional' },
  ignoreDefineUnlit,
  LineItems,
);
export const LinesShaderCode = ShaderCode('lines', { drawBuffers: 'optional' }, ignoreDefineUnlit, LineItems);
export const MeshShaderCode = ShaderCode(
  'mesh',
  { fragDepth: 'optional', drawBuffers: 'optional', shaderTextureLod: 'optional' },
  ignoreDefine,
);
export const DirectVolumeShaderCode = ShaderCode(
  'direct-volume',
  { fragDepth: 'optional', drawBuffers: 'optional' },
  ignoreDefineVolume,
);
export const ImageShaderCode = ShaderCode('image', { drawBuffers: 'optional' }, ignoreDefineImage);

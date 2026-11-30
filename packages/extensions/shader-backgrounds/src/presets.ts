/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author Alexander Rose <alexander.rose@weirdbyte.de>
 */

import { Color } from '@molstar/core/util/color';
import { ParamDefinition as PD } from '@molstar/core/util/param-definition';
import { BiologyShaderBackgroundPresets } from './biology-presets.js';
import type { BackgroundParams } from './params.js';
// the presets' code, per backend (a build of one backend stubs the other's module: its presets without that code)
import './presets.glsl-programs.js';
import './presets.wgsl-programs.js';
import { getPresetCode } from './preset-code.js';
import type { BackgroundSources } from './wrapper.js';

/**
 * A shader background to choose by id: the state keeps the id and the values of its params, not the code. Its code
 * reads the params as `i.params.<name>` (`BackgroundParams`, generated from `params`), in GLSL, WGSL or both: a backend
 * without its language's code does not draw it (says so in the status), as in a build of one backend, whose presets
 * carry only its code (the built-in presets' code in program modules, stubbed for the other: `preset-code.ts`)
 */
export interface ShaderBackgroundPreset extends BackgroundSources {
  readonly id: string;
  readonly label: string;
  readonly description?: string;
  /** what the user can change (numbers, colours and switches: `BackgroundParam`), each a member of `i.params` */
  readonly params?: BackgroundParams;
  /**
   * what its code returns: `display` colours as shown (sRGB values, as a colour written in a style sheet: decoded where
   * the image is in linear light), the default; `linear` light (above 1 kept where the image keeps it: HDR). How the
   * code is written, not a setting
   */
  readonly output?: 'display' | 'linear';
  /**
   * its average luminance (0–1) where known, for themes that adapt to the background: measured on Dawn around a
   * small scene at the default view, with the params' defaults (`webgpu-shader-background.test.ts` checks the side
   * of the theme it is on); a function of the params' values where they change it
   */
  readonly luminance?: number | ((params: Record<string, unknown>) => number | undefined);
}

/** A colour param */
function colorParam(r: number, g: number, b: number, label?: string) {
  return PD.Color(Color.fromNormalizedRgb(r, g, b), label ? { label } : undefined);
}

/**
 * The luminance `measured` with the defaults of `params`' colour params `names`, scaled by their mean relative
 * luminance in `values` against their defaults' (the look of these presets is their colours)
 */
function colorLuminance(measured: number, params: BackgroundParams, names: readonly string[]) {
  const mean = (get: (name: string) => unknown) => {
    let sum = 0;
    for (const name of names) {
      const v = get(name);
      sum += Color.luminance(typeof v === 'number' ? (v as Color) : (params[name].defaultValue as Color));
    }
    return sum / names.length;
  };
  const base = mean((name) => params[name].defaultValue);
  return (values: Record<string, unknown>) =>
    base > 0 ? Math.min(1, (measured * mean((n) => values[n])) / base) : measured;
}

const SkyParams = {
  zenith: colorParam(0.25, 0.45, 0.8),
  horizon: colorParam(0.86, 0.9, 0.96),
  ground: colorParam(0.55, 0.53, 0.5),
};

/** A sky turning with the view: the world's up is up, a light horizon, still (no time read) */
export const SkyPreset: ShaderBackgroundPreset = {
  id: 'sky',
  label: 'Sky',
  description: 'A sky and ground around the scene, turning with the view',
  params: SkyParams,
  luminance: colorLuminance(0.35, SkyParams, ['zenith', 'horizon', 'ground']),
  glsl: getPresetCode('sky', 'glsl'),
  wgsl: getPresetCode('sky', 'wgsl'),
};

const WavesParams = {
  dark: colorParam(0.08, 0.1, 0.18),
  light: colorParam(0.2, 0.3, 0.5),
  scale: PD.Numeric(1, { min: 0.1, max: 10, step: 0.1 }, { description: 'The size of the waves' }),
};

/** Slow dark waves over the view, animated */
export const WavesPreset: ShaderBackgroundPreset = {
  id: 'waves',
  label: 'Waves',
  description: 'Slow dark waves over the view',
  params: WavesParams,
  luminance: colorLuminance(0.04, WavesParams, ['dark', 'light']),
  glsl: getPresetCode('waves', 'glsl'),
  wgsl: getPresetCode('waves', 'wgsl'),
};

/**
 * Stars around the scene, turning with the view (by `ray`): three layers of cells on the sphere of directions, a star
 * in a few of them, twinkling slowly
 */
export const StarsPreset: ShaderBackgroundPreset = {
  id: 'stars',
  label: 'Stars',
  description: 'A starfield around the scene, turning with the view',
  params: {
    scale: PD.Numeric(
      1,
      { min: 0.25, max: 4, step: 0.05 },
      { description: 'The size of the stars, fewer as they grow' },
    ),
    density: PD.Numeric(0.03, { min: 0.005, max: 0.2, step: 0.005 }, { description: 'The share of cells with a star' }),
    brightness: PD.Numeric(1, { min: 0, max: 4, step: 0.05 }),
    twinkle: PD.Numeric(0.25, { min: 0, max: 1, step: 0.05 }, { description: 'How much the stars flicker' }),
    color: colorParam(0.9, 0.95, 1),
  },
  luminance: 0.003,
  glsl: getPresetCode('stars', 'glsl'),
  wgsl: getPresetCode('stars', 'wgsl'),
};

const CloudsParams = {
  skyLow: colorParam(0.42, 0.62, 0.86, 'Sky Below'),
  skyHigh: colorParam(0.7, 0.82, 0.95, 'Sky Above'),
  cloud: colorParam(0.97, 0.97, 0.99),
  scale: PD.Numeric(1, { min: 0.1, max: 10, step: 0.05 }, { description: 'The size of the clouds' }),
  coverage: PD.Numeric(0.5, { min: 0, max: 1, step: 0.05 }, { description: 'How much of the sky the clouds cover' }),
};

/** Soft clouds drifting over a blue sky: value noise in five octaves */
export const CloudsPreset: ShaderBackgroundPreset = {
  id: 'clouds',
  label: 'Clouds',
  description: 'Soft clouds drifting over a blue sky',
  params: CloudsParams,
  luminance: colorLuminance(0.55, CloudsParams, ['skyLow', 'skyHigh', 'cloud']),
  glsl: getPresetCode('clouds', 'glsl'),
  wgsl: getPresetCode('clouds', 'wgsl'),
};

/** A soft light following the pointer over a dark gradient, brighter while a button is held: still otherwise */
export const SpotlightPreset: ShaderBackgroundPreset = {
  id: 'spotlight',
  label: 'Spotlight',
  description: 'A soft light following the pointer, brighter while a button is held',
  params: {
    color: colorParam(0.45, 0.55, 0.75),
    radius: PD.Numeric(0.4, { min: 0.05, max: 2, step: 0.05 }, { description: 'The size of the light in views' }),
  },
  luminance: 0.02,
  glsl: getPresetCode('spotlight', 'glsl'),
  wgsl: getPresetCode('spotlight', 'wgsl'),
};

/** The presets of the default effect (`ShaderBackgroundEffect`), the first its default */
export const DefaultShaderBackgroundPresets: readonly ShaderBackgroundPreset[] = [
  SkyPreset,
  StarsPreset,
  CloudsPreset,
  SpotlightPreset,
  WavesPreset,
  ...BiologyShaderBackgroundPresets,
];

/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author Alexander Rose <alexander.rose@weirdbyte.de>
 */

import { Color } from '@molstar/core/util/color';
import { ParamDefinition as PD } from '@molstar/core/util/param-definition';
import { BiologyShaderBackgroundPresets } from './biology-presets.js';
import type { BackgroundParams } from './params.js';
import type { BackgroundSources } from './wrapper.js';

/**
 * A shader background to choose by id: the state keeps the id and the values of its params, not the code. Its code
 * reads the params as `i.params.<name>` (`BackgroundParams`, generated from `params`)
 */
export interface ShaderBackgroundPreset extends Required<BackgroundSources> {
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
  glsl: /* glsl */ `vec4 background(BackgroundInput i) {
    float up = i.ray.y;
    vec3 sky = mix(i.params.horizon, i.params.zenith, pow(max(up, 0.0), 0.6));
    vec3 below = mix(i.params.horizon, i.params.ground, pow(max(-up, 0.0), 0.4));
    return vec4(up >= 0.0 ? sky : below, 1.0);
}`,
  wgsl: /* wgsl */ `fn background(i: BackgroundInput) -> vec4<f32> {
    let up = i.ray.y;
    let sky = mix(i.params.horizon, i.params.zenith, pow(max(up, 0.0), 0.6));
    let below = mix(i.params.horizon, i.params.ground, pow(max(-up, 0.0), 0.4));
    return vec4<f32>(select(below, sky, up >= 0.0), 1.0);
}`,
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
  glsl: /* glsl */ `vec4 background(BackgroundInput i) {
    vec2 p = i.uv * vec2(i.resolution.x / i.resolution.y, 1.0) / i.params.scale;
    float t = i.time * 0.2;
    float v = 0.5 + 0.25 * sin(p.x * 3.0 + t) * sin(p.y * 2.0 - t * 1.3) + 0.25 * sin((p.x + p.y) * 4.0 + t * 0.7);
    return vec4(mix(i.params.dark, i.params.light, v), 1.0);
}`,
  wgsl: /* wgsl */ `fn background(i: BackgroundInput) -> vec4<f32> {
    let p = i.uv * vec2<f32>(i.resolution.x / i.resolution.y, 1.0) / i.params.scale;
    let t = i.time * 0.2;
    let v = 0.5 + 0.25 * sin(p.x * 3.0 + t) * sin(p.y * 2.0 - t * 1.3) + 0.25 * sin((p.x + p.y) * 4.0 + t * 0.7);
    return vec4<f32>(mix(i.params.dark, i.params.light, v), 1.0);
}`,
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
  glsl: /* glsl */ `float starHash(vec3 q) {
    vec3 p = fract(q * 0.3183099 + 0.1) * 17.0;
    return fract(p.x * p.y * p.z * (p.x + p.y + p.z));
}

vec4 background(BackgroundInput i) {
    vec3 color = mix(vec3(0.01, 0.01, 0.03), vec3(0.03, 0.04, 0.09), 0.5 + 0.5 * i.ray.y);
    float threshold = 1.0 - i.params.density;
    for (int layer = 0; layer < 3; layer++) {
        float l = float(layer);
        vec3 p = i.ray * (60.0 + 70.0 * l) / i.params.scale;
        vec3 cell = floor(p);
        float h = starHash(cell + l * 17.0);
        if (h > threshold) {
            vec3 offset = vec3(starHash(cell + 1.0), starHash(cell + 2.0), starHash(cell + 3.0)) - 0.5;
            float d = length(fract(p) - 0.5 - offset * 0.6);
            float twinkle = 1.0 - i.params.twinkle + i.params.twinkle * sin(i.time * (1.0 + 3.0 * h) + h * 40.0);
            float strength = (h - threshold) / i.params.density * i.params.brightness;
            color += i.params.color * (1.0 - smoothstep(0.0, 0.12, d)) * twinkle * strength;
        }
    }
    return vec4(color, 1.0);
}`,
  wgsl: /* wgsl */ `fn starHash(q: vec3<f32>) -> f32 {
    let p = fract(q * 0.3183099 + vec3<f32>(0.1)) * 17.0;
    return fract(p.x * p.y * p.z * (p.x + p.y + p.z));
}

fn background(i: BackgroundInput) -> vec4<f32> {
    var color = mix(vec3<f32>(0.01, 0.01, 0.03), vec3<f32>(0.03, 0.04, 0.09), 0.5 + 0.5 * i.ray.y);
    let threshold = 1.0 - i.params.density;
    for (var layer = 0; layer < 3; layer++) {
        let l = f32(layer);
        let p = i.ray * (60.0 + 70.0 * l) / i.params.scale;
        let cell = floor(p);
        let h = starHash(cell + vec3<f32>(l * 17.0));
        if (h > threshold) {
            let offset = vec3<f32>(starHash(cell + vec3<f32>(1.0)), starHash(cell + vec3<f32>(2.0)), starHash(cell + vec3<f32>(3.0))) - vec3<f32>(0.5);
            let d = length(fract(p) - vec3<f32>(0.5) - offset * 0.6);
            let twinkle = 1.0 - i.params.twinkle + i.params.twinkle * sin(i.time * (1.0 + 3.0 * h) + h * 40.0);
            let strength = (h - threshold) / i.params.density * i.params.brightness;
            color += i.params.color * (1.0 - smoothstep(0.0, 0.12, d)) * twinkle * strength;
        }
    }
    return vec4<f32>(color, 1.0);
}`,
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
  glsl: /* glsl */ `float cloudHash(vec2 p) {
    return fract(sin(dot(p, vec2(127.1, 311.7))) * 43758.5453);
}

float cloudNoise(vec2 p) {
    vec2 c = floor(p);
    vec2 f = fract(p);
    vec2 u = f * f * (3.0 - 2.0 * f);
    float a = cloudHash(c);
    float b = cloudHash(c + vec2(1.0, 0.0));
    float d = cloudHash(c + vec2(0.0, 1.0));
    float e = cloudHash(c + vec2(1.0, 1.0));
    return mix(mix(a, b, u.x), mix(d, e, u.x), u.y);
}

vec4 background(BackgroundInput i) {
    vec2 p = i.uv * vec2(i.resolution.x / i.resolution.y, 1.0) * 3.0 / i.params.scale + vec2(i.time * 0.02, 0.0);
    float v = 0.0;
    float amplitude = 0.5;
    for (int octave = 0; octave < 5; octave++) {
        v += amplitude * cloudNoise(p);
        p = p * 2.03 + vec2(1.7, 9.2);
        amplitude *= 0.5;
    }
    vec3 sky = mix(i.params.skyLow, i.params.skyHigh, i.uv.y);
    float edge = 0.95 - i.params.coverage;
    return vec4(mix(sky, i.params.cloud, smoothstep(edge, edge + 0.35, v)), 1.0);
}`,
  wgsl: /* wgsl */ `fn cloudHash(p: vec2<f32>) -> f32 {
    return fract(sin(dot(p, vec2<f32>(127.1, 311.7))) * 43758.5453);
}

fn cloudNoise(p: vec2<f32>) -> f32 {
    let c = floor(p);
    let f = fract(p);
    let u = f * f * (vec2<f32>(3.0) - 2.0 * f);
    let a = cloudHash(c);
    let b = cloudHash(c + vec2<f32>(1.0, 0.0));
    let d = cloudHash(c + vec2<f32>(0.0, 1.0));
    let e = cloudHash(c + vec2<f32>(1.0, 1.0));
    return mix(mix(a, b, u.x), mix(d, e, u.x), u.y);
}

fn background(i: BackgroundInput) -> vec4<f32> {
    var p = i.uv * vec2<f32>(i.resolution.x / i.resolution.y, 1.0) * 3.0 / i.params.scale + vec2<f32>(i.time * 0.02, 0.0);
    var v = 0.0;
    var amplitude = 0.5;
    for (var octave = 0; octave < 5; octave++) {
        v += amplitude * cloudNoise(p);
        p = p * 2.03 + vec2<f32>(1.7, 9.2);
        amplitude *= 0.5;
    }
    let sky = mix(i.params.skyLow, i.params.skyHigh, i.uv.y);
    let edge = 0.95 - i.params.coverage;
    return vec4<f32>(mix(sky, i.params.cloud, smoothstep(edge, edge + 0.35, v)), 1.0);
}`,
};

/** Green and violet bands waving slowly over a dark sky */
export const AuroraPreset: ShaderBackgroundPreset = {
  id: 'aurora',
  label: 'Aurora',
  description: 'Green and violet bands waving over a dark sky',
  params: {
    lower: colorParam(0.1, 0.9, 0.5, 'Lower Band'),
    upper: colorParam(0.5, 0.3, 0.9, 'Upper Band'),
    intensity: PD.Numeric(0.5, { min: 0, max: 2, step: 0.05 }),
  },
  luminance: 0.01,
  glsl: /* glsl */ `vec4 background(BackgroundInput i) {
    vec2 p = i.uv;
    float t = i.time * 0.15;
    vec3 color = mix(vec3(0.01, 0.02, 0.05), vec3(0.02, 0.05, 0.10), p.y);
    for (int band = 0; band < 3; band++) {
        float k = float(band);
        float center = 0.55 + 0.12 * k + 0.06 * sin(p.x * (3.0 + k) + t * (1.0 + 0.3 * k)) + 0.03 * sin(p.x * 11.0 - t * 2.0 + k);
        float d = abs(p.y - center);
        float glow = exp(-d * d * 400.0) * (0.6 + 0.4 * sin(p.x * 20.0 + t * 3.0 + k * 2.0));
        color += mix(i.params.lower, i.params.upper, k / 2.0) * glow * i.params.intensity;
    }
    return vec4(color, 1.0);
}`,
  wgsl: /* wgsl */ `fn background(i: BackgroundInput) -> vec4<f32> {
    let p = i.uv;
    let t = i.time * 0.15;
    var color = mix(vec3<f32>(0.01, 0.02, 0.05), vec3<f32>(0.02, 0.05, 0.10), p.y);
    for (var band = 0; band < 3; band++) {
        let k = f32(band);
        let center = 0.55 + 0.12 * k + 0.06 * sin(p.x * (3.0 + k) + t * (1.0 + 0.3 * k)) + 0.03 * sin(p.x * 11.0 - t * 2.0 + k);
        let d = abs(p.y - center);
        let glow = exp(-d * d * 400.0) * (0.6 + 0.4 * sin(p.x * 20.0 + t * 3.0 + k * 2.0));
        color += mix(i.params.lower, i.params.upper, k / 2.0) * glow * i.params.intensity;
    }
    return vec4<f32>(color, 1.0);
}`,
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
  glsl: /* glsl */ `vec4 background(BackgroundInput i) {
    vec2 aspect = vec2(i.resolution.x / i.resolution.y, 1.0);
    float d = length((i.uv - i.pointer) * aspect) / i.params.radius;
    float strength = i.pointerDown ? 0.55 : 0.35;
    vec3 base = mix(vec3(0.05, 0.06, 0.09), vec3(0.10, 0.11, 0.15), i.uv.y);
    return vec4(base + i.params.color * strength * exp(-d * d), 1.0);
}`,
  wgsl: /* wgsl */ `fn background(i: BackgroundInput) -> vec4<f32> {
    let aspect = vec2<f32>(i.resolution.x / i.resolution.y, 1.0);
    let d = length((i.uv - i.pointer) * aspect) / i.params.radius;
    let strength = select(0.35, 0.55, i.pointerDown);
    let base = mix(vec3<f32>(0.05, 0.06, 0.09), vec3<f32>(0.10, 0.11, 0.15), i.uv.y);
    return vec4<f32>(base + i.params.color * strength * exp(-d * d), 1.0);
}`,
};

/** The presets of the default effect (`ShaderBackgroundEffect`), the first its default */
export const DefaultShaderBackgroundPresets: readonly ShaderBackgroundPreset[] = [
  SkyPreset,
  StarsPreset,
  CloudsPreset,
  AuroraPreset,
  SpotlightPreset,
  WavesPreset,
  ...BiologyShaderBackgroundPresets,
];

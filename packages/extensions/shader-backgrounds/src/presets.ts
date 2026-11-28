/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author Alexander Rose <alexander.rose@weirdbyte.de>
 */

import type { BackgroundSources } from './wrapper.js';

/** A shader background to choose by id (`source: preset`): the state keeps the id, not the code */
export interface ShaderBackgroundPreset extends Required<BackgroundSources> {
  readonly id: string;
  readonly label: string;
  readonly description?: string;
  /** its average luminance (0–1) where known, for themes that adapt to the background */
  readonly luminance?: number;
}

/** A sky turning with the view: the world's up is up, a light horizon, still (no time read) */
export const SkyPreset: ShaderBackgroundPreset = {
  id: 'sky',
  label: 'Sky',
  description: 'A sky and ground around the scene, turning with the view',
  luminance: 0.6,
  glsl: `vec4 background(BackgroundInput i) {
    vec3 horizon = vec3(0.86, 0.90, 0.96);
    vec3 zenith = vec3(0.25, 0.45, 0.80);
    vec3 ground = vec3(0.55, 0.53, 0.50);
    float up = i.ray.y;
    vec3 sky = mix(horizon, zenith, pow(max(up, 0.0), 0.6));
    vec3 below = mix(horizon, ground, pow(max(-up, 0.0), 0.4));
    return vec4(up >= 0.0 ? sky : below, 1.0);
}`,
  wgsl: `fn background(i: BackgroundInput) -> vec4<f32> {
    let horizon = vec3<f32>(0.86, 0.90, 0.96);
    let zenith = vec3<f32>(0.25, 0.45, 0.80);
    let ground = vec3<f32>(0.55, 0.53, 0.50);
    let up = i.ray.y;
    let sky = mix(horizon, zenith, pow(max(up, 0.0), 0.6));
    let below = mix(horizon, ground, pow(max(-up, 0.0), 0.4));
    return vec4<f32>(select(below, sky, up >= 0.0), 1.0);
}`,
};

/** Slow dark waves over the view, animated */
export const WavesPreset: ShaderBackgroundPreset = {
  id: 'waves',
  label: 'Waves',
  description: 'Slow dark waves over the view',
  luminance: 0.15,
  glsl: `vec4 background(BackgroundInput i) {
    vec2 p = i.uv * vec2(i.resolution.x / i.resolution.y, 1.0);
    float t = i.time * 0.2;
    float v = 0.5 + 0.25 * sin(p.x * 3.0 + t) * sin(p.y * 2.0 - t * 1.3) + 0.25 * sin((p.x + p.y) * 4.0 + t * 0.7);
    return vec4(mix(vec3(0.08, 0.10, 0.18), vec3(0.20, 0.30, 0.50), v), 1.0);
}`,
  wgsl: `fn background(i: BackgroundInput) -> vec4<f32> {
    let p = i.uv * vec2<f32>(i.resolution.x / i.resolution.y, 1.0);
    let t = i.time * 0.2;
    let v = 0.5 + 0.25 * sin(p.x * 3.0 + t) * sin(p.y * 2.0 - t * 1.3) + 0.25 * sin((p.x + p.y) * 4.0 + t * 0.7);
    return vec4<f32>(mix(vec3<f32>(0.08, 0.10, 0.18), vec3<f32>(0.20, 0.30, 0.50), v), 1.0);
}`,
};

/** The presets of the default effect (`ShaderBackgroundEffect`) */
export const DefaultShaderBackgroundPresets: readonly ShaderBackgroundPreset[] = [SkyPreset, WavesPreset];

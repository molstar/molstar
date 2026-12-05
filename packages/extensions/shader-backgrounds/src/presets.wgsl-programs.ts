/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author Alexander Rose <alexander.rose@weirdbyte.de>
 */

// The WGSL code of the built-in presets (in a WebGL-only build this module is an empty stub: the presets without it)

import { registerPresetCode } from './preset-code.js';

registerPresetCode(
  'sky',
  'wgsl',
  /* wgsl */ `fn background(i: BackgroundInput) -> vec4<f32> {
    let up = i.ray.y;
    let sky = mix(i.params.horizon, i.params.zenith, pow(max(up, 0.0), 0.6));
    let below = mix(i.params.horizon, i.params.ground, pow(max(-up, 0.0), 0.4));
    return vec4<f32>(select(below, sky, up >= 0.0), 1.0);
}`,
);

registerPresetCode(
  'waves',
  'wgsl',
  /* wgsl */ `fn background(i: BackgroundInput) -> vec4<f32> {
    let p = i.uv * vec2<f32>(i.resolution.x / i.resolution.y, 1.0) / i.params.scale;
    let t = i.time * 0.2;
    let v = 0.5 + 0.25 * sin(p.x * 3.0 + t) * sin(p.y * 2.0 - t * 1.3) + 0.25 * sin((p.x + p.y) * 4.0 + t * 0.7);
    return vec4<f32>(mix(i.params.dark, i.params.light, v), 1.0);
}`,
);

registerPresetCode(
  'stars',
  'wgsl',
  /* wgsl */ `fn starHash(q: vec3<f32>) -> f32 {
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
);

registerPresetCode(
  'clouds',
  'wgsl',
  /* wgsl */ `fn cloudHash(p: vec2<f32>) -> f32 {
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
);

registerPresetCode(
  'spotlight',
  'wgsl',
  /* wgsl */ `fn background(i: BackgroundInput) -> vec4<f32> {
    let aspect = vec2<f32>(i.resolution.x / i.resolution.y, 1.0);
    let d = length((i.uv - i.pointer) * aspect) / i.params.radius;
    let strength = select(0.35, 0.55, i.pointerDown);
    let base = mix(vec3<f32>(0.05, 0.06, 0.09), vec3<f32>(0.10, 0.11, 0.15), i.uv.y);
    return vec4<f32>(base + i.params.color * strength * exp(-d * d), 1.0);
}`,
);

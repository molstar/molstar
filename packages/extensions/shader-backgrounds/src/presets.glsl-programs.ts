/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author Alexander Rose <alexander.rose@weirdbyte.de>
 */

// The GLSL code of the built-in presets (in a WebGPU-only build this module is an empty stub: the presets without it)

import { registerPresetCode } from './preset-code.js';

registerPresetCode(
  'sky',
  'glsl',
  /* glsl */ `vec4 background(BackgroundInput i) {
    float up = i.ray.y;
    vec3 sky = mix(i.params.horizon, i.params.zenith, pow(max(up, 0.0), 0.6));
    vec3 below = mix(i.params.horizon, i.params.ground, pow(max(-up, 0.0), 0.4));
    return vec4(up >= 0.0 ? sky : below, 1.0);
}`,
);

registerPresetCode(
  'waves',
  'glsl',
  /* glsl */ `vec4 background(BackgroundInput i) {
    vec2 p = i.uv * vec2(i.resolution.x / i.resolution.y, 1.0) / i.params.scale;
    float t = i.time * 0.2;
    float v = 0.5 + 0.25 * sin(p.x * 3.0 + t) * sin(p.y * 2.0 - t * 1.3) + 0.25 * sin((p.x + p.y) * 4.0 + t * 0.7);
    return vec4(mix(i.params.dark, i.params.light, v), 1.0);
}`,
);

registerPresetCode(
  'stars',
  'glsl',
  /* glsl */ `float starHash(vec3 q) {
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
);

registerPresetCode(
  'clouds',
  'glsl',
  /* glsl */ `float cloudHash(vec2 p) {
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
);

registerPresetCode(
  'spotlight',
  'glsl',
  /* glsl */ `vec4 background(BackgroundInput i) {
    vec2 aspect = vec2(i.resolution.x / i.resolution.y, 1.0);
    float d = length((i.uv - i.pointer) * aspect) / i.params.radius;
    float strength = i.pointerDown ? 0.55 : 0.35;
    vec3 base = mix(vec3(0.05, 0.06, 0.09), vec3(0.10, 0.11, 0.15), i.uv.y);
    return vec4(base + i.params.color * strength * exp(-d * d), 1.0);
}`,
);

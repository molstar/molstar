/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author Alexander Rose <alexander.rose@weirdbyte.de>
 */

// The GLSL program of dither and grain (in a WebGPU-only build this module is an empty stub)

import { bounded_uv_glsl, quad_vert, registerGlslProgram } from '@molstar/graphics/gl/extend/webgl';

const dither_frag = `
precision highp float;

${bounded_uv_glsl}

// interleaved gradient noise: 0 to 1 per pixel, the same on both backends
float noise(const in vec2 p) {
    return fract(52.9829189 * fract(dot(p, vec2(0.06711056, 0.00583715))));
}

// the grain's noise: value noise of cells uGrainSize pixels wide, smooth between their centers (at a size of 1 a
// pixel's own noise, noise(p + o))
float grainNoise(const in vec2 p, const in vec2 o) {
    vec2 q = p / uGrainSize - 0.5;
    vec2 i = floor(q) + o + 0.5;
    vec2 f = fract(q);
    f = f * f * (3.0 - 2.0 * f);
    float a = mix(noise(i), noise(i + vec2(1.0, 0.0)), f.x);
    float b = mix(noise(i + vec2(0.0, 1.0)), noise(i + vec2(1.0, 1.0)), f.x);
    return mix(a, b, f.y);
}

vec4 readColor(const in vec2 uv) {
    vec4 c = texture2D(tColor, bounded(uv));
    return vec4(c.a > 0.0 ? c.rgb / c.a : c.rgb, c.a);
}

void main() {
    vec2 p = gl_FragCoord.xy;
    vec4 color = readColor(p * uTexSizeInv);
    vec3 c = color.rgb;

    if (uDeband > 0.5) {
        // 4 reads at a random angle and distance (up to 16 pixels), a quarter turn apart: all within 3 levels of the
        // pixel (a step of a gradient), their average; else (an edge, a detail) the pixel as it is
        float angle = noise(p) * 6.2831853;
        float radius = mix(4.0, 16.0, noise(p + vec2(17.0, 59.0)));
        vec2 d = vec2(cos(angle), sin(angle)) * radius;
        vec3 a = readColor((p + d) * uTexSizeInv).rgb;
        vec3 b = readColor((p - d) * uTexSizeInv).rgb;
        vec3 e = readColor((p + vec2(-d.y, d.x)) * uTexSizeInv).rgb;
        vec3 f = readColor((p + vec2(d.y, -d.x)) * uTexSizeInv).rgb;
        vec3 diff = max(max(abs(a - c), abs(b - c)), max(abs(e - c), abs(f - c)));
        if (max(diff.r, max(diff.g, diff.b)) < 3.0 / 255.0) c = (c + a + b + e + f) / 5.0;
    }

    if (uGrain > 0.0) {
        // luminance grain, strongest in the mid-tones (none at black or white, nor above white)
        float l = min(dot(c, vec3(0.2126, 0.7152, 0.0722)), 1.0);
        float n = grainNoise(p, vec2(113.0, 7.0)) + grainNoise(p, vec2(31.0, 191.0)) - 1.0;
        c += n * uGrain * 4.0 * l * (1.0 - l);
    }

    // a triangular dither of about a level: the output's 8 bits not stepped again; not on a channel at black or white
    // (a black background kept black: noise there only rounds up)
    vec3 inside = step(0.5 / 255.0, c) * step(c, vec3(1.0 - 0.5 / 255.0));
    c += inside * (noise(p + vec2(5.0, 233.0)) + noise(p + vec2(211.0, 41.0)) - 1.0) / 255.0;
    // the extended range: the light above white kept (up to half-float's largest, the target's)
    gl_FragColor = vec4(clamp(c, 0.0, uExtended ? 65504.0 : 1.0) * color.a, color.a);
}
`;

registerGlslProgram('dither', quad_vert, dither_frag);

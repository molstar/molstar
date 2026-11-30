/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author Alexander Rose <alexander.rose@weirdbyte.de>
 */

// The WGSL program of dither and grain (in a WebGL-only build this module is an empty stub)

import { quad_vert_wgsl, registerWgslProgram, texture_read_bounded_wgsl } from '@molstar/graphics/gl/extend/webgpu';

const dither_wgsl = /* wgsl */ `
${quad_vert_wgsl}
${texture_read_bounded_wgsl('tColor')}

/** interleaved gradient noise: 0 to 1 per pixel, the same on both backends */
fn noise(p: vec2<f32>) -> f32 {
    return fract(52.9829189 * fract(dot(p, vec2<f32>(0.06711056, 0.00583715))));
}

/**
 * the grain's noise: value noise of cells uGrainSize pixels wide, smooth between their centers (at a size of 1 a
 * pixel's own noise, noise(p + o))
 */
fn grainNoise(p: vec2<f32>, o: vec2<f32>) -> f32 {
    let q = p / uObject.uGrainSize - 0.5;
    let i = floor(q) + o + 0.5;
    var f = fract(q);
    f = f * f * (3.0 - 2.0 * f);
    let a = mix(noise(i), noise(i + vec2<f32>(1.0, 0.0)), f.x);
    let b = mix(noise(i + vec2<f32>(0.0, 1.0)), noise(i + vec2<f32>(1.0, 1.0)), f.x);
    return mix(a, b, f.y);
}

fn readColor(uv: vec2<f32>) -> vec4<f32> {
    let c = read_tColor(uv);
    return vec4<f32>(select(c.rgb, c.rgb / c.a, c.a > 0.0), c.a);
}

@fragment
fn fragmentMain(in: VertexOutput) -> @location(0) vec4<f32> {
    let p = in.position.xy;
    let color = readColor(p * uObject.uTexSizeInv);
    var c = color.rgb;

    if (uObject.uDeband > 0.5) {
        // 4 reads at a random angle and distance (up to 16 pixels), a quarter turn apart: all within 3 levels of the
        // pixel (a step of a gradient), their average; else (an edge, a detail) the pixel as it is
        let angle = noise(p) * 6.2831853;
        let radius = mix(4.0, 16.0, noise(p + vec2<f32>(17.0, 59.0)));
        let d = vec2<f32>(cos(angle), sin(angle)) * radius;
        let a = readColor((p + d) * uObject.uTexSizeInv).rgb;
        let b = readColor((p - d) * uObject.uTexSizeInv).rgb;
        let e = readColor((p + vec2<f32>(-d.y, d.x)) * uObject.uTexSizeInv).rgb;
        let f = readColor((p + vec2<f32>(d.y, -d.x)) * uObject.uTexSizeInv).rgb;
        let diff = max(max(abs(a - c), abs(b - c)), max(abs(e - c), abs(f - c)));
        if (max(diff.r, max(diff.g, diff.b)) < 3.0 / 255.0) {
            c = (c + a + b + e + f) / 5.0;
        }
    }

    if (uObject.uGrain > 0.0) {
        // luminance grain, strongest in the mid-tones (none at black or white, nor above white)
        let l = min(dot(c, vec3<f32>(0.2126, 0.7152, 0.0722)), 1.0);
        let n = grainNoise(p, vec2<f32>(113.0, 7.0)) + grainNoise(p, vec2<f32>(31.0, 191.0)) - 1.0;
        c = c + n * uObject.uGrain * 4.0 * l * (1.0 - l);
    }

    // a triangular dither of about a level: the output's 8 bits not stepped again; not on a channel at black or white
    // (a black background kept black: noise there only rounds up)
    let inside = step(vec3<f32>(0.5 / 255.0), c) * step(c, vec3<f32>(1.0 - 0.5 / 255.0));
    c = c + inside * (noise(p + vec2<f32>(5.0, 233.0)) + noise(p + vec2<f32>(211.0, 41.0)) - 1.0) / 255.0;
    // the extended range: the light above white kept (up to half-float's largest, the target's)
    let top = select(vec3<f32>(1.0), vec3<f32>(65504.0), uObject.uExtended != 0u);
    return vec4<f32>(clamp(c, vec3<f32>(0.0), top) * color.a, color.a);
}
`;

registerWgslProgram('dither', { source: dither_wgsl, variants: ['compute'] });

/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author Alexander Rose <alexander.rose@weirdbyte.de>
 */

/**
 * `ditherDisplay(c, p)`: display values `c` (0..1) at pixel `p` with a triangular dither of about one 8-bit level added,
 * none at black or white or within a tenth of a level of an 8-bit value; `ditherTo8Bit` rounded to 8 bits after: as
 * `dither_glsl` (the same noise on both backends)
 */
export const dither_wgsl = /* wgsl */ `
fn ditherNoise(p: vec2<f32>) -> f32 {
    return fract(52.9829189 * fract(dot(p, vec2<f32>(0.06711056, 0.00583715))));
}

fn ditherDisplay(c: vec3<f32>, p: vec2<f32>) -> vec3<f32> {
    let level = c * 255.0;
    let inside = step(vec3<f32>(0.5 / 255.0), c) * step(c, vec3<f32>(1.0 - 0.5 / 255.0))
        * step(vec3<f32>(0.1), abs(level - floor(level + 0.5)));
    return c + inside * (ditherNoise(p + vec2<f32>(5.0, 233.0)) + ditherNoise(p + vec2<f32>(211.0, 41.0)) - 1.0) / 255.0;
}

fn ditherTo8Bit(c: vec3<f32>, p: vec2<f32>) -> vec3<f32> {
    return floor(clamp(ditherDisplay(c, p), vec3<f32>(0.0), vec3<f32>(1.0)) * 255.0 + 0.5) / 255.0;
}
`;

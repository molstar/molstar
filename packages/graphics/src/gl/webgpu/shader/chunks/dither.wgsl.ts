/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author Alexander Rose <alexander.rose@weirdbyte.de>
 */

/**
 * `ditherDisplay(c, p)`: display values `c` (0..1) at pixel `p` with a triangular dither of about one 8-bit level added,
 * as `dither_glsl` (the same noise on both backends)
 */
export const dither_wgsl = /* wgsl */ `
fn ditherNoise(p: vec2<f32>) -> f32 {
    return fract(52.9829189 * fract(dot(p, vec2<f32>(0.06711056, 0.00583715))));
}

fn ditherDisplay(c: vec3<f32>, p: vec2<f32>) -> vec3<f32> {
    let inside = step(vec3<f32>(0.5 / 255.0), c) * step(c, vec3<f32>(1.0 - 0.5 / 255.0));
    return c + inside * (ditherNoise(p + vec2<f32>(5.0, 233.0)) + ditherNoise(p + vec2<f32>(211.0, 41.0)) - 1.0) / 255.0;
}
`;

/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author Alexander Rose <alexander.rose@weirdbyte.de>
 */

/**
 * `ditherDisplay(c, p)`: display values `c` (0..1) at pixel `p` with a triangular dither of about one 8-bit level added,
 * for where they are written to 8 bits (the output step's encode, a gradient background drawn in 8 bits): smooth
 * gradients not stepped (banding), the noise fixed in screen space (an image the same every time), zero on average;
 * none on a channel at black or white (a black background kept black, a white one white). Interleaved gradient noise,
 * the same on both backends (`dither.wgsl.ts`)
 */
export const dither_glsl = `
float ditherNoise(const in vec2 p) {
    return fract(52.9829189 * fract(dot(p, vec2(0.06711056, 0.00583715))));
}

vec3 ditherDisplay(const in vec3 c, const in vec2 p) {
    vec3 inside = step(0.5 / 255.0, c) * step(c, vec3(1.0 - 0.5 / 255.0));
    return c + inside * (ditherNoise(p + vec2(5.0, 233.0)) + ditherNoise(p + vec2(211.0, 41.0)) - 1.0) / 255.0;
}
`;

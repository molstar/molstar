/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author Alexander Rose <alexander.rose@weirdbyte.de>
 */

/**
 * `ditherDisplay(c, p)`: display values `c` (0..1) at pixel `p` with a triangular dither of about one 8-bit level added,
 * for where they are written to 8 bits (the output step's encode, a gradient background drawn in 8 bits): smooth
 * gradients not stepped (banding), the noise fixed in screen space (an image the same every time), zero on average;
 * none on a channel at black or white (a black background kept black, a white one white), nor on one within a tenth of a
 * level of an 8-bit value (a flat colour kept flat: half-float holds an 8-bit value to about 0.06 of a level; a PNG of
 * a plain background one colour, for compositing or a chroma key). `ditherTo8Bit`: dithered and rounded to 8 bits, so
 * that a later `ditherDisplay` (the output step's, over a gradient background drawn in half-float) leaves it as it is.
 * Interleaved gradient noise, the same on both backends (`dither.wgsl.ts`)
 */
export const dither_glsl = `
float ditherNoise(const in vec2 p) {
    return fract(52.9829189 * fract(dot(p, vec2(0.06711056, 0.00583715))));
}

vec3 ditherDisplay(const in vec3 c, const in vec2 p) {
    vec3 level = c * 255.0;
    vec3 inside = step(0.5 / 255.0, c) * step(c, vec3(1.0 - 0.5 / 255.0)) * step(0.1, abs(level - floor(level + 0.5)));
    return c + inside * (ditherNoise(p + vec2(5.0, 233.0)) + ditherNoise(p + vec2(211.0, 41.0)) - 1.0) / 255.0;
}

vec3 ditherTo8Bit(const in vec3 c, const in vec2 p) {
    return floor(clamp(ditherDisplay(c, p), 0.0, 1.0) * 255.0 + 0.5) / 255.0;
}
`;

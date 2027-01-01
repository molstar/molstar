/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author Alexander Rose <alexander.rose@weirdbyte.de>
 * @author David Sehnal <david.sehnal@gmail.com>
 */

import { depth_wgsl } from './depth.wgsl.js';
import { lod_at_wgsl } from './lod.wgsl.js';
import { size_wgsl } from './size.wgsl.js';

/** `packIntToRGB` and `unpackRGBToInt`: an integer (e.g. a group id) packed into 8-bit rgb, as on WebGL */
export const pack_int_wgsl = /* wgsl */ `
fn packIntToRGB(v: f32) -> vec3<f32> {
    var value = clamp(round(v), 0.0, 16777216.0 - 1.0) + 1.0;
    var c = vec3<f32>(0.0);
    c.b = value % 256.0;
    value = floor(value / 256.0);
    c.g = value % 256.0;
    value = floor(value / 256.0);
    c.r = value % 256.0;
    return c / 255.0;
}

/**
 * A pick id (object, instance, group) in 32 bits: the 24 low bits of \`id + 1\` in rgb (as \`packIntToRGB\`), the top byte
 * in alpha; the null (2^32 - 2) the targets' clear, white
 */
fn packPickId(id: u32) -> vec4<f32> {
    let v = id + 1u;
    return vec4<f32>(f32((v >> 16u) & 255u), f32((v >> 8u) & 255u), f32(v & 255u), f32(v >> 24u)) / 255.0;
}

fn unpackRGBToInt(rgb: vec3<f32>) -> f32 {
    return (floor(rgb.r * 255.0 + 0.5) * 256.0 * 256.0 + floor(rgb.g * 255.0 + 0.5) * 256.0 + floor(rgb.b * 255.0 + 0.5)) - 1.0;
}
`;

export const srgb_to_linear_wgsl = /* wgsl */ `
// an sRGB colour decoded to linear light (\`dLinearColor\`, as GLSL's \`sRGBToLinear\`)
fn sRGBToLinear3(c: vec3<f32>) -> vec3<f32> {
    return select(pow(c * 0.9478672986 + vec3<f32>(0.0521327014), vec3<f32>(2.4)), c * 0.0773993808, c <= vec3<f32>(0.04045));
}
`;

/** Derived switches, constants and helpers used by most programs */
export const common_wgsl = /* wgsl */ `
${lod_at_wgsl}
#if defined(dRenderVariant_colorBlended) || defined(dRenderVariant_colorWboit) || defined(dRenderVariant_colorDpoit)
    #define dRenderVariant_color
#endif

#if defined(dColorType_texture) || defined(dColorType_grid)
    #define dColorType_varying
#endif

#if ((defined(dRenderVariant_color) || defined(dRenderVariant_tracing)) && defined(dColorMarker)) || defined(dRenderVariant_marking)
    #define dNeedsMarker
#endif

#if defined(dXrayShaded_on) || defined(dXrayShaded_inverted)
    #define dXrayShaded
#endif

const MaskAll = 0;
const MaskOpaque = 1;
const MaskTransparent = 2;

const MaxDpoitDepth = 99999.0; // NOTE constant also set in TypeScript
const PI = 3.14159265;
const RECIPROCAL_PI = 0.31830988618;
const EPSILON = 1e-6;

fn pow2(x: f32) -> f32 {
    return x * x;
}

fn luminance(c: vec3<f32>) -> f32 {
    // https://www.w3.org/TR/WCAG21/#dfn-relative-luminance
    return dot(c, vec3<f32>(0.2125, 0.7154, 0.0721));
}

${srgb_to_linear_wgsl}

// linear light encoded to sRGB (as GLSL's linearTosRGB)
fn linearToSRGB3(c: vec3<f32>) -> vec3<f32> {
    return select(pow(c, vec3<f32>(0.41666)) * 1.055 - vec3<f32>(0.055), c * 12.92, c <= vec3<f32>(0.0031308));
}

${depth_wgsl}

${pack_int_wgsl}

${size_wgsl}

fn markKind(m: f32, p: i32) -> f32 {
    let b = m - 4.0 * floor(m / 4.0);
    if (b > 0.0) { return select(0.0, 1.0, (p == 1 && b != 2.0) || (p != 1 && b == 1.0)); }
    return select(select(-1.0, 0.33, m > 0.0), 0.67, m >= 8.0);
}
fn markColor(k: f32) -> vec4<f32> {
    let c = select(select(select(uGlobal.uSelectColor, uGlobal.uMarkSecondaryColor, k > 0.0), uGlobal.uMarkPrimaryColor, k > 0.5), uGlobal.uHighlightColor, k == 1.0);
    return vec4<f32>(c, select(uGlobal.uSelectStrength, uGlobal.uHighlightStrength, k > 0.0));
}
fn packMarkingMask(hidden: f32, tone: f32, fogAlpha: f32, opacity: f32) -> vec4<f32> {
    let g = hidden + (1.0 - 2.0 * hidden) * (1.0 - opacity) * 0.25;
    return vec4<f32>(0.0, g, tone, fogAlpha);
}

/**
 * The view size of one CSS pixel at view depth \`depth\` (at any depth when orthographic), \`projectionYY\` the
 * projection's [1][1], \`cssHeight\` the viewport's height in CSS pixels: what screen-sized geometry (\`uScreenSize\`)
 * is scaled by
 */
fn cssPixelSize(depth: f32, ortho: bool, projectionYY: f32, cssHeight: f32) -> f32 {
    return select(2.0 * max(depth, 0.0), 2.0, ortho) / (projectionYY * cssHeight);
}

/** Depth in [0, 1] of a view space position (the projection maps to [0, 1]) */
fn calcDepth(pos: vec3<f32>) -> f32 {
    let clipZW = pos.z * uGlobal.uProjection[2].zw + uGlobal.uProjection[3].zw;
    return clipZW.x / clipZW.y;
}

// the depth an impostor's emissive render is tested with against the one its color render stored: before it by the
// rounding two programs may differ in, or a thin one drops some of its own pixels; relative, as the depth is about
// \`near / z\`. Not the inside's and the caps', ordered by less than that
fn emissiveDepth(depth: f32, interior: bool) -> f32 {
    return select(min(1.0, depth * (1.0 + 0.000002)), depth, interior);
}

/**
 * The direction of an octahedral encoding (\`oct-normals.ts\`), not normalized (the callers normalize): the lower
 * hemisphere folded back, branchless
 */
fn octDecode(e: vec2<f32>) -> vec3<f32> {
    let z = 1.0 - abs(e.x) - abs(e.y);
    let t = max(-z, 0.0);
    return vec3<f32>(e + select(vec2<f32>(t), vec2<f32>(-t), e >= vec2<f32>(0.0)), z);
}

/** The affine transform of the rows \`r0\` to \`r2\` (\`affine-rows.ts\`), the last row 0, 0, 0, 1 */
fn affineTransform(r0: vec4<f32>, r1: vec4<f32>, r2: vec4<f32>) -> mat4x4<f32> {
    return mat4x4<f32>(
        vec4<f32>(r0.x, r1.x, r2.x, 0.0),
        vec4<f32>(r0.y, r1.y, r2.y, 0.0),
        vec4<f32>(r0.z, r1.z, r2.z, 0.0),
        vec4<f32>(r0.w, r1.w, r2.w, 1.0)
    );
}

fn mat3From4(m: mat4x4<f32>) -> mat3x3<f32> {
    return mat3x3<f32>(m[0].xyz, m[1].xyz, m[2].xyz);
}

// see https://github.com/graphitemaster/normals_revisited and https://www.shadertoy.com/view/3s33zj
fn adjoint(m: mat4x4<f32>) -> mat3x3<f32> {
    return mat3x3<f32>(
        cross(m[1].xyz, m[2].xyz),
        cross(m[2].xyz, m[0].xyz),
        cross(m[0].xyz, m[1].xyz)
    );
}

fn hash(h: f32) -> f32 {
    return fract(sin(h) * 43758.5453123);
}

fn noise(x: vec3<f32>) -> f32 {
    let p = floor(x);
    var f = fract(x);
    f = f * f * (3.0 - 2.0 * f);

    let n = p.x + p.y * 157.0 + 113.0 * p.z;
    return mix(
        mix(mix(hash(n + 0.0), hash(n + 1.0), f.x),
            mix(hash(n + 157.0), hash(n + 158.0), f.x), f.y),
        mix(mix(hash(n + 113.0), hash(n + 114.0), f.x),
            mix(hash(n + 270.0), hash(n + 271.0), f.x), f.y), f.z);
}

fn fbm(x: vec3<f32>) -> f32 {
    var p = x;
    var f = 0.0;
    f += 0.5 * noise(p);
    p *= 2.01;
    f += 0.25 * noise(p);
    p *= 2.02;
    f += 0.125 * noise(p);
    return f;
}
`;

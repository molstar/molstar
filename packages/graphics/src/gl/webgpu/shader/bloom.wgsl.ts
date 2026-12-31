/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author Alexander Rose <alexander.rose@weirdbyte.de>
 */

import { depth_wgsl } from './chunks/depth.wgsl.js';
import { packing_wgsl } from './chunks/packing.wgsl.js';
import { quad_vert_wgsl, texture_read_wgsl } from './chunks/quad.wgsl.js';
import type { DefineLookup } from '../../renderable/schema.js';

/** The blended transparency of the luminosity seed, read with `dBlendTransparency` only */
const luminosity_transparent_wgsl = /* wgsl */ `
${texture_read_wgsl('tColorTransparent')}
${texture_read_wgsl('tDepthTransparent')}

fn getColorTransparent(coords: vec2<f32>) -> vec4<f32> {
    return read_tColorTransparent(coords);
}

fn getDepthTransparent(coords: vec2<f32>) -> f32 {
    return unpackRGBAToDepthWithAlpha(read_tDepthTransparent(coords)).x;
}
`;

/** Without blended transparency: nothing in front of the opaque scene (the far plane, depth reversed) */
const luminosity_opaque_wgsl = /* wgsl */ `
fn getColorTransparent(coords: vec2<f32>) -> vec4<f32> {
    return vec4<f32>(0.0);
}

fn getDepthTransparent(coords: vec2<f32>) -> f32 {
    return 0.0;
}
`;

/**
 * Bloom seed: bright parts of the composited scene (luminosity) or the emissive prepass; the transparent textures are
 * read with `dBlendTransparency` only (`WgslProgram.source`)
 */
export const bloom_luminosity_wgsl = (d: DefineLookup) => /* wgsl */ `
${depth_wgsl}
${packing_wgsl}
${quad_vert_wgsl}
${texture_read_wgsl('tColorOpaque')}
${texture_read_wgsl('tEmissive')}
${texture_read_wgsl('tDepthOpaque')}
${d('dBlendTransparency') ? luminosity_transparent_wgsl : luminosity_opaque_wgsl}

fn getDepthOpaque(coords: vec2<f32>) -> f32 {
    // depth textures are always available on WebGPU
    return read_tDepthOpaque(coords).r;
}

fn isBackground(depth: f32) -> bool {
    // the far plane (depth is reversed), packed or raw
    return depth == 0.0;
}

// linear light to sRGB, the colour without its alpha (uDisplayValues: bloom in display values)
fn bloomToDisplay(c: vec4<f32>) -> vec4<f32> {
    if (uObject.uDisplayValues == 0u) {
        return c;
    }
    let s = max(select(c.rgb, c.rgb / c.a, c.a > 0.0), vec3<f32>(0.0));
    let e = select(pow(s, vec3<f32>(0.41666)) * 1.055 - vec3<f32>(0.055), s * 12.92, s <= vec3<f32>(0.0031308));
    return vec4<f32>(select(e, e * c.a, c.a > 0.0), c.a);
}

@fragment
fn fragmentMain(in: VertexOutput) -> @location(0) vec4<f32> {
    let coords = fragmentUv(in.position, 1.0 / uObject.uTexSizeInv);
    var opaqueTexel = read_tColorOpaque(coords);
    let transparentTexel = getColorTransparent(coords);
    // fog illumination's un-fogged opaque seed by the opaque depth, matching standard's per-layer fog; it is opaque, its
    // alpha says how it is lit (\`tracing_output_wgsl\`)
    if (uObject.uOpaqueFogged == 0u) {
        let opaqueDepth = getDepthOpaque(coords);
        let viewZ = depthToViewZ(uObject.uIsOrtho, opaqueDepth, uObject.uNear, uObject.uFar);
        let fogFactor = smoothstep(uObject.uFogNear, uObject.uFogFar, abs(viewZ));
        opaqueTexel = vec4<f32>(opaqueTexel.rgb * (1.0 - fogFactor), select(1.0, opaqueTexel.a, isBackground(opaqueDepth)));
    }
    // PMA OVER composite, matches postprocessing's final transparency blend
    let texel = bloomToDisplay(transparentTexel + opaqueTexel * (1.0 - transparentTexel.a));
    let depth = max(getDepthOpaque(coords), getDepthTransparent(coords));

    if (isBackground(depth)) {
        return vec4<f32>(0.0);
    }

    #if defined(dMode_luminosity)
        // the threshold with a soft knee (\`uKnee\`, a part of the threshold): the part above it, a quadratic ramp into
        // it from below
        let l = dot(texel.rgb, vec3<f32>(0.2126, 0.7152, 0.0722));
        let t = uObject.uLuminosityThreshold;
        let k = t * uObject.uKnee;
        var soft = clamp(l - t + k, 0.0, 2.0 * k);
        soft = soft * soft / (4.0 * k + 1e-5);
        return texel * (max(l - t, soft) / max(l, 1e-5));
    #else
        // the prepass already holds the fogged emissive color, free of lighting/exposure
        return bloomToDisplay(read_tEmissive(coords));
    #endif
}
`;

/** the coarser or finer level (`InputSchema`), within the view in it: `inputUv` the output's uv to its */
const input_wgsl = /* wgsl */ `
fn inputUv(uv: vec2<f32>) -> vec2<f32> {
    return uv * uObject.uInputRect.zw + uObject.uInputRect.xy;
}

fn read_tInput(uv: vec2<f32>) -> vec4<f32> {
    let h = 0.5 * uObject.uInputTexSizeInv;
    return textureSampleLevel(tInput, sLinear, clamp(uv, uObject.uInputBounds.xy + h, uObject.uInputBounds.zw - h), 0.0);
}
`;

/** `down.frag.ts`'s: a level at half its input's size, the first Karis-weighted */
export const bloom_down_wgsl = /* wgsl */ `
${quad_vert_wgsl}
${input_wgsl}

fn karis(c: vec4<f32>) -> f32 {
    return 1.0 / (1.0 + dot(c.rgb, vec3<f32>(0.2126, 0.7152, 0.0722)));
}

@fragment
fn fragmentMain(in: VertexOutput) -> @location(0) vec4<f32> {
    let uv = inputUv(fragmentUv(in.position, 1.0 / uObject.uTexSizeInv));
    let d = uObject.uInputTexSizeInv;
    let c = read_tInput(uv);
    let a = read_tInput(uv + vec2<f32>(-d.x, -d.y));
    let b = read_tInput(uv + vec2<f32>(d.x, -d.y));
    let e = read_tInput(uv + vec2<f32>(-d.x, d.y));
    let f = read_tInput(uv + vec2<f32>(d.x, d.y));
    if (uObject.uKaris != 0u) {
        let wc = 4.0 * karis(c);
        let wa = karis(a);
        let wb = karis(b);
        let we = karis(e);
        let wf = karis(f);
        return (c * wc + a * wa + b * wb + e * we + f * wf) / (wc + wa + wb + we + wf);
    }
    return (4.0 * c + a + b + e + f) / 8.0;
}
`;

/** `up.frag.ts`'s: a tent of the coarser level and the down chain's at this size, weighted */
export const bloom_up_wgsl = /* wgsl */ `
${quad_vert_wgsl}
${input_wgsl}
${texture_read_wgsl('tLevel')}

@fragment
fn fragmentMain(in: VertexOutput) -> @location(0) vec4<f32> {
    let uv = fragmentUv(in.position, 1.0 / uObject.uTexSizeInv);
    let p = inputUv(uv);
    let d = uObject.uInputTexSizeInv * uObject.uSpread;
    let h = 0.5 * d;
    let sum = read_tInput(p + vec2<f32>(-d.x, 0.0)) + read_tInput(p + vec2<f32>(d.x, 0.0))
        + read_tInput(p + vec2<f32>(0.0, -d.y)) + read_tInput(p + vec2<f32>(0.0, d.y))
        + 2.0 * (read_tInput(p + vec2<f32>(-h.x, -h.y)) + read_tInput(p + vec2<f32>(h.x, -h.y))
            + read_tInput(p + vec2<f32>(-h.x, h.y)) + read_tInput(p + vec2<f32>(h.x, h.y)));
    let color = uObject.uInputWeight * sum / 12.0;
    // none in the last pass, whose view is elsewhere than the levels'
    if (uObject.uLevelWeight > 0.0) {
        return color + uObject.uLevelWeight * read_tLevel(uv);
    }
    return color;
}
`;

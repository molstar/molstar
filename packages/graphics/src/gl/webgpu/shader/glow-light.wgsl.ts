/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author Alexander Rose <alexander.rose@weirdbyte.de>
 */

import type { DefineLookup } from '../../renderable/schema.js';
import { depth_wgsl } from './chunks/depth.wgsl.js';
import { packing_wgsl } from './chunks/packing.wgsl.js';
import { quad_vert_wgsl, texture_read_wgsl } from './chunks/quad.wgsl.js';

/** The transparent emitters' render and the transparent depth, read with `dTransparency` only */
const reduce_transparent_wgsl = /* wgsl */ `
${texture_read_wgsl('tEmissiveTransparent')}
${texture_read_wgsl('tDepthTransparent')}

fn transparentLight(uv: vec2<f32>, duv: vec2<f32>) -> vec4<f32> {
    let e = read_tEmissiveTransparent(uv).rgb;
    let w = dot(e, vec3<f32>(0.2126, 0.7152, 0.0722));
    if (w <= 0.0) {
        return vec4<f32>(0.0);
    }
    return lightAt(e, w, unpackRGBAToDepthWithAlpha(read_tDepthTransparent(duv)).x);
}
`;

const reduce_opaque_wgsl = /* wgsl */ `
fn transparentLight(uv: vec2<f32>, duv: vec2<f32>) -> vec4<f32> {
    return vec4<f32>(0.0);
}
`;

/**
 * `reduce.frag.ts`'s (`gl/webgl/shader/glow-light/`): per cell the average emitted light and the average of its luma
 * times its distance, premultiplied; with `dTransparency` the transparent emitters too, at the transparent front depth;
 * with `dPosition` the average of the luma times the uv instead
 */
export const glow_light_reduce_wgsl = (d: DefineLookup) => /* wgsl */ `
${depth_wgsl}
${packing_wgsl}
${quad_vert_wgsl}
${texture_read_wgsl('tEmissive')}
${texture_read_wgsl('tDepth')}

/** the emitted light \`e\` (its luma \`w\`) at \`depth\` and its weighted distance; nothing on the background */
fn lightAt(e: vec3<f32>, w: f32, depth: f32) -> vec4<f32> {
    // the background (the far plane, depth is reversed)
    if (depth == 0.0) {
        return vec4<f32>(0.0);
    }
    let z = -depthToViewZ(uObject.uIsOrtho, depth, uObject.uNear, uObject.uFar);
    // at the near plane: a solid interior's cap where the near plane cuts an emitter, no surface of it: no light
    if (z <= uObject.uNear * 1.001) {
        return vec4<f32>(0.0);
    }
    let t = clamp((z - uObject.uNear) / (uObject.uFar - uObject.uNear), 0.0, 1.0);
    return vec4<f32>(e, w * t);
}

${d('dTransparency') ? reduce_transparent_wgsl : reduce_opaque_wgsl}

@fragment
fn fragmentMain(in: VertexOutput) -> @location(0) vec4<f32> {
    let cell = floor(in.position.xy);
    var sum = vec3<f32>(0.0);
    var distanceSum = 0.0;
    var positionSum = vec2<f32>(0.0);
    for (var y = 0; y < 8; y++) {
        for (var x = 0; x < 8; x++) {
            let px = cell * uObject.uCellSize - uObject.uCellOffset + vec2<f32>(f32(x), f32(y)) * uObject.uStride;
            let uv = (px + 0.5 * uObject.uStride) * uObject.uTexSizeInv;
            // the depths (nearest) at the first pixel's centre: at the filtered read's corner the one read is decided by
            // rounding, which the target's size changes
            let duv = (px + 0.5) * uObject.uTexSizeInv;
            // within the view's rectangle (\`uBounds\`): a cell at a stereo seam holds its own view's emitters alone
            let b = uObject.uBounds;
            if (uv.x < b.x || uv.y < b.y || uv.x > b.z || uv.y > b.w) {
                continue;
            }
            let e = read_tEmissive(uv).rgb;
            let w = dot(e, vec3<f32>(0.2126, 0.7152, 0.0722));
            var l = transparentLight(uv, duv);
            if (w > 0.0) {
                // depth textures are always available on WebGPU
                l += lightAt(e, w, read_tDepth(duv).r);
            }
            sum += l.rgb;
            distanceSum += l.a;
            positionSum += dot(l.rgb, vec3<f32>(0.2126, 0.7152, 0.0722)) * uv;
        }
    }
    ${d('dPosition') ? 'return vec4<f32>(positionSum, 0.0, 0.0) / 64.0;' : 'return vec4<f32>(sum, distanceSum) / 64.0;'}
}
`;

/** `down.frag.ts`'s: per cell the average of the 2x2 cells of the level below, those past its last none */
export const glow_light_down_wgsl = /* wgsl */ `
${quad_vert_wgsl}
${texture_read_wgsl('tIn')}

@fragment
fn fragmentMain(in: VertexOutput) -> @location(0) vec4<f32> {
    // the pair from the frame's grid (\`uInShift\`): none before the first
    let base = floor(in.position.xy) * 2.0 - uObject.uInShift;
    var sum = vec4<f32>(0.0);
    for (var j = 0; j < 2; j++) {
        for (var i = 0; i < 2; i++) {
            let c = base + vec2<f32>(f32(i), f32(j));
            if (c.x >= 0.0 && c.y >= 0.0 && c.x < uObject.uInSize.x && c.y < uObject.uInSize.y) {
                sum += read_tIn((c + 0.5) / uObject.uInSize);
            }
        }
    }
    return sum * 0.25;
}
`;

/** `gather.frag.ts`'s: the glow light on the opaque scene from the cells around a pixel, filtered */
export const glow_light_gather_wgsl = (d: DefineLookup) => /* wgsl */ `
${depth_wgsl}
${packing_wgsl}
${quad_vert_wgsl}
${texture_read_wgsl('tColor')}
${texture_read_wgsl('tEmissive')}
${texture_read_wgsl('tDepth')}
${texture_read_wgsl('tCells')}
${d('dCellPositions') ? texture_read_wgsl('tCellPositions') : ''}

const Luma = vec3<f32>(0.2126, 0.7152, 0.0722);
const PI = 3.14159265;

fn bounded(uv: vec2<f32>) -> vec2<f32> {
    let h = 0.5 * uObject.uTexSizeInv;
    return clamp(uv, uObject.uBounds.xy + h, uObject.uBounds.zw - h);
}

// the view position at \`uv\` (y down) and view distance \`z\`
fn viewPosition(uv: vec2<f32>, z: f32) -> vec3<f32> {
    let b = uObject.uBounds;
    let s = (uv - b.xy) / (b.zw - b.xy);
    let ndc = vec2<f32>(s.x * 2.0 - 1.0, 1.0 - s.y * 2.0);
    let p = uObject.uProjection;
    if (uObject.uIsOrtho == 1.0) {
        return vec3<f32>((ndc - p.zw) / p.xy, -z);
    }
    return vec3<f32>((ndc + p.zw) * z / p.xy, -z);
}

/** the receiver's depth: the opaque (a depth texture), or with \`dTransparentReceiver\` the transparent front's (packed) */
fn getDepth(uv: vec2<f32>) -> f32 {
    ${d('dTransparentReceiver') ? 'return unpackRGBAToDepthWithAlpha(read_tDepth(uv)).x;' : 'return read_tDepth(uv).r;'}
}

/** the receiver's colour: the transparent front's premultiplied */
fn getColor(uv: vec2<f32>) -> vec3<f32> {
    let c = read_tColor(uv);
    ${d('dTransparentReceiver') ? 'return select(c.rgb, c.rgb / c.a, c.a > 0.0);' : 'return c.rgb;'}
}

fn positionAt(uv: vec2<f32>) -> vec3<f32> {
    let depth = getDepth(bounded(uv));
    return viewPosition(uv, -depthToViewZ(uObject.uIsOrtho, depth, uObject.uNear, uObject.uFar));
}

@fragment
fn fragmentMain(in: VertexOutput) -> @location(0) vec4<f32> {
    // the full-size uv of this pixel of the target (half the size, or the full; the view from its first), at the centre
    // of the first full-size pixel it covers (\`uSampleShift\`): at half the size its centre falls between four, the one
    // a read takes there decided by rounding, which a tile's size changes
    let uv = uObject.uBounds.xy + (in.position.xy + uObject.uSampleShift) * uObject.uOutSizeInv;
    let depth = getDepth(uv);
    // the background (the far plane, depth is reversed): nothing lit, at the far plane for the upsampling
    if (depth == 0.0) {
        return vec4<f32>(0.0, 0.0, 0.0, 1.0);
    }
    let z = -depthToViewZ(uObject.uIsOrtho, depth, uObject.uNear, uObject.uFar);
    // at the near plane: a solid interior's cap where the near plane cuts a surface, no surface of the scene: unlit
    if (z <= uObject.uNear * 1.001) {
        return vec4<f32>(0.0);
    }
    let p = viewPosition(uv, z);
    // the normal from the neighbours' positions, oriented to the camera
    var n = normalize(cross(positionAt(uv + vec2<f32>(uObject.uTexSizeInv.x, 0.0)) - p, positionAt(uv + vec2<f32>(0.0, uObject.uTexSizeInv.y)) - p));
    if (dot(n, p) > 0.0) {
        n = -n;
    }

    // the cells of the view's rectangle, inset by half a cell texel
    let b = uObject.uBounds;
    // the cells around the pixel (the 7x7 about its own), each read once at its centre: a light per cell, faded by its
    // distance to the pixel (in cells, from 2 to 3): no cell enters or leaves at once, so no edge anywhere; those not
    // overlapping the view's rectangle skipped (a stereo eye its own; the last cells partly past the image kept)
    // the cells' count, whole: the inverse of the inverse lands above an integer (61.0000038 for 61), a phantom cell past
    // the last when the image is a multiple of the cell's size
    let cellCount = round(1.0 / uObject.uCellTexSizeInv);
    // the frame's cells (\`uCellOffset\`: the target's first pixel into its first cell)
    let cellShift = uObject.uCellOffset / uObject.uCellSize;
    let cellPos = uv * uObject.uCellScale * cellCount + cellShift;
    let cell0 = floor(cellPos);
    let boundsMin = b.xy * uObject.uCellScale * cellCount + cellShift;
    let boundsMax = b.zw * uObject.uCellScale * cellCount + cellShift;
    let radius = uObject.uRadius;
    var sum = vec3<f32>(0.0);
    for (var j = -3; j <= 3; j++) {
        for (var i = -3; i <= 3; i++) {
            let center = cell0 + vec2<f32>(f32(i), f32(j)) + 0.5;
            let corner = center - 0.5;
            if (corner.x < 0.0 || corner.y < 0.0 || corner.x >= cellCount.x || corner.y >= cellCount.y) {
                continue;
            }
            if (corner.x + 1.0 <= boundsMin.x || corner.y + 1.0 <= boundsMin.y || corner.x >= boundsMax.x || corner.y >= boundsMax.y) {
                continue;
            }
            let fade = 1.0 - smoothstep(2.0, 3.0, length(cellPos - center));
            if (fade <= 0.0) {
                continue;
            }
            let cuv = center * uObject.uCellTexSizeInv;
            let light = read_tCells(cuv);
            let w = dot(light.rgb, Luma);
            if (w <= 0.0) {
                continue;
            }
            let lz = uObject.uNear + light.a / w * (uObject.uFar - uObject.uNear);
            // the light where its emitters are in the cell: the same at any cell size
            ${d('dCellPositions') ? 'let puv = read_tCellPositions(cuv).rg / w;' : 'let puv = (center - cellShift) / (uObject.uCellScale * cellCount);'}
            let v = viewPosition(puv, lz) - p;
            let d = length(v);
            let q = d / radius;
            let f = 1.0 / ((1.0 + q * q) * (1.0 + q * q)) * (1.0 - smoothstep(2.0 * radius, 3.0 * radius, d));
            let nl = mix(0.7, 1.0, 0.5 + 0.5 * dot(n, v / max(d, 1e-4)));
            // the cell's side in the scene at its distance
            var side = uObject.uCellSize * lz / uObject.uPixelScale;
            if (uObject.uIsOrtho == 1.0) {
                side = uObject.uCellSize / uObject.uPixelScale;
            }
            sum += light.rgb * f * nl * side * side * fade;
        }
    }
    // each cell a point light of its emitting area in atoms' disks (1.5 Å): the radius sets the reach, not the
    // brightness (a small emitter is as bright next to it at any radius)
    sum /= PI * 1.5 * 1.5;
    let color = getColor(uv);
    let receiver = (0.2 + 0.8 * dot(color, Luma)) * (1.0 - clamp(dot(read_tEmissive(uv).rgb, Luma), 0.0, 1.0));
    let fog = 1.0 - smoothstep(uObject.uFogNear, uObject.uFogFar, z);
    // the view distance as a part of the near to the far plane, for the compose program's depth-aware upsampling
    return vec4<f32>(uObject.uIntensity * receiver * fog * sum, clamp((z - uObject.uNear) / (uObject.uFar - uObject.uNear), 0.0, 1.0));
}
`;

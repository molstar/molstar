/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author Alexander Rose <alexander.rose@weirdbyte.de>
 */

import { depth_wgsl } from './chunks/depth.wgsl.js';
import { packing_wgsl } from './chunks/packing.wgsl.js';
import { quad_vert_wgsl } from './chunks/quad.wgsl.js';

/** One pass of the illumination denoiser (`DenoisePass`, `effects.md §4`) */
export const denoise_wgsl = /* wgsl */ `
${depth_wgsl}
${packing_wgsl}
${quad_vert_wgsl}

fn getViewZ(depth: f32) -> f32 {
    #if dOrthographic == 1
        return orthographicDepthToViewZ(depth, uObject.uNear, uObject.uFar);
    #else
        return perspectiveDepthToViewZ(depth, uObject.uNear, uObject.uFar);
    #endif
}

fn isBackground(depth: f32) -> bool {
    return depth == 0.0;
}

/** what the light of two pixels is told apart by: the share that leaves the scene and a quarter of what other surfaces
 * reflect, which is many times brighter beside an emitter */
fn getTone(light: vec4<f32>) -> f32 {
    return light.a + 0.25 * dot(light.rgb, vec3<f32>(1.0 / 3.0));
}

// how far off the plane of the pixel's surface a tap is, in pixels: \`offset\` from it (y up), \`facing\` the pixel's ray
// along \`normal\`
fn getOff(normal: vec3<f32>, facing: f32, viewZ: f32, offset: vec2<f32>, tapDepth: f32) -> f32 {
    #if dOrthographic == 1
        return dot(normal.xy, offset) + normal.z * (getViewZ(tapDepth) - viewZ) * uObject.uEye.z;
    #else
        return (facing + dot(normal.xy, offset)) * getViewZ(tapDepth) / viewZ - facing;
    #endif
}

@fragment
fn fragmentMain(in: VertexOutput) -> @location(0) vec4<f32> {
    let pixel = vec2<i32>(in.position.xy);
    let depth = textureLoad(tDepth, pixel, 0).r;
    if (isBackground(depth)) {
        #if defined(dFill)
            return vec4<f32>(0.0);
        #else
            return textureLoad(tLight, pixel, 0);
        #endif
    }

    let viewZ = getViewZ(depth);
    let normal = unpackRGBAToNormal(textureLoad(tNormal, pixel, 0));
    // the pixel's ray in units of pixels (bottom-left origin, as the view's y), along the normal
    let glFragCoord = vec2<f32>(in.position.x, uObject.uTexSize.y - in.position.y);
    let facing = dot(normal, vec3<f32>(glFragCoord - uObject.uEye.xy, -uObject.uEye.z));

    let lower = uObject.uBounds.xy * uObject.uTexSize;
    let upper = uObject.uBounds.zw * uObject.uTexSize;

    #if defined(dFill)
        // no surface, left as it is shaded
        if (all(normal == vec3<f32>(0.0))) {
            return vec4<f32>(0.0, 0.0, 0.0, 1.0);
        }
        var sum = vec4<f32>(0.0);
        var weightSum = 0.0;
        for (var y = -1; y <= 1; y++) {
            for (var x = -1; x <= 1; x++) {
                let texel = pixel / 2 + vec2<i32>(x, y);
                let tap = texel * 2;
                let position = vec2<f32>(tap) + 0.5;
                if (any(position < lower) || any(position > upper)) {
                    continue;
                }
                let tapDepth = textureLoad(tDepth, tap, 0).r;
                if (isBackground(tapDepth)) {
                    continue;
                }
                let way = position - in.position.xy;
                let off = getOff(normal, facing, viewZ, vec2<f32>(way.x, -way.y), tapDepth);
                // where none is on the pixel's surface, the nearest
                let weight = exp(-0.25 * dot(way, way)) * (exp(-off * off) + 1e-4 / (1.0 + off * off));
                sum += weight * textureLoad(tLight, texel, 0);
                weightSum += weight;
            }
        }
        // none around at all: as nothing hides it
        if (weightSum == 0.0) {
            return vec4<f32>(0.0, 0.0, 0.0, 1.0);
        }
        return sum / weightSum;
    #else
        let light = textureLoad(tLight, pixel, 0);
        let tone = getTone(light);
        // the weights (1 2 1) x (1 2 1) / 16
        var sum = 0.25 * light;
        var weightSum = 0.25;
        for (var y = -1; y <= 1; y++) {
            for (var x = -1; x <= 1; x++) {
                if (x == 0 && y == 0) {
                    continue;
                }

                let offset = vec2<f32>(f32(x), f32(y)) * uObject.uStep;
                let position = in.position.xy + vec2<f32>(offset.x, -offset.y);
                if (any(position < lower) || any(position > upper)) {
                    continue;
                }
                let tap = vec2<i32>(position);
                let tapDepth = textureLoad(tDepth, tap, 0).r;
                if (isBackground(tapDepth)) {
                    continue;
                }
                let tapLight = textureLoad(tLight, tap, 0);

                let off = getOff(normal, facing, viewZ, offset, tapDepth);
                let difference = (getTone(tapLight) - tone) / uObject.uTolerance;

                let weight = select(0.0625, 0.125, x == 0 || y == 0) * exp(-off * off - 0.5 * difference * difference);
                sum += weight * tapLight;
                weightSum += weight;
            }
        }
        return sum / weightSum;
    #endif
}
`;

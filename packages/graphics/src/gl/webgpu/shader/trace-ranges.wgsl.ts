/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author Alexander Rose <alexander.rose@weirdbyte.de>
 */

import { depth_wgsl } from './chunks/depth.wgsl.js';
import { packing_wgsl } from './chunks/packing.wgsl.js';
import { quad_vert_wgsl } from './chunks/quad.wgsl.js';

/** The cells of one level of `TraceRanges`, from the surfaces seen or from the level before */
export const trace_ranges_wgsl = /* wgsl */ `
${depth_wgsl}
${packing_wgsl}
${quad_vert_wgsl}

// the front and the back of no surface
const Nothing = vec2<f32>(-1e10, 1e10);

fn getViewZ(depth: f32) -> f32 {
    #if dOrthographic == 1
        return orthographicDepthToViewZ(depth, uObject.uNear, uObject.uFar);
    #else
        return perspectiveDepthToViewZ(depth, uObject.uNear, uObject.uFar);
    #endif
}

// view z of the front and of the back of the surface seen in texel \`i\`, as thick as the trace takes it to be
fn getSurface(i: vec2<i32>) -> vec2<f32> {
    #if defined(dPackedDepth)
        let depth = unpackRGBAToDepth(textureLoad(tDepth, i, 0));
    #else
        let depth = textureLoad(tDepth, i, 0).r;
    #endif
    let uv = (vec2<f32>(i) + 0.5) / uObject.uTexSize;
    if (depth == 0.0 || any(uv < uObject.uBounds.xy) || any(uv > uObject.uBounds.zw)) {
        return Nothing;
    }
    let front = getViewZ(depth);
    if (uObject.uFrontThickness > 0.0) {
        return vec2<f32>(front, front - max(uObject.uMinThickness, uObject.uFrontThickness * textureLoad(tColor, i, 0).a));
    }
    #if defined(dThicknessMode_auto)
        let back = getViewZ(unpackRGBAToDepth(textureLoad(tThickness, i, 0)));
        let thickness = (front - back) * uObject.uThicknessFactor * textureLoad(tColor, i, 0).a;
        return vec2<f32>(front, front - max(uObject.uMinThickness, thickness));
    #else
        return vec2<f32>(front, front - uObject.uThickness);
    #endif
}

@fragment
fn fragmentMain(in: VertexOutput) -> @location(0) vec4<f32> {
    let cell = vec2<i32>(in.position.xy) - vec2<i32>(uObject.uOrigin);
    let start = vec2<i32>(uObject.uSource.xy);
    if (uObject.uLevel == 0) {
        return textureLoad(tSource, start + cell, 0);
    }

    let last = vec2<i32>(uObject.uSource.zw) - 1;
    var range = Nothing;
    var farthest = Nothing;
    for (var y = 0; y < 2; y++) {
        for (var x = 0; x < 2; x++) {
            let i = min(cell * 2 + vec2<i32>(x, y), last);
            var surface: vec2<f32>;
            if (uObject.uLevel == 1) {
                surface = getSurface(i);
                if (surface.x != Nothing.x && (farthest.x == Nothing.x || surface.x < farthest.x)) {
                    farthest = surface;
                }
            } else {
                surface = textureLoad(tSource, start + i, 0).xy;
            }
            range = vec2<f32>(max(range.x, surface.x), min(range.y, surface.y));
        }
    }
    return vec4<f32>(range, farthest);
}
`;

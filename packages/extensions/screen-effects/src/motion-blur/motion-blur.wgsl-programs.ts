/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author Alexander Rose <alexander.rose@weirdbyte.de>
 */

// The WGSL program of motion blur (in a WebGL-only build this module is an empty stub)

import {
  quad_vert_wgsl,
  registerWgslProgram,
  texture_read_bounded_wgsl,
  texture_read_wgsl,
} from '@molstar/graphics/gl/extend/webgpu';

const motion_blur_wgsl = /* wgsl */ `
${quad_vert_wgsl}
${texture_read_bounded_wgsl('tColor')}
${texture_read_wgsl('tSceneDepth')}

// the motion's length at most this part of the view
const MaxLength = 0.1;

@fragment
fn fragmentMain(in: VertexOutput) -> @location(0) vec4<f32> {
    let uv = in.position.xy * uObject.uTexSizeInv;
    if (uObject.uShutter == 0.0) {
        return read_tColor(uv);
    }
    // the pixel in the view's clip space (y up, depth in [0, 1] reversed), then where it was in the last frame's
    let bounds = uObject.uBounds;
    let size = bounds.zw - bounds.xy;
    let s = (uv - bounds.xy) / size;
    let ndc = vec2<f32>(s.x * 2.0 - 1.0, 1.0 - s.y * 2.0);
    let world = uObject.uInvViewProjection * vec4<f32>(ndc, read_tSceneDepth(uv).r, 1.0);
    let previous = uObject.uPrevViewProjection * vec4<f32>(world.xyz / world.w, 1.0);
    let p = previous.xy / previous.w;
    let previousUv = bounds.xy + vec2<f32>(p.x * 0.5 + 0.5, 0.5 - p.y * 0.5) * size;
    var motion = (uv - previousUv) * uObject.uShutter;
    let len = length(motion / size);
    if (len > MaxLength) {
        motion *= MaxLength / len;
    }

    let n = uObject.uSamples;
    var sum = vec4<f32>(0.0);
    for (var i = 0; i < n; i++) {
        let t = f32(i) / f32(n - 1) - 0.5;
        sum += read_tColor(uv - motion * t);
    }
    return sum / f32(n);
}
`;

registerWgslProgram('motion-blur', { source: motion_blur_wgsl, variants: ['compute'] });

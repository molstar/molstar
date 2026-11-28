/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author Alexander Rose <alexander.rose@weirdbyte.de>
 */

// The WGSL program of the depth tint (in a WebGL-only build this module is an empty stub)

import {
  quad_vert_wgsl,
  registerWgslProgram,
  texture_read_bounded_wgsl,
  texture_read_wgsl,
} from '@molstar/graphics/gl/extend/webgpu';

const depth_tint_wgsl = /* wgsl */ `
${quad_vert_wgsl}
${texture_read_bounded_wgsl('tColor')}
${texture_read_wgsl('tSceneDepth')}

@fragment
fn fragmentMain(in: VertexOutput) -> @location(0) vec4<f32> {
    let uv = in.position.xy * uObject.uTexSizeInv;
    let color = read_tColor(uv);
    let depth = read_tSceneDepth(uv).r;
    // the background (the far plane, depth is reversed): untouched
    if (depth == 0.0) {
        return color;
    }
    // the pixel's view distance, by the view's clip space (y up)
    let b = uObject.uBounds;
    let s = (uv - b.xy) / (b.zw - b.xy);
    let ndc = vec2<f32>(s.x * 2.0 - 1.0, 1.0 - s.y * 2.0);
    let view = uObject.uInvProjection * vec4<f32>(ndc, depth, 1.0);
    let d = (-view.z / view.w - uObject.uNear) / (uObject.uFar - uObject.uNear);
    let t = smoothstep(uObject.uStart, uObject.uEnd, d);
    // premultiplied: the grey and the tint at the pixel's coverage, the alpha kept
    let l = dot(color.rgb, vec3<f32>(0.2126, 0.7152, 0.0722));
    let rgb = mix(color.rgb, vec3<f32>(l), uObject.uDesaturation * t);
    return vec4<f32>(mix(rgb, uObject.uColor * color.a, uObject.uStrength * t), color.a);
}
`;

registerWgslProgram('depth-tint', { source: depth_tint_wgsl, variants: ['compute'] });

/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author Alexander Rose <alexander.rose@weirdbyte.de>
 */

// The WGSL program of the colour vision simulation (in a WebGL-only build this module is an empty stub)

import { quad_vert_wgsl, registerWgslProgram, texture_read_bounded_wgsl } from '@molstar/graphics/gl/extend/webgpu';

const color_vision_wgsl = /* wgsl */ `
${quad_vert_wgsl}
${texture_read_bounded_wgsl('tColor')}

fn toLinear(c: vec3<f32>) -> vec3<f32> {
    return select(c / 12.92, pow((c + 0.055) / 1.055, vec3<f32>(2.4)), c > vec3<f32>(0.04045));
}

fn toSrgb(c: vec3<f32>) -> vec3<f32> {
    return select(c * 12.92, 1.055 * pow(c, vec3<f32>(1.0 / 2.4)) - 0.055, c > vec3<f32>(0.0031308));
}

@fragment
fn fragmentMain(in: VertexOutput) -> @location(0) vec4<f32> {
    let color = read_tColor(in.position.xy * uObject.uTexSizeInv);
    let a = color.a;
    // the deficiency's matrix on linear RGB, without the alpha (premultiplied colour), premultiplied again after
    let straight = select(color.rgb, color.rgb / a, a > 0.0);
    let zero = vec3<f32>(0.0);
    // the extended range: the light above white kept (up to half-float's largest, the target's)
    let top = select(vec3<f32>(1.0), vec3<f32>(65504.0), uObject.uExtended != 0u);
    let c = toSrgb(clamp(uObject.uMatrix * toLinear(clamp(straight, zero, top)), zero, top));
    return vec4<f32>(c * a, a);
}
`;

registerWgslProgram('color-vision', { source: color_vision_wgsl, variants: ['compute'] });

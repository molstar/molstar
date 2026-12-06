/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author Alexander Rose <alexander.rose@weirdbyte.de>
 */

// The WGSL program of colour grading (in a WebGL-only build this module is an empty stub)

import { quad_vert_wgsl, registerWgslProgram, texture_read_bounded_wgsl } from '@molstar/graphics/gl/extend/webgpu';

const color_grading_wgsl = /* wgsl */ `
${quad_vert_wgsl}
${texture_read_bounded_wgsl('tColor')}

@fragment
fn fragmentMain(in: VertexOutput) -> @location(0) vec4<f32> {
    let color = read_tColor(in.position.xy * uObject.uTexSizeInv);
    let a = color.a;
    // graded without the alpha (premultiplied colour), premultiplied again after
    var c = select(color.rgb, color.rgb / a, a > 0.0);
    c = c * uObject.uScale;
    c = (c - 0.5) * uObject.uContrast + 0.5;
    let luminance = dot(c, vec3<f32>(0.2126, 0.7152, 0.0722));
    c = mix(vec3<f32>(luminance), c, uObject.uSaturation);
    // the extended range: the light above white kept (up to half-float's largest, the target's)
    let top = select(vec3<f32>(1.0), vec3<f32>(65504.0), uObject.uExtended != 0u);
    c = pow(clamp(c, vec3<f32>(0.0), top), vec3<f32>(uObject.uInvGamma));
    return vec4<f32>(c * a, a);
}
`;

registerWgslProgram('color-grading', { source: color_grading_wgsl, variants: ['compute'] });

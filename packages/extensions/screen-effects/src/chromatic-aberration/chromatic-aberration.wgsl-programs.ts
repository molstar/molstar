/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author Alexander Rose <alexander.rose@weirdbyte.de>
 */

// The WGSL program of chromatic aberration (in a WebGL-only build this module is an empty stub)

import { quad_vert_wgsl, registerWgslProgram, texture_read_bounded_wgsl } from '@molstar/graphics/gl/extend/webgpu';

const chromatic_aberration_wgsl = /* wgsl */ `
${quad_vert_wgsl}
${texture_read_bounded_wgsl('tColor')}

@fragment
fn fragmentMain(in: VertexOutput) -> @location(0) vec4<f32> {
    let uv = in.position.xy * uObject.uTexSizeInv;
    let center = 0.5 * (uObject.uBounds.xy + uObject.uBounds.zw);
    let offset = (uv - center) * uObject.uStrength;
    let color = read_tColor(uv);
    let r = read_tColor(uv - offset).r;
    let b = read_tColor(uv + offset).b;
    return vec4<f32>(r, color.g, b, color.a);
}
`;

registerWgslProgram('chromatic-aberration', { source: chromatic_aberration_wgsl, variants: ['compute'] });

/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author Alexander Rose <alexander.rose@weirdbyte.de>
 */

// The WGSL program of the vignette (in a WebGL-only build this module is an empty stub)

import { quad_vert_wgsl, registerWgslProgram, texture_read_bounded_wgsl } from '@molstar/graphics/gl/extend/webgpu';

const vignette_wgsl = /* wgsl */ `
${quad_vert_wgsl}
${texture_read_bounded_wgsl('tColor')}

@fragment
fn fragmentMain(in: VertexOutput) -> @location(0) vec4<f32> {
    let uv = in.position.xy * uObject.uTexSizeInv;
    let color = read_tColor(uv);
    // in pixels from the view's center, by half its shorter side: round whatever the aspect
    let b = uObject.uBounds;
    let center = 0.5 * (b.xy + b.zw);
    let size = (b.zw - b.xy) / uObject.uTexSizeInv;
    let r = length((uv - center) / uObject.uTexSizeInv) / (0.5 * min(size.x, size.y));
    let v = uObject.uStrength * smoothstep(uObject.uRadius, uObject.uRadius + uObject.uSoftness, r);
    // premultiplied: the color at the pixel's coverage, the alpha kept
    return vec4<f32>(mix(color.rgb, uObject.uColor * color.a, v), color.a);
}
`;

registerWgslProgram('vignette', { source: vignette_wgsl, variants: ['compute'] });

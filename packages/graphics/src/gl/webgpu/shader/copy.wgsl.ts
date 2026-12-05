/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author Alexander Rose <alexander.rose@weirdbyte.de>
 */

import { quad_vert_wgsl, texture_read_wgsl } from './chunks/quad.wgsl.js';

/**
 * Copies `tColor`, filtered as on WebGL when the source texture is linear (e.g. depth downsampling); `dUnpremultiply`
 * divides by alpha; `dTopDown` needs nothing: WebGPU stores rows top to bottom
 */
export const copy_wgsl = /* wgsl */ `
${quad_vert_wgsl}
${texture_read_wgsl('tColor')}

@fragment
fn fragmentMain(in: VertexOutput) -> @location(0) vec4<f32> {
    // from the offset on (a crop): positions from the top-left, as the rows
    var color = read_tColor(fragmentUv(vec4<f32>(in.position.xy + uObject.uTexOffset, in.position.zw), uObject.uTexSize));
    #if defined(dUnpremultiply)
        // as PixelData.divideByAlpha: a texel without alpha kept, colors lifted above alpha clamped (but in the
        // extended range, where light above 1 is light)
        if (color.a > 0.0) {
            #if defined(dUnclamped)
                color = vec4<f32>(color.rgb / color.a, color.a);
            #else
                color = vec4<f32>(min(color.rgb / color.a, vec3<f32>(1.0)), color.a);
            #endif
        }
    #endif
    return color;
}
`;

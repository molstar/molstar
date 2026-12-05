/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author Alexander Rose <alexander.rose@weirdbyte.de>
 */

// The WGSL program of pixelate (in a WebGL-only build this module is an empty stub)

import { quad_vert_wgsl, registerWgslProgram, texture_read_bounded_wgsl } from '@molstar/graphics/gl/extend/webgpu';

const pixelate_wgsl = /* wgsl */ `
${quad_vert_wgsl}
${texture_read_bounded_wgsl('tColor')}

@fragment
fn fragmentMain(in: VertexOutput) -> @location(0) vec4<f32> {
    let size = uObject.uSize;
    // the blocks laid from the view's center (in pixels): the same blocks whichever way y runs
    let center = 0.5 * (uObject.uBounds.xy + uObject.uBounds.zw) / uObject.uTexSizeInv;
    let blockMin = center + floor((in.position.xy - center) / size) * size;
    // 4x4 filtered reads across the block (each the average of 2x2 pixels): its average
    var sum = vec4<f32>(0.0);
    for (var j = 0; j < 4; j++) {
        for (var i = 0; i < 4; i++) {
            let s = blockMin + (vec2<f32>(f32(i), f32(j)) + 0.5) * (size / 4.0);
            sum += read_tColor(s * uObject.uTexSizeInv);
        }
    }
    var color = sum / 16.0;
    let levels = uObject.uLevels;
    if (levels >= 2.0 && color.a > 0.0) {
        // each channel to its levels, on the colour without its alpha
        let c = floor(color.rgb / color.a * (levels - 1.0) + 0.5) / (levels - 1.0);
        color = vec4<f32>(c * color.a, color.a);
    }
    return color;
}
`;

registerWgslProgram('pixelate', { source: pixelate_wgsl, variants: ['compute'] });

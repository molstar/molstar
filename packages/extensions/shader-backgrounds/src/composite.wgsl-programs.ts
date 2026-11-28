/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author Alexander Rose <alexander.rose@weirdbyte.de>
 */

// The WGSL composite of a background drawn at a fraction of the view (in a WebGL-only build this module is an empty
// stub): the scene over the background, read linearly from its target

import { quad_vert_wgsl, registerWgslProgram, texture_read_bounded_wgsl } from '@molstar/graphics/gl/extend/webgpu';

const composite_wgsl = /* wgsl */ `
${quad_vert_wgsl}
${texture_read_bounded_wgsl('tBackground')}

@fragment
fn fragmentMain(in: VertexOutput) -> @location(0) vec4<f32> {
    let vp = uObject.uViewport;
    let uv = (in.position.xy - vp.xy) / vp.zw;
    let b = uObject.uBounds;
    let background = read_tBackground(mix(b.xy, b.zw, uv));
    let scene = textureLoad(tColor, vec2<i32>(in.position.xy), 0);
    return scene + background * (1.0 - scene.a);
}
`;

registerWgslProgram('shader-background-composite', { source: composite_wgsl, variants: ['compute'] });

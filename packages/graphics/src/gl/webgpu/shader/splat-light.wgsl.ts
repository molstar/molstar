/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

import { quad_vert_wgsl, texture_read_wgsl } from './chunks/quad.wgsl.js';

/** The sums of splats that add light through their channels' windows, as light: see `SplatLightPass` */
export const splat_light_wgsl = /* wgsl */ `
${quad_vert_wgsl}
${texture_read_wgsl('tSplatLight')}

fn sRGBToLinear3(c: vec3<f32>) -> vec3<f32> {
    return select(pow(c * 0.9478672986 + vec3<f32>(0.0521327014), vec3<f32>(2.4)), c * 0.0773993808, c <= vec3<f32>(0.04045));
}

@fragment
fn fragmentMain(in: VertexOutput) -> @location(0) vec4<f32> {
    // per channel: none at the window's start, all of its color from the end on; not above it (a color, not a light)
    let sums = read_tSplatLight(fragmentUv(in.position, uObject.uTexSize));
    let v = clamp((sums - uObject.uWindowFrom) * uObject.uWindowScale, vec4<f32>(0.0), vec4<f32>(1.0));
    var light = vec3<f32>(0.0);
    for (var i = 0; i < 4; i++) {
        let c = uObject.uChannelColor[i].rgb * v[i];
        // the window is of display values, decoded where the scene is in linear light
        light += select(c, sRGBToLinear3(c), uObject.uLinearColor != 0u);
    }
    // adds to what is behind it, which it doesn't cover; over a transparent background as opaque as it is bright
    let cover = min(max(light.r, max(light.g, light.b)), 1.0);
    return vec4<f32>(light, select(0.0, cover, uObject.uTransparentBackground != 0u));
}
`;

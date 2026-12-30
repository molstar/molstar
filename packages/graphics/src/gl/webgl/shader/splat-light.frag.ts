/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

import { common } from './chunks/common.glsl.js';

/** The sums of splats that add light through their channels' windows, as light: see `SplatLightPass` */
export const splatLight_frag = `
precision highp float;

${common}

void main() {
    // per channel: none at the window's start, all of its color from the end on; not above it (a color, not a light)
    vec4 v = clamp((texture2D(tSplatLight, gl_FragCoord.xy / uTexSize) - uWindowFrom) * uWindowScale, 0.0, 1.0);
    vec3 light = vec3(0.0);
    for (int i = 0; i < 4; ++i) {
        vec3 c = uChannelColor[i].rgb * v[i];
        // the window is of display values, decoded where the scene is in linear light
        light += uLinearColor ? sRGBToLinear(vec4(c, 1.0)).rgb : c;
    }
    // adds to what is behind it, which it doesn't cover; over a transparent background as opaque as it is bright
    gl_FragColor = vec4(light, uTransparentBackground ? min(max(light.r, max(light.g, light.b)), 1.0) : 0.0);
}
`;

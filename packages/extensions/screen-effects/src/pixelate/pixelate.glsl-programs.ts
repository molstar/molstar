/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author Alexander Rose <alexander.rose@weirdbyte.de>
 */

// The GLSL program of pixelate (in a WebGPU-only build this module is an empty stub)

import { bounded_uv_glsl, quad_vert, registerGlslProgram } from '@molstar/graphics/gl/extend/webgl';

const pixelate_frag = `
precision highp float;

${bounded_uv_glsl}

void main() {
    // the blocks laid from the view's center (in pixels): the same blocks whichever way y runs
    vec2 center = 0.5 * (uBounds.xy + uBounds.zw) / uTexSizeInv;
    vec2 blockMin = center + floor((gl_FragCoord.xy - center) / uSize) * uSize;
    // 4x4 filtered reads across the block (each the average of 2x2 pixels): its average
    vec4 sum = vec4(0.0);
    for (int j = 0; j < 4; ++j) {
        for (int i = 0; i < 4; ++i) {
            vec2 s = blockMin + (vec2(float(i), float(j)) + 0.5) * (uSize / 4.0);
            sum += texture2D(tColor, bounded(s * uTexSizeInv));
        }
    }
    vec4 color = sum / 16.0;
    if (uLevels >= 2.0 && color.a > 0.0) {
        // each channel to its levels, on the colour without its alpha
        vec3 c = color.rgb / color.a;
        c = floor(c * (uLevels - 1.0) + 0.5) / (uLevels - 1.0);
        color.rgb = c * color.a;
    }
    gl_FragColor = color;
}
`;

registerGlslProgram('pixelate', quad_vert, pixelate_frag);

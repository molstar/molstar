/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author Alexander Rose <alexander.rose@weirdbyte.de>
 */

// The GLSL program of the vignette (in a WebGPU-only build this module is an empty stub)

import { bounded_uv_glsl, quad_vert, registerGlslProgram } from '@molstar/graphics/gl/extend/webgl';

const vignette_frag = `
precision highp float;

${bounded_uv_glsl}

void main() {
    vec2 uv = gl_FragCoord.xy * uTexSizeInv;
    vec4 color = texture2D(tColor, bounded(uv));
    // in pixels from the view's center, by half its shorter side: round whatever the aspect
    vec2 center = 0.5 * (uBounds.xy + uBounds.zw);
    vec2 size = (uBounds.zw - uBounds.xy) / uTexSizeInv;
    float r = length((uv - center) / uTexSizeInv) / (0.5 * min(size.x, size.y));
    float v = uStrength * smoothstep(uRadius, uRadius + uSoftness, r);
    // premultiplied: the color at the pixel's coverage, the alpha kept
    gl_FragColor = vec4(mix(color.rgb, uColor * color.a, v), color.a);
}
`;

registerGlslProgram('vignette', quad_vert, vignette_frag);

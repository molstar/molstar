/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author Alexander Rose <alexander.rose@weirdbyte.de>
 */

// The GLSL program of chromatic aberration (in a WebGPU-only build this module is an empty stub)

import { bounded_uv_glsl, quad_vert, registerGlslProgram } from '@molstar/graphics/gl/extend/webgl';

const chromatic_aberration_frag = `
precision highp float;

${bounded_uv_glsl}

void main() {
    vec2 uv = gl_FragCoord.xy * uTexSizeInv;
    vec2 center = 0.5 * (uBounds.xy + uBounds.zw);
    vec2 offset = (uv - center) * uStrength;
    vec4 color = texture2D(tColor, bounded(uv));
    float r = texture2D(tColor, bounded(uv - offset)).r;
    float b = texture2D(tColor, bounded(uv + offset)).b;
    gl_FragColor = vec4(r, color.g, b, color.a);
}
`;

registerGlslProgram('chromatic-aberration', quad_vert, chromatic_aberration_frag);

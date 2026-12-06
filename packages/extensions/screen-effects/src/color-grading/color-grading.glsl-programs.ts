/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author Alexander Rose <alexander.rose@weirdbyte.de>
 */

// The GLSL program of colour grading (in a WebGPU-only build this module is an empty stub)

import { bounded_uv_glsl, quad_vert, registerGlslProgram } from '@molstar/graphics/gl/extend/webgl';

const color_grading_frag = `
precision highp float;

${bounded_uv_glsl}

void main() {
    vec4 color = texture2D(tColor, bounded(gl_FragCoord.xy * uTexSizeInv));
    float a = color.a;
    // graded without the alpha (premultiplied colour), premultiplied again after
    vec3 c = a > 0.0 ? color.rgb / a : color.rgb;
    c *= uScale;
    c = (c - 0.5) * uContrast + 0.5;
    float luminance = dot(c, vec3(0.2126, 0.7152, 0.0722));
    c = mix(vec3(luminance), c, uSaturation);
    // the extended range: the light above white kept (up to half-float's largest, the target's)
    c = pow(clamp(c, 0.0, uExtended ? 65504.0 : 1.0), vec3(uInvGamma));
    gl_FragColor = vec4(c * a, a);
}
`;

registerGlslProgram('color-grading', quad_vert, color_grading_frag);

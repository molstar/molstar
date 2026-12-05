/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author Alexander Rose <alexander.rose@weirdbyte.de>
 */

// The GLSL program of the colour vision simulation (in a WebGPU-only build this module is an empty stub)

import { bounded_uv_glsl, quad_vert, registerGlslProgram } from '@molstar/graphics/gl/extend/webgl';

const color_vision_frag = `
precision highp float;

${bounded_uv_glsl}

vec3 toLinear(const in vec3 c) {
    return mix(c / 12.92, pow((c + 0.055) / 1.055, vec3(2.4)), step(vec3(0.04045), c));
}

vec3 toSrgb(const in vec3 c) {
    return mix(c * 12.92, 1.055 * pow(c, vec3(1.0 / 2.4)) - 0.055, step(vec3(0.0031308), c));
}

void main() {
    vec4 color = texture2D(tColor, bounded(gl_FragCoord.xy * uTexSizeInv));
    float a = color.a;
    // the deficiency's matrix on linear RGB, without the alpha (premultiplied colour), premultiplied again after
    vec3 c = a > 0.0 ? color.rgb / a : color.rgb;
    // the extended range: the light above white kept (up to half-float's largest, the target's)
    float top = uExtended ? 65504.0 : 1.0;
    c = toSrgb(clamp(uMatrix * toLinear(clamp(c, 0.0, top)), 0.0, top));
    gl_FragColor = vec4(c * a, a);
}
`;

registerGlslProgram('color-vision', quad_vert, color_vision_frag);

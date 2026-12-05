/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author Alexander Rose <alexander.rose@weirdbyte.de>
 */

// The GLSL program of motion blur (in a WebGPU-only build this module is an empty stub)

import { bounded_uv_glsl, quad_vert, registerGlslProgram, scene_depth_glsl } from '@molstar/graphics/gl/extend/webgl';

const motion_blur_frag = `
precision highp float;
precision highp int;

${bounded_uv_glsl}
${scene_depth_glsl}

// the motion's length at most this part of the view
const float MaxLength = 0.1;

void main() {
    vec2 uv = gl_FragCoord.xy * uTexSizeInv;
    if (uShutter == 0.0) {
        gl_FragColor = texture2D(tColor, bounded(uv));
        return;
    }
    // the pixel in the view's clip space, then where it was in the last frame's
    vec2 size = uBounds.zw - uBounds.xy;
    vec2 ndc = (uv - uBounds.xy) / size * 2.0 - 1.0;
    vec4 world = uInvViewProjection * vec4(ndc, sceneDepthToClipZ(readSceneDepth(tSceneDepth, uv)), 1.0);
    vec4 previous = uPrevViewProjection * vec4(world.xyz / world.w, 1.0);
    vec2 previousUv = uBounds.xy + (previous.xy / previous.w * 0.5 + 0.5) * size;
    vec2 motion = (uv - previousUv) * uShutter;
    float len = length(motion / size);
    if (len > MaxLength) motion *= MaxLength / len;

    vec4 sum = vec4(0.0);
    for (int i = 0; i < 32; ++i) {
        if (i >= uSamples) break;
        float t = float(i) / float(uSamples - 1) - 0.5;
        sum += texture2D(tColor, bounded(uv - motion * t));
    }
    gl_FragColor = sum / float(uSamples);
}
`;

registerGlslProgram('motion-blur', quad_vert, motion_blur_frag);

/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author Alexander Rose <alexander.rose@weirdbyte.de>
 */

// The GLSL program of the depth tint (in a WebGPU-only build this module is an empty stub)

import { bounded_uv_glsl, quad_vert, registerGlslProgram, scene_depth_glsl } from '@molstar/graphics/gl/extend/webgl';

const depth_tint_frag = `
precision highp float;

${bounded_uv_glsl}
${scene_depth_glsl}

void main() {
    vec2 uv = gl_FragCoord.xy * uTexSizeInv;
    vec4 color = texture2D(tColor, bounded(uv));
    float depth = readSceneDepth(tSceneDepth, bounded(uv));
    // the background (the far plane, depth is reversed): untouched
    if (depth == 0.0) {
        gl_FragColor = color;
        return;
    }
    // the pixel's view distance, by the view's clip space
    vec2 ndc = (uv - uBounds.xy) / (uBounds.zw - uBounds.xy) * 2.0 - 1.0;
    vec4 view = uInvProjection * vec4(ndc, sceneDepthToClipZ(depth), 1.0);
    float d = (-view.z / view.w - uNear) / (uFar - uNear);
    float t = smoothstep(uStart, uEnd, d);
    // premultiplied: the grey and the tint at the pixel's coverage, the alpha kept
    float l = dot(color.rgb, vec3(0.2126, 0.7152, 0.0722));
    vec3 rgb = mix(color.rgb, vec3(l), uDesaturation * t);
    gl_FragColor = vec4(mix(rgb, uColor * color.a, uStrength * t), color.a);
}
`;

registerGlslProgram('depth-tint', quad_vert, depth_tint_frag);

/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author Alexander Rose <alexander.rose@weirdbyte.de>
 */

// The GLSL composite of a background drawn at a fraction of the view (in a WebGPU-only build this module is an empty
// stub): the scene over the background, read linearly from its target

import { bounded_uv_glsl, quad_vert, registerGlslProgram } from '@molstar/graphics/gl/extend/webgl';

const composite_frag = `
precision highp float;

${bounded_uv_glsl}

void main() {
    vec2 uv = (gl_FragCoord.xy - uViewport.xy) / uViewport.zw;
    vec4 background = texture2D(tBackground, bounded(mix(uBounds.xy, uBounds.zw, uv)));
    vec4 scene = texture2D(tColor, gl_FragCoord.xy * uSceneTexSizeInv);
    gl_FragColor = scene + background * (1.0 - scene.a);
}
`;

registerGlslProgram('shader-background-composite', quad_vert, composite_frag);

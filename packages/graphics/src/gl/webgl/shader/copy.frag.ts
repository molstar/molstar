/**
 * Copyright (c) 2020-2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author Áron Samuel Kovács <aron.kovacs@mail.muni.cz>
 * @author Alexander Rose <alexander.rose@weirdbyte.de>
 */

import { common } from './chunks/common.glsl.js';

export const copy_frag = `
precision highp float;

${common}

void main() {
    vec2 coords = (gl_FragCoord.xy + uTexOffset) / uTexSize;
    #ifdef dTopDown
        // GL stores rows bottom to top
        coords.y = 1.0 - coords.y;
    #endif
    #ifdef dPackDepth
        gl_FragColor = packDepthToRGBA(texture2D(tColor, coords).r);
    #else
        gl_FragColor = texture2D(tColor, coords);
        #ifdef dUnpremultiply
            // as PixelData.divideByAlpha: a texel without alpha kept, colors lifted above alpha clamped (but in the
            // extended range, where light above 1 is light)
            #ifdef dUnclamped
                if (gl_FragColor.a > 0.0) gl_FragColor.rgb = gl_FragColor.rgb / gl_FragColor.a;
            #else
                if (gl_FragColor.a > 0.0) gl_FragColor.rgb = min(gl_FragColor.rgb / gl_FragColor.a, vec3(1.0));
            #endif
        #endif
    #endif
}
`;

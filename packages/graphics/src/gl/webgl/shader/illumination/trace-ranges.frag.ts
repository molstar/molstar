/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author Alexander Rose <alexander.rose@weirdbyte.de>
 */

import { common } from '../chunks/common.glsl.js';

/** The cells of one level of `TraceRanges`, from the surfaces seen or from the level before */
export const traceRanges_frag = `
precision highp int;
precision highp float;
precision highp sampler2D;

${common}

// the front and the back of no surface
#define Nothing vec2(-1e10, 1e10)

float getViewZ(const in float depth) {
    #if dOrthographic == 1
        return orthographicDepthToViewZ(depth, uNear, uFar);
    #else
        return perspectiveDepthToViewZ(depth, uNear, uFar);
    #endif
}

// view z of the front and of the back of the surface seen at \`uv\`, as thick as the trace takes it to be
vec2 getSurface(const in vec2 uv) {
    #ifdef dPackedDepth
        float depth = unpackRGBAToDepth(texture2D(tDepth, uv));
    #else
        float depth = texture2D(tDepth, uv).r;
    #endif
    if (depth == 0.0 || any(lessThan(uv, uBounds.xy)) || any(greaterThan(uv, uBounds.zw))) return Nothing;
    float front = getViewZ(depth);
    #ifdef dThicknessMode_auto
        float back = getViewZ(unpackRGBAToDepth(texture2D(tThickness, uv)));
        return vec2(front, front - max(uMinThickness, (front - back) * uThicknessFactor * texture2D(tColor, uv).a));
    #else
        return vec2(front, front - uThickness);
    #endif
}

vec4 getSource(const in vec2 cell) {
    return texture2D(tSource, (cell + uSource.xy + 0.5) / uSourceSize);
}

void main() {
    vec2 cell = floor(gl_FragCoord.xy) - uOrigin;
    if (uLevel == 0) {
        gl_FragColor = getSource(cell);
        return;
    }

    vec2 last = uSource.zw - 1.0;
    vec2 range = Nothing;
    vec2 farthest = Nothing;
    for (int y = 0; y < 2; ++y) {
        for (int x = 0; x < 2; ++x) {
            vec2 i = min(cell * 2.0 + vec2(float(x), float(y)), last);
            vec2 surface;
            if (uLevel == 1) {
                surface = getSurface((i + 0.5) / uTexSize);
                if (surface.x != Nothing.x && (farthest.x == Nothing.x || surface.x < farthest.x)) farthest = surface;
            } else {
                surface = getSource(i).xy;
            }
            range = vec2(max(range.x, surface.x), min(range.y, surface.y));
        }
    }
    gl_FragColor = vec4(range, farthest);
}
`;

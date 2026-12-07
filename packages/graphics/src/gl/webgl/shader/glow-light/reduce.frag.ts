/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author Alexander Rose <alexander.rose@weirdbyte.de>
 */

import { common } from '../chunks/common.glsl.js';

/**
 * The glow light's cells: per cell of `uCellSize` pixels (8x8 reads, `uStride` apart), the average emitted light (rgb)
 * and the average of its luma times its view distance as a part of the near to the far plane (alpha): premultiplied,
 * so a linear read of the cells is the light and its distance of the cells read (the distance `a / luma(rgb)`). With
 * `dTransparency` the transparent emitters too (their render alone), at the transparent front depth. With `dPosition`
 * the average of the luma times the uv instead (rg): the light's position in the cells read (`rg / luma(rgb)`)
 */
export const reduce_frag = `
precision highp float;
precision highp int;

${common}

float getDepth(const in vec2 coords) {
    #ifdef depthTextureSupport
        return texture2D(tDepth, coords).r;
    #else
        return unpackRGBAToDepth(texture2D(tDepth, coords));
    #endif
}

// the emitted light \`e\` (its luma \`w\`) at \`uv\` and \`depth\` added to the sums; not on the background
void addLight(const in vec3 e, const in float w, const in vec2 uv, const in float depth, inout vec3 sum, inout float distanceSum, inout vec2 positionSum) {
    // the background (the far plane, depth is reversed)
    if (depth == 0.0) return;
    float z = -depthToViewZ(uIsOrtho, depth, uNear, uFar);
    // at the near plane: a solid interior's cap where the near plane cuts an emitter, no surface of it: no light
    if (z <= uNear * 1.001) return;
    float t = clamp((z - uNear) / (uFar - uNear), 0.0, 1.0);
    sum += e;
    distanceSum += w * t;
    positionSum += w * uv;
}

void main(void) {
    vec2 cell = floor(gl_FragCoord.xy);
    vec3 sum = vec3(0.0);
    float distanceSum = 0.0;
    vec2 positionSum = vec2(0.0);
    for (int y = 0; y < 8; ++y) {
        for (int x = 0; x < 8; ++x) {
            vec2 px = cell * uCellSize - uCellOffset + vec2(float(x), float(y)) * uStride;
            vec2 uv = (px + 0.5 * uStride) * uTexSizeInv;
            // the depths (nearest) at the first pixel's centre: at the filtered read's corner the one read is decided by
            // rounding, which the target's size changes
            vec2 duv = (px + 0.5) * uTexSizeInv;
            // within the view's rectangle (\`uBounds\`): a cell at a stereo seam holds its own view's emitters alone
            if (uv.x < uBounds.x || uv.y < uBounds.y || uv.x > uBounds.z || uv.y > uBounds.w) continue;
            vec3 e = texture2D(tEmissive, uv).rgb;
            float w = dot(e, vec3(0.2126, 0.7152, 0.0722));
            if (w > 0.0) addLight(e, w, uv, getDepth(duv), sum, distanceSum, positionSum);
            #ifdef dTransparency
                vec3 et = texture2D(tEmissiveTransparent, uv).rgb;
                float wt = dot(et, vec3(0.2126, 0.7152, 0.0722));
                if (wt > 0.0) {
                    float dt = unpackRGBAToDepthWithAlpha(texture2D(tDepthTransparent, duv)).x;
                    addLight(et, wt, uv, dt, sum, distanceSum, positionSum);
                }
            #endif
        }
    }
    #ifdef dPosition
        gl_FragColor = vec4(positionSum, 0.0, 0.0) / 64.0;
    #else
        gl_FragColor = vec4(sum, distanceSum) / 64.0;
    #endif
}
`;

/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author Alexander Rose <alexander.rose@weirdbyte.de>
 */

import { common } from '../chunks/common.glsl.js';

/** One pass of the illumination denoiser (`DenoisePass`, `effects.md §4`) */
export const denoise_frag = `
precision highp float;
precision highp int;

${common}

float getViewZ(const in float depth) {
    #if dOrthographic == 1
        return orthographicDepthToViewZ(depth, uNear, uFar);
    #else
        return perspectiveDepthToViewZ(depth, uNear, uFar);
    #endif
}

bool isBackground(const in float depth) {
    return depth == 0.0;
}

bool outsideBounds(const in vec2 p) {
    return p.x < uBounds.x || p.y < uBounds.y || p.x > uBounds.z || p.y > uBounds.w;
}

// what the light of two pixels is told apart by: the share that leaves the scene and a quarter of what other surfaces
// reflect, which is many times brighter beside an emitter
float getTone(const in vec4 light) {
    return light.a + 0.25 * dot(light.rgb, vec3(1.0 / 3.0));
}

void main() {
    vec2 coords = gl_FragCoord.xy / uTexSize;
    vec4 light = texture2D(tLight, coords);
    float depth = texture2D(tDepth, coords).r;
    if (isBackground(depth)) {
        gl_FragColor = light;
        return;
    }

    float viewZ = getViewZ(depth);
    float tone = getTone(light);
    vec3 normal = unpackRGBAToNormal(texture2D(tNormal, coords));
    // the pixel's ray in units of pixels, along the normal
    float facing = dot(normal, vec3(gl_FragCoord.xy - uEye.xy, -uEye.z));

    // the weights (1 2 1) x (1 2 1) / 16
    vec4 sum = 0.25 * light;
    float weightSum = 0.25;
    for (int y = -1; y <= 1; ++y) {
        for (int x = -1; x <= 1; ++x) {
            if (x == 0 && y == 0) continue;

            vec2 offset = vec2(float(x), float(y)) * uStep;
            vec2 tapCoords = (gl_FragCoord.xy + offset) / uTexSize;
            if (outsideBounds(tapCoords)) continue;
            float tapDepth = texture2D(tDepth, tapCoords).r;
            if (isBackground(tapDepth)) continue;
            vec4 tapLight = texture2D(tLight, tapCoords);

            // how far off the plane of the pixel's surface the tap is, in pixels
            #if dOrthographic == 1
                float off = dot(normal.xy, offset) + normal.z * (getViewZ(tapDepth) - viewZ) * uEye.z;
            #else
                float off = (facing + dot(normal.xy, offset)) * getViewZ(tapDepth) / viewZ - facing;
            #endif
            float difference = (getTone(tapLight) - tone) / uTolerance;

            float weight = (x == 0 || y == 0 ? 0.125 : 0.0625) * exp(-off * off - 0.5 * difference * difference);
            sum += weight * tapLight;
            weightSum += weight;
        }
    }
    gl_FragColor = sum / weightSum;
}
`;

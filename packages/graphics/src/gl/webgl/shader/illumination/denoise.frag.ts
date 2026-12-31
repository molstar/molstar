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

// how far off the plane of the pixel's surface a tap is, in pixels: \`offset\` from it, \`facing\` the pixel's ray along
// \`normal\`
float getOff(const in vec3 normal, const in float facing, const in float viewZ, const in vec2 offset, const in float tapDepth) {
    #if dOrthographic == 1
        return dot(normal.xy, offset) + normal.z * (getViewZ(tapDepth) - viewZ) * uEye.z;
    #else
        return (facing + dot(normal.xy, offset)) * getViewZ(tapDepth) / viewZ - facing;
    #endif
}

void main() {
    vec2 coords = gl_FragCoord.xy / uTexSize;
    float depth = texture2D(tDepth, coords).r;
    if (isBackground(depth)) {
        #ifdef dFill
            gl_FragColor = vec4(0.0);
        #else
            gl_FragColor = texture2D(tLight, coords);
        #endif
        return;
    }

    float viewZ = getViewZ(depth);
    vec3 normal = unpackRGBAToNormal(texture2D(tNormal, coords));
    // the pixel's ray in units of pixels, along the normal
    float facing = dot(normal, vec3(gl_FragCoord.xy - uEye.xy, -uEye.z));

    #ifdef dFill
        // no surface, left as it is shaded
        if (normal == vec3(0.0)) {
            gl_FragColor = vec4(0.0, 0.0, 0.0, 1.0);
            return;
        }
        vec2 first = floor(gl_FragCoord.xy * 0.5);
        vec2 lightSize = ceil(uTexSize * 0.5);
        vec4 sum = vec4(0.0);
        float weightSum = 0.0;
        for (int y = -1; y <= 1; ++y) {
            for (int x = -1; x <= 1; ++x) {
                vec2 texel = first + vec2(float(x), float(y));
                vec2 position = texel * 2.0 + 0.5;
                vec2 tapCoords = position / uTexSize;
                if (outsideBounds(tapCoords)) continue;
                float tapDepth = texture2D(tDepth, tapCoords).r;
                if (isBackground(tapDepth)) continue;
                vec2 way = position - gl_FragCoord.xy;
                float off = getOff(normal, facing, viewZ, way, tapDepth);
                // where none is on the pixel's surface, the nearest
                float weight = exp(-0.25 * dot(way, way)) * (exp(-off * off) + 1e-4 / (1.0 + off * off));
                sum += weight * texture2D(tLight, (texel + 0.5) / lightSize);
                weightSum += weight;
            }
        }
        // none around at all: as nothing hides it
        gl_FragColor = weightSum == 0.0 ? vec4(0.0, 0.0, 0.0, 1.0) : sum / weightSum;
    #else
        vec4 light = texture2D(tLight, coords);
        float tone = getTone(light);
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

                float off = getOff(normal, facing, viewZ, offset, tapDepth);
                float difference = (getTone(tapLight) - tone) / uTolerance;

                float weight = (x == 0 || y == 0 ? 0.125 : 0.0625) * exp(-off * off - 0.5 * difference * difference);
                sum += weight * tapLight;
                weightSum += weight;
            }
        }
        gl_FragColor = sum / weightSum;
    #endif
}
`;

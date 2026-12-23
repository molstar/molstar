/**
 * Copyright (c) 2019-2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author Alexander Rose <alexander.rose@weirdbyte.de>
 * @author Áron Samuel Kovács <aron.kovacs@mail.muni.cz>
 * @author Ludovic Autin <ludovic.autin@gmail.com>
 * @author Gianluca Tomasello <giagitom@gmail.com>
 */

import { common } from './chunks/common.glsl.js';

/** the length of the level rectangles' uniforms (`MaxDepthLevels` of the SSAO pass's depth levels) */
export const SsaoMaxDepthLevels = 10;

export const ssao_frag = `
precision highp float;
precision highp int;
precision highp sampler2D;

${common}

float smootherstep(float edge0, float edge1, float x) {
    x = clamp((x - edge0) / (edge1 - edge0), 0.0, 1.0);
    return x * x * x * (x * (x * 6.0 - 15.0) + 10.0);
}

// ordered dither of a 2x2 and a 4x4 block (values k / 4 and k / 16), \`pixel\` in whole pixels
float bayer2(vec2 pixel) {
    pixel = floor(pixel);
    return fract(dot(pixel, vec2(0.5, pixel.y * 0.75)));
}

float bayer4(const in vec2 pixel) {
    return bayer2(0.5 * pixel) * 0.25 + bayer2(pixel);
}

// rotation of the sample kernel at \`pixel\`: the 16 angles of a 4x4 block in ordered dither, so that the blur
// (wider than a block) averages all of them
vec2 getKernelRotation(const in vec2 pixel) {
    float angle = 2.0 * PI * (bayer4(pixel) + 0.5 / 16.0);
    return vec2(cos(angle), sin(angle));
}

// depth is reversed: the background (far plane) at 0
bool isBackground(const in float depth) {
    return depth == 0.0;
}

// inset by half a texel to avoid sampling texels outside the viewport; an image with its frame's context: the frame's
// and its guard band (\`FrameContext.guard\`), a sample past the tile reads the context
vec2 clampToBounds(const in vec2 coords) {
    vec2 halfTexel = 0.5 / uTexSize;
    #ifdef dFrameContext
        return clamp(coords, uReadBounds.xy + halfTexel, uReadBounds.zw - halfTexel);
    #else
        return clamp(coords, uBounds.xy + halfTexel, uBounds.zw - halfTexel);
    #endif
}

#ifdef dFrameContext
    bool isInTile(const in vec2 coords) {
        return all(greaterThanEqual(coords, uBounds.xy)) && all(lessThanEqual(coords, uBounds.zw));
    }

    // the context's uv of the tile's \`coords\`: the frame's, mapped (\`uContextUv\`)
    vec2 frameUv(const in vec2 coords) {
        vec2 uv = (coords - uFrameBounds.xy) / (uFrameBounds.zw - uFrameBounds.xy);
        return uv * uContextUv.xy + uContextUv.zw;
    }
#endif

// \`coords\` at the center of the full-resolution depth texel it falls in, the texel by \`floor\` as WebGPU's
// \`textureLoad\`: a sample clamped half an SSAO texel into the view (\`clampToBounds\`) lies on a texel's edge, where the
// texture unit's rounding picks one by the target's size (a tile's other than the whole frame's: the image's edges
// differ); the texels \`uTexSize\` / scale, the scale \`2 · uSampleShift + 1\`
vec2 depthTexel(const in vec2 coords) {
    vec2 size = uTexSize / (2.0 * uSampleShift + 1.0);
    return (floor(coords * size) + 0.5) / size;
}

float getDepth(const in vec2 uv, const in int transparentFlag) {
    vec2 coords = depthTexel(uv);
    if (transparentFlag == 1){
        #if defined(dIncludeTransparent)
            return unpackRGBAToDepthWithAlpha(texture2D(tDepthTransparent, coords)).x;
        #else
            return 0.0;
        #endif
    } else {
        #ifdef dPackedDepth
            return unpackRGBAToDepth(texture2D(tDepth, coords));
        #else
            return texture2D(tDepth, coords).r;
        #endif
    }
}

#if defined(dIncludeTransparent)
    vec2 getDepthTransparentWithAlpha(const in vec2 coords){
        return unpackRGBAToDepthWithAlpha(texture2D(tDepthTransparent, depthTexel(coords)));
    }
#endif

// a sample past 2 * dLevelTexels (SSAO texels) from the pixel reads the depth's level whose texels are at
// most 1/dLevelTexels of its offset wide (\`DepthLevels\`: level j a texel of 2^j), without rings where the level
// changes; closer to the full depth than a fraction of the screen (0.05 / 0.1) picked them on targets up to about 640
// texels, a little coarser on larger ones
#define dLevelTexels 16.0

float getLevelDepth(const in vec4 v) {
    #ifdef dPackedDepthLevels
        return unpackRGBAToDepth(v);
    #else
        return v.r;
    #endif
}

// the rectangle of \`level\` (1 ..) in \`rects\` (constant indices, as GLSL ES 1.0 has them)
#define LEVEL_RECT(rects, level, out) { out = vec4(0.0); for (int k = 0; k < ${SsaoMaxDepthLevels}; ++k) { if (k == level - 1) out = rects[k]; } }

// texel \`t\` (floored, clamped to the level) of the level at \`rect\` of the atlas \`tex\` of \`size\` texels
vec4 loadLevel(const in sampler2D tex, const in vec4 rect, const in vec2 size, const in vec2 t) {
    vec2 texel = clamp(floor(t), vec2(0.0), rect.zw - 1.0);
    return texture2D(tex, (rect.xy + texel + 0.5) / size);
}

// the level a multi-scale sample at \`coords\` reads (dLevelTexels), 0 the full depth
int getSampleLevel(const in vec2 coords, const in vec2 selfCoords) {
    float d = distance(coords * uTexSize, selfCoords * uTexSize);
    if (d <= 2.0 * dLevelTexels) return 0;
    return int(min(floor(log2(d / dLevelTexels)), float(uLevelCount)));
}

// the frame's cell of \`level\` (1 ..) at \`coords\`: whole texels of 2^level from the frame's first texel (uLevelOffset:
// the target's in the frame), the whole ones of the frame and its band (uLevelBounds), as a whole render has them
vec2 getLevelCell(const in vec2 coords, const in int level) {
    float k = exp2(float(level));
    vec2 cell = floor((coords * uTexSize + uLevelOffset) / k);
    return clamp(cell, ceil(uLevelBounds.xy / k), floor(uLevelBounds.zw / k) - 1.0);
}

// the texel of the frame's \`cell\` of \`level\` in the pyramid (\`DepthLevels\`: its first the cell of the target's first)
vec2 getLevelTexel(const in vec2 cell, const in int level) {
    return cell - floor(uLevelOffset / exp2(float(level)));
}

#ifdef dFrameContext
    // the context's level of the pass's \`level\` (as wide in the frame), clamped to its pyramid
    int getContextLevel(const in int level) {
        // level 0 the full depth, the frame's pixels: the context's finest
        if (level == 0) return 0;
        return int(clamp(float(level + uContextLevelShift), 0.0, float(uContextLevelCount)));
    }

    // whether a sample at \`coords\` of \`level\` reads the context: past the tile, or a level's cell whose center is
    // (the depth it holds)
    bool readsContext(const in vec2 coords, const in int level) {
        if (level == 0) return !isInTile(coords);
        float k = exp2(float(level));
        return !isInTile(((getLevelCell(coords, level) + 0.5) * k - uLevelOffset) / uTexSize);
    }

    float getContextDepth(const in vec2 uv, const in int level) {
        int c = getContextLevel(level);
        if (c > 0) {
            vec4 rect;
            LEVEL_RECT(uContextLevelRects, c, rect);
            return getLevelDepth(loadLevel(tContextLevels, rect, uContextLevelsSize, uv * uContextSize / exp2(float(c))));
        }
        return getLevelDepth(texture2D(tContextDepth, uv));
    }

    #if defined(dIncludeTransparent)
        vec2 getContextDepthTransparentWithAlpha(const in vec2 uv, const in int level) {
            int c = getContextLevel(level);
            if (c > 0) {
                vec4 rect;
                LEVEL_RECT(uContextLevelRects, c, rect);
                return unpackRGBAToDepthWithAlpha(loadLevel(tContextLevelsTransparent, rect, uContextLevelsSize, uv * uContextSize / exp2(float(c))));
            }
            return unpackRGBAToDepthWithAlpha(texture2D(tContextDepthTransparent, uv));
        }
    #endif
#endif

// a sample's opaque depth: the level of its distance (\`getSampleLevel\`, 0 the full depth), its frame's cell; in a tile
// with the frame's context, the context's past the tile
float getSampleDepth(const in vec2 coords, const in vec2 selfCoords) {
    int level = getSampleLevel(coords, selfCoords);
    #ifdef dFrameContext
        if (readsContext(coords, level)) return getContextDepth(frameUv(coords), level);
    #endif
    if (level > 0) {
        vec4 rect;
        LEVEL_RECT(uLevelRects, level, rect);
        return getLevelDepth(loadLevel(tDepthLevels, rect, uLevelsSize, getLevelTexel(getLevelCell(coords, level), level)));
    }
    return getDepth(coords, 0);
}

#if defined(dIncludeTransparent)
    // a sample's transparent depth and alpha, as \`getSampleDepth\`
    vec2 getSampleDepthTransparentWithAlpha(const in vec2 coords, const in vec2 selfCoords) {
        int level = getSampleLevel(coords, selfCoords);
        #ifdef dFrameContext
            if (readsContext(coords, level)) return getContextDepthTransparentWithAlpha(frameUv(coords), level);
        #endif
        if (level > 0) {
            vec4 rect;
            LEVEL_RECT(uLevelRects, level, rect);
            return unpackRGBAToDepthWithAlpha(loadLevel(tDepthLevelsTransparent, rect, uLevelsSize, getLevelTexel(getLevelCell(coords, level), level)));
        }
        return getDepthTransparentWithAlpha(coords);
    }
#endif

// adapted from https://gist.github.com/bgolus/a07ed65602c009d5e2f753826e8078a0
vec3 viewNormalAtPixelPositionAccurate(const in vec2 vpos, const in int transparentFlag) {
    // current pixel's depth
    float c = getDepth(vpos, transparentFlag);

    // get current pixel's view space position
    vec3 viewSpacePos_c = screenSpaceToViewSpace(vec3(vpos, c), uInvProjection);

    // get view space position at 1 pixel offsets in each major direction
    vec3 viewSpacePos_l = screenSpaceToViewSpace(vec3(vpos + vec2(-1.0, 0.0) / uTexSize, getDepth(vpos + vec2(-1.0, 0.0) / uTexSize, transparentFlag)), uInvProjection);
    vec3 viewSpacePos_r = screenSpaceToViewSpace(vec3(vpos + vec2( 1.0, 0.0) / uTexSize, getDepth(vpos + vec2( 1.0, 0.0) / uTexSize, transparentFlag)), uInvProjection);
    vec3 viewSpacePos_d = screenSpaceToViewSpace(vec3(vpos + vec2( 0.0,-1.0) / uTexSize, getDepth(vpos + vec2( 0.0,-1.0) / uTexSize, transparentFlag)), uInvProjection);
    vec3 viewSpacePos_u = screenSpaceToViewSpace(vec3(vpos + vec2( 0.0, 1.0) / uTexSize, getDepth(vpos + vec2( 0.0, 1.0) / uTexSize, transparentFlag)), uInvProjection);

    // get the difference between the current and each offset position
    vec3 l = viewSpacePos_c - viewSpacePos_l;
    vec3 r = viewSpacePos_r - viewSpacePos_c;
    vec3 d = viewSpacePos_c - viewSpacePos_d;
    vec3 u = viewSpacePos_u - viewSpacePos_c;

    // get depth values at 1 & 2 pixels offsets from current along the horizontal axis
    vec4 H = vec4(
        getDepth(vpos + vec2(-1.0, 0.0) / uTexSize, transparentFlag),
        getDepth(vpos + vec2( 1.0, 0.0) / uTexSize, transparentFlag),
        getDepth(vpos + vec2(-2.0, 0.0) / uTexSize, transparentFlag),
        getDepth(vpos + vec2( 2.0, 0.0) / uTexSize, transparentFlag)
    );

    // get depth values at 1 & 2 pixels offsets from current along the vertical axis
    vec4 V = vec4(
        getDepth(vpos + vec2(0.0,-1.0) / uTexSize, transparentFlag),
        getDepth(vpos + vec2(0.0, 1.0) / uTexSize, transparentFlag),
        getDepth(vpos + vec2(0.0,-2.0) / uTexSize, transparentFlag),
        getDepth(vpos + vec2(0.0, 2.0) / uTexSize, transparentFlag)
    );

    // current pixel's depth difference from slope of offset depth samples
    // differs from original article because we're using non-linear depth values
    // see article's comments
    vec2 he = abs((2.0 * H.xy - H.zw) - c);
    vec2 ve = abs((2.0 * V.xy - V.zw) - c);

    // pick horizontal and vertical diff with the smallest depth difference from slopes
    vec3 hDeriv = he.x < he.y ? l : r;
    vec3 vDeriv = ve.x < ve.y ? d : u;

    // get view space normal from the cross product of the best derivatives
    vec3 viewNormal = normalize(cross(hDeriv, vDeriv));

    return viewNormal;
}

float getPixelSize(const in vec2 coords, const in float depth) {
    vec3 viewPos0 = screenSpaceToViewSpace(vec3(coords, depth), uInvProjection);
    vec3 viewPos1 = screenSpaceToViewSpace(vec3(coords + vec2(1.0, 0.0) / uTexSize, depth), uInvProjection);
    return distance(viewPos0, viewPos1);
}

// StarCraft II Ambient Occlusion by [Filion and McNaughton 2008]
void main(void) {
    vec2 invTexSize = 1.0 / uTexSize;
    // at the center of a full-resolution pixel (uSampleShift)
    vec2 selfCoords = (gl_FragCoord.xy + uSampleShift) * invTexSize;
    float selfDepth = getDepth(selfCoords, uTransparencyFlag);
    if (isBackground(selfDepth)) {
        gl_FragColor = vec4(packUnitIntervalToRG(1.0), packUnitIntervalToRG(0.0));
        return;
    }

    vec3 selfViewNormal = viewNormalAtPixelPositionAccurate(selfCoords, uTransparencyFlag);
    vec3 selfViewPos = screenSpaceToViewSpace(vec3(selfCoords, selfDepth), uInvProjection);
    // linear depth for the blur, reversed (the near plane at 1, the far plane and the background at 0): 16-bit fixed
    // point keeps a constant view z precision, unlike the window depth; the near plane as the bytes (255, 255), which
    // no other depth packs to (the blur tests them: \`isNearClipPacked\`)
    float selfLinearDepth = (uFar + selfViewPos.z) / (uFar - uNear);
    vec2 selfPackedDepth = selfLinearDepth >= 1.0 ? vec2(1.0) : packUnitIntervalToRG(clamp(selfLinearDepth, 0.0, 65534.0 / 65536.0));

    // the frame's rotation (uFrameOffset: a tile of an image's offset in it)
    vec3 randomVec = vec3(getKernelRotation(gl_FragCoord.xy + uFrameOffset), 0.0);
    vec3 tangent = normalize(randomVec - selfViewNormal * dot(randomVec, selfViewNormal));
    vec3 bitangent = cross(selfViewNormal, tangent);
    mat3 TBN = mat3(tangent, bitangent, selfViewNormal);

    float occlusion = 0.0;
    #ifdef dMultiScale
        // the levels are radii of a lattice, \`uBaseRadius * 2^(k * uSpacing)\` for any integer k; the \`dLevels\` from
        // the first whose size on screen (CSS pixels) is at least \`uNearThreshold\` run, each faded in and out over an
        // octave at the ends of [\`uNearThreshold\`, \`uFarThreshold\`]: continuous with the distance, at any distance
        float pixelSize = getPixelSize(selfCoords, selfDepth) * uPixelScale;
        float firstLevel = ceil(log2(uNearThreshold * pixelSize / uBaseRadius) / uSpacing);

        for(int l = 0; l < dLevels; l++) {
            float levelRadius = uBaseRadius * exp2((firstLevel + float(l)) * uSpacing);
            float levelPixels = levelRadius / pixelSize;
            float levelWeight = smoothstep(uNearThreshold, 2.0 * uNearThreshold, levelPixels) * (1.0 - smoothstep(0.5 * uFarThreshold, uFarThreshold, levelPixels));
            if (levelWeight <= 0.0) continue;

            float levelOcclusion = 0.0;
            for(int i = 0; i < dNSamples; i++) {
                // get sample position:
                vec3 sampleViewPos = TBN * uSamples[i];
                sampleViewPos = selfViewPos + sampleViewPos * levelRadius;

                // project sample position:
                vec4 offset = vec4(sampleViewPos, 1.0);
                offset = uProjection * offset;
                offset.xyz = (offset.xyz / offset.w) * 0.5 + 0.5;
                offset.xy = clampToBounds(offset.xy);

                // get sample depth:
                float sampleOcc = 0.0;
                #ifdef dIllumination
                    if (uTransparencyFlag == 1) {
                #endif
                        float sampleDepth = getSampleDepth(offset.xy, selfCoords);
                        if (!isBackground(sampleDepth)) {
                            float sampleViewZ = screenSpaceToViewSpace(vec3(offset.xy, sampleDepth), uInvProjection).z;
                            sampleOcc = step(sampleViewPos.z + 0.025, sampleViewZ) * smootherstep(0.0, 1.0, levelRadius / abs(selfViewPos.z - sampleViewZ));
                        }
                #ifdef dIllumination
                    }
                #endif
                #if defined(dIncludeTransparent)
                    vec2 sampleDepthWithAlpha = getSampleDepthTransparentWithAlpha(offset.xy, selfCoords);
                    if (!isBackground(sampleDepthWithAlpha.x))  {
                        float sampleViewZWithAlpha = screenSpaceToViewSpace(vec3(offset.xy, sampleDepthWithAlpha.x), uInvProjection).z;
                        sampleOcc = max(sampleOcc, step(sampleViewPos.z + 0.025, sampleViewZWithAlpha) * smootherstep(0.0, 1.0, levelRadius / abs(selfViewPos.z - sampleViewZWithAlpha)) * sampleDepthWithAlpha.y);
                    }
                #endif

                levelOcclusion += sampleOcc;
            }
            levelOcclusion /= float(dNSamples);
            occlusion = max(occlusion, levelWeight * levelOcclusion);
        }
    #else
        for(int i = 0; i < dNSamples; i++) {
            vec3 sampleViewPos = TBN * uSamples[i];
            sampleViewPos = selfViewPos + sampleViewPos * uRadius;

            vec4 offset = vec4(sampleViewPos, 1.0);
            offset = uProjection * offset;
            offset.xyz = (offset.xyz / offset.w) * 0.5 + 0.5;
            offset.xy = clampToBounds(offset.xy);

            float sampleOcc = 0.0;
            #ifdef dIllumination
                if (uTransparencyFlag == 1) {
            #endif
                    float sampleDepth = getSampleDepth(offset.xy, selfCoords);
                    if (!isBackground(sampleDepth)) {
                        float sampleViewZ = screenSpaceToViewSpace(vec3(offset.xy, sampleDepth), uInvProjection).z;
                        sampleOcc = step(sampleViewPos.z + 0.025, sampleViewZ) * smootherstep(0.0, 1.0, uRadius / abs(selfViewPos.z - sampleViewZ));
                    }
            #ifdef dIllumination
                }
            #endif
            #if defined(dIncludeTransparent)
                vec2 sampleDepthWithAlpha = getSampleDepthTransparentWithAlpha(offset.xy, selfCoords);
                if (!isBackground(sampleDepthWithAlpha.x)) {
                    float sampleViewZWithAlpha = screenSpaceToViewSpace(vec3(offset.xy, sampleDepthWithAlpha.x), uInvProjection).z;
                    sampleOcc = max(sampleOcc, step(sampleViewPos.z + 0.025, sampleViewZWithAlpha) * smootherstep(0.0, 1.0, uRadius / abs(selfViewPos.z - sampleViewZWithAlpha)) * sampleDepthWithAlpha.y);
                }
            #endif

            occlusion += sampleOcc;
        }

        occlusion /= float(dNSamples);
    #endif
    occlusion = 1.0 - (uBias * occlusion);

    vec2 packedOcclusion = packUnitIntervalToRG(clamp(occlusion, 0.01, 1.0));

    gl_FragColor = vec4(packedOcclusion, selfPackedDepth);
}
`;

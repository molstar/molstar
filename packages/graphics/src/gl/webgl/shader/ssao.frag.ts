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

// the full depth's size in pixels and a pixel's and an SSAO texel's size in uv, set once a fragment (\`main\`): a
// sample's texel centre without a division
vec2 depthSize;
vec2 invDepthSize;
vec2 invTexSize;
// from which window depth a pixel is what the near plane clips
float nearClipDepth;

// \`coords\` at the center of the full-resolution depth texel it falls in, the texel by \`floor\` as WebGPU's
// \`textureLoad\`: a sample clamped half an SSAO texel into the view (\`clampToBounds\`) lies on a texel's edge, where the
// texture unit's rounding picks one by the target's size (a tile's other than the whole frame's: the image's edges
// differ); the texels \`uTexSize\` / scale, the scale \`2 · uSampleShift + 1\`
vec2 depthTexel(const in vec2 coords) {
    return (floor(coords * depthSize) + 0.5) * invDepthSize;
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

    // the tile's uv of the centre of the context's texel that \`getContextDepth\` reads at the context's \`uv\`
    vec2 getContextReadCoords(const in vec2 uv, const in int level) {
        float k = exp2(float(getContextLevel(level)));
        vec2 center = (floor(uv * uContextSize / k) + 0.5) * k / uContextSize;
        vec2 frame = (center - uContextUv.zw) / uContextUv.xy;
        return frame * (uFrameBounds.zw - uFrameBounds.xy) + uFrameBounds.xy;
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

// a sample's opaque depth (z): of the level of its distance (\`getSampleLevel\`, 0 the full depth), its frame's cell; in a
// tile with the frame's context, the context's past the tile. With the uv of the centre of the texel read (xy): the
// full depth's pixel, the level's cell (it holds the pixel at its centre) or the context's texel
vec3 readSampleDepth(const in vec2 coords, const in int level) {
    #ifdef dFrameContext
        if (readsContext(coords, level)) {
            vec2 uv = frameUv(coords);
            return vec3(getContextReadCoords(uv, level), getContextDepth(uv, level));
        }
    #endif
    if (level > 0) {
        vec4 rect;
        LEVEL_RECT(uLevelRects, level, rect);
        vec2 cell = getLevelCell(coords, level);
        float depth = getLevelDepth(loadLevel(tDepthLevels, rect, uLevelsSize, getLevelTexel(cell, level)));
        return vec3(((cell + 0.5) * exp2(float(level)) - uLevelOffset) * invTexSize, depth);
    }
    return vec3(depthTexel(coords), getDepth(coords, 0));
}

#if defined(dIncludeTransparent)
    // a sample's transparent depth and alpha (zw) and where it is read (xy), as \`readSampleDepth\`
    vec4 readSampleDepthTransparentWithAlpha(const in vec2 coords, const in int level) {
        #ifdef dFrameContext
            if (readsContext(coords, level)) {
                vec2 uv = frameUv(coords);
                return vec4(getContextReadCoords(uv, level), getContextDepthTransparentWithAlpha(uv, level));
            }
        #endif
        if (level > 0) {
            vec4 rect;
            LEVEL_RECT(uLevelRects, level, rect);
            vec2 cell = getLevelCell(coords, level);
            vec4 texel = loadLevel(tDepthLevelsTransparent, rect, uLevelsSize, getLevelTexel(cell, level));
            vec2 center = ((cell + 0.5) * exp2(float(level)) - uLevelOffset) * invTexSize;
            return vec4(center, unpackRGBAToDepthWithAlpha(texel));
        }
        return vec4(depthTexel(coords), getDepthTransparentWithAlpha(coords));
    }
#endif

// adapted from https://gist.github.com/bgolus/a07ed65602c009d5e2f753826e8078a0
vec3 viewNormalAtPixelPositionAccurate(const in vec2 vpos, const in int transparentFlag) {
    // the neighbours are pixels of the full depth (\`invDepthSize\`), not texels of the pass: at half its resolution a
    // texel away is two pixels, the one between skipped
    // current pixel's depth
    float c = getDepth(vpos, transparentFlag);

    // get current pixel's view space position
    vec3 viewSpacePos_c = screenSpaceToViewSpace(vec3(vpos, c), uInvProjection);

    // get depth values at 1 & 2 pixels offsets from current along the horizontal axis
    vec4 H = vec4(
        getDepth(vpos + vec2(-1.0, 0.0) * invDepthSize, transparentFlag),
        getDepth(vpos + vec2( 1.0, 0.0) * invDepthSize, transparentFlag),
        getDepth(vpos + vec2(-2.0, 0.0) * invDepthSize, transparentFlag),
        getDepth(vpos + vec2( 2.0, 0.0) * invDepthSize, transparentFlag)
    );

    // get depth values at 1 & 2 pixels offsets from current along the vertical axis
    vec4 V = vec4(
        getDepth(vpos + vec2(0.0,-1.0) * invDepthSize, transparentFlag),
        getDepth(vpos + vec2(0.0, 1.0) * invDepthSize, transparentFlag),
        getDepth(vpos + vec2(0.0,-2.0) * invDepthSize, transparentFlag),
        getDepth(vpos + vec2(0.0, 2.0) * invDepthSize, transparentFlag)
    );

    // get view space position at 1 pixel offsets in each major direction
    vec3 viewSpacePos_l = screenSpaceToViewSpace(vec3(vpos + vec2(-1.0, 0.0) * invDepthSize, H.x), uInvProjection);
    vec3 viewSpacePos_r = screenSpaceToViewSpace(vec3(vpos + vec2( 1.0, 0.0) * invDepthSize, H.y), uInvProjection);
    vec3 viewSpacePos_d = screenSpaceToViewSpace(vec3(vpos + vec2( 0.0,-1.0) * invDepthSize, V.x), uInvProjection);
    vec3 viewSpacePos_u = screenSpaceToViewSpace(vec3(vpos + vec2( 0.0, 1.0) * invDepthSize, V.y), uInvProjection);

    // get the difference between the current and each offset position
    vec3 l = viewSpacePos_c - viewSpacePos_l;
    vec3 r = viewSpacePos_r - viewSpacePos_c;
    vec3 d = viewSpacePos_c - viewSpacePos_d;
    vec3 u = viewSpacePos_u - viewSpacePos_c;

    // current pixel's depth difference from slope of offset depth samples
    // differs from original article because we're using non-linear depth values
    // see article's comments
    // a side whose neighbour is no surface (the background, or what the near plane clips: its depth the plane's) is the
    // last choice, of two such the same one: their difference is not a slope, and which is the smaller changes with
    // the far plane (the background's depth is 0 whatever it is)
    vec2 hNone = max(vec2(equal(H.xy, vec2(0.0))), step(vec2(nearClipDepth), H.xy));
    vec2 vNone = max(vec2(equal(V.xy, vec2(0.0))), step(vec2(nearClipDepth), V.xy));
    // (one two pixels away that is no surface: not extrapolated from, the pixel's own depth in its place)
    vec2 hFar = mix(H.zw, vec2(c), max(vec2(equal(H.zw, vec2(0.0))), step(vec2(nearClipDepth), H.zw)));
    vec2 vFar = mix(V.zw, vec2(c), max(vec2(equal(V.zw, vec2(0.0))), step(vec2(nearClipDepth), V.zw)));
    vec2 he = mix(abs((2.0 * H.xy - hFar) - c), vec2(4.0), hNone);
    vec2 ve = mix(abs((2.0 * V.xy - vFar) - c), vec2(4.0), vNone);

    // pick horizontal and vertical diff with the smallest depth difference from slopes
    vec3 hDeriv = he.x < he.y ? l : r;
    vec3 vDeriv = ve.x < ve.y ? d : u;

    // get view space normal from the cross product of the best derivatives
    vec3 viewNormal = normalize(cross(hDeriv, vDeriv));

    return viewNormal;
}


// the view z of the surface read for a sample as it would be at the sample (x), and as read (y): the depth is read at
// its texel's centre, up to half a texel off the sample, where a surface of the pixel's slope (\`planeGradient\`: its
// tangent plane's z by x and y) is nearer or farther by that slope. Without it a flat surface occludes itself once a
// pixel is about 1 Å. A level's texel is read up to half of it off the sample, many pixels and as likely another
// surface: \`levelGradient\`, the plane at most 45° (steeper, the occlusion follows where the level's cells lie: a
// tile's edge, an image's size)
vec2 surfaceZAtSample(const in vec2 readCoords, const in float depth, const in vec3 sampleViewPos, const in vec2 planeGradient) {
    vec3 p = screenSpaceToViewSpace(vec3(readCoords, depth), uInvProjection);
    return vec2(p.z - dot(planeGradient, p.xy - sampleViewPos.xy), p.z);
}

float getPixelSize(const in vec2 coords, const in float depth) {
    vec3 viewPos0 = screenSpaceToViewSpace(vec3(coords, depth), uInvProjection);
    vec3 viewPos1 = screenSpaceToViewSpace(vec3(coords + vec2(1.0, 0.0) / uTexSize, depth), uInvProjection);
    return distance(viewPos0, viewPos1);
}

// StarCraft II Ambient Occlusion by [Filion and McNaughton 2008]
void main(void) {
    invTexSize = 1.0 / uTexSize;
    depthSize = uTexSize / (2.0 * uSampleShift + 1.0);
    invDepthSize = 1.0 / depthSize;
    nearClipDepth = getSsaoNearClipDepth(uProjection, uNear, uFar);
    // at the center of a full-resolution pixel (uSampleShift)
    vec2 selfCoords = (gl_FragCoord.xy + uSampleShift) * invTexSize;
    float selfDepth = getDepth(selfCoords, uTransparencyFlag);
    if (isBackground(selfDepth)) {
        gl_FragColor = vec4(1.0, SsaoBackgroundDepth);
        return;
    }

    vec3 selfViewNormal = viewNormalAtPixelPositionAccurate(selfCoords, uTransparencyFlag);
    vec3 selfViewPos = screenSpaceToViewSpace(vec3(selfCoords, selfDepth), uInvProjection);
    // the view z for the blur and the upsampling, linear in 24 bits (\`packSsaoViewZ\`): a constant view z precision,
    // unlike the window depth
    vec3 selfPackedDepth = packSsaoViewZ(selfViewPos.z, uNear, uFar, selfDepth >= nearClipDepth);

    // the frame's rotation (uFrameOffset: a tile of an image's offset in it)
    vec3 randomVec = vec3(getKernelRotation(gl_FragCoord.xy + uFrameOffset), 0.0);
    // a normal along the kernel's direction (both in the screen plane) leaves no tangent: the one across them
    vec3 across = randomVec - selfViewNormal * dot(randomVec, selfViewNormal);
    vec3 tangent = normalize(dot(across, across) < 1e-8 ? cross(selfViewNormal, vec3(0.0, 0.0, 1.0)) : across);
    vec3 bitangent = cross(selfViewNormal, tangent);
    mat3 TBN = mat3(tangent, bitangent, selfViewNormal);

    // the tangent plane's z by x and y, at most 8 (83°): past it a pixel's normal is not its surface's
    vec2 gradient = -selfViewNormal.xy / max(selfViewNormal.z, 1e-6);
    float steepness = max(length(gradient), 1e-6);
    vec2 pixelGradient = gradient * min(1.0, 8.0 / steepness);
    vec2 levelGradient = gradient * min(1.0, 1.0 / steepness);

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
                int sampleLevel = getSampleLevel(offset.xy, selfCoords);
                vec2 planeGradient = sampleLevel > 0 ? levelGradient : pixelGradient;

                // get sample depth:
                float sampleOcc = 0.0;
                #ifdef dIllumination
                    if (uTransparencyFlag == 1) {
                #endif
                        vec3 read = readSampleDepth(offset.xy, sampleLevel);
                        float sampleDepth = read.z;
                        if (!isBackground(sampleDepth)) {
                            vec2 z = surfaceZAtSample(read.xy, sampleDepth, sampleViewPos, planeGradient);
                            sampleOcc = step(sampleViewPos.z + uSampleBias, z.x) * smootherstep(0.0, 1.0, levelRadius / abs(selfViewPos.z - z.y));
                        }
                #ifdef dIllumination
                    }
                #endif
                #if defined(dIncludeTransparent)
                    vec4 readTransparent = readSampleDepthTransparentWithAlpha(offset.xy, sampleLevel);
                    vec2 sampleDepthWithAlpha = readTransparent.zw;
                    if (!isBackground(sampleDepthWithAlpha.x))  {
                        vec2 za = surfaceZAtSample(readTransparent.xy, sampleDepthWithAlpha.x, sampleViewPos, planeGradient);
                        sampleOcc = max(sampleOcc, step(sampleViewPos.z + uSampleBias, za.x) * smootherstep(0.0, 1.0, levelRadius / abs(selfViewPos.z - za.y)) * sampleDepthWithAlpha.y);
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
            int sampleLevel = getSampleLevel(offset.xy, selfCoords);
            vec2 planeGradient = sampleLevel > 0 ? levelGradient : pixelGradient;

            float sampleOcc = 0.0;
            #ifdef dIllumination
                if (uTransparencyFlag == 1) {
            #endif
                    vec3 read = readSampleDepth(offset.xy, sampleLevel);
                    float sampleDepth = read.z;
                    if (!isBackground(sampleDepth)) {
                        vec2 z = surfaceZAtSample(read.xy, sampleDepth, sampleViewPos, planeGradient);
                        sampleOcc = step(sampleViewPos.z + uSampleBias, z.x) * smootherstep(0.0, 1.0, uRadius / abs(selfViewPos.z - z.y));
                    }
            #ifdef dIllumination
                }
            #endif
            #if defined(dIncludeTransparent)
                vec4 readTransparent = readSampleDepthTransparentWithAlpha(offset.xy, sampleLevel);
                vec2 sampleDepthWithAlpha = readTransparent.zw;
                if (!isBackground(sampleDepthWithAlpha.x)) {
                    vec2 za = surfaceZAtSample(readTransparent.xy, sampleDepthWithAlpha.x, sampleViewPos, planeGradient);
                    sampleOcc = max(sampleOcc, step(sampleViewPos.z + uSampleBias, za.x) * smootherstep(0.0, 1.0, uRadius / abs(selfViewPos.z - za.y)) * sampleDepthWithAlpha.y);
                }
            #endif

            occlusion += sampleOcc;
        }

        occlusion /= float(dNSamples);
    #endif
    occlusion = 1.0 - (uBias * occlusion);

    gl_FragColor = vec4(clamp(occlusion, 0.01, 1.0), selfPackedDepth);
}
`;

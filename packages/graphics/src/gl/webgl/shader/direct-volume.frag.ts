/**
 * Copyright (c) 2017-2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author Alexander Rose <alexander.rose@weirdbyte.de>
 * @author Michael Krone <michael.krone@uni-tuebingen.de>
 * @author Tadej Satler <tadej.satler@gmail.com>
 */

import { common } from './chunks/common.glsl.js';
import { light_frag_params } from './chunks/light-frag-params.glsl.js';
import { common_clip } from './chunks/common-clip.glsl.js';
import { read_from_texture } from './chunks/read-from-texture.glsl.js';
import { texture3d_from_1d_trilinear } from './chunks/texture3d-from-1d-trilinear.glsl.js';
import { texture3d_from_2d_nearest } from './chunks/texture3d-from-2d-nearest.glsl.js';
import { texture3d_from_2d_linear } from './chunks/texture3d-from-2d-linear.glsl.js';
import { apply_light_color } from './chunks/apply-light-color.glsl.js';
import { apply_marker_color } from './chunks/apply-marker-color.glsl.js';
import { apply_fog } from './chunks/apply-fog.glsl.js';
import { wboit_write } from './chunks/wboit-write.glsl.js';
import { apply_marking } from './chunks/apply-marking.glsl.js';

export const directVolume_frag = `
precision highp float;
precision highp int;

#ifdef dLevels
    // every texture by its one level, not by derivatives: Direct3D's compiler takes such reads out of their branches and
    // makes all of them
    #define texture(tex, coords) textureLod(tex, coords, 0.0)
#endif

${common}
${light_frag_params}

// per-group clip flags come from a varying, which direct volumes don't have
#undef dClipping
${common_clip}

${read_from_texture}
${texture3d_from_1d_trilinear}
${texture3d_from_2d_nearest}
${texture3d_from_2d_linear}

varying vec3 vModelPosition;
varying float vInstance;
varying vec4 vBoundingSphere;
varying mat4 vTransform;
varying mat3 vNormalMatrix;

#if defined(dGridTexType_2d)
    vec4 textureVal(vec3 pos) {
        return texture3dFrom2dLinear(tGridTex, pos + (vec3(0.5, 0.5, 0.0) / uGridDim), uGridDim, uGridTexDim.xy);
    }
    vec4 textureGroup(vec3 pos) {
        return texture3dFrom2dNearest(tGridTex, pos + (vec3(0.5, 0.5, 0.0) / uGridDim), uGridDim, uGridTexDim.xy);
    }
#elif defined(dGridTexType_3d)
    // the value in alpha: volumes' grids hold the values only, the Gaussian density's packed groups in rgb too
    vec4 textureVal(vec3 pos) {
        #ifdef dPackedGroup
            return texture(tGridTex, pos + (vec3(0.5) / uGridDim));
        #else
            return vec4(0.0, 0.0, 0.0, texture(tGridTex, pos + (vec3(0.5) / uGridDim)).r);
        #endif
    }
    vec4 textureGroup(vec3 pos) {
        return texelFetch(tGridTex, ivec3(pos * uGridDim), 0);
    }
#endif

float calcDepth(const in vec3 pos) {
    vec2 clipZW = pos.z * uProjection[2].zw + uProjection[3].zw;
    return clipZToDepth(clipZW.x / clipZW.y);
}

float transferFunction(float value) {
    return texture2D(tTransferTex, vec2(value, 0.0)).r;
}

#ifdef dPreIntegration
    // the opacity per cell between the values of two samples, the table's entries at its texels' centers
    float transferSegment(float front, float back) {
        return texture2D(tPreIntegratedTex, (vec2(front, back) * 255.0 + 0.5) / 256.0).r;
    }
#endif

float getDepth(const in vec2 coords) {
    #ifdef depthTextureSupport
        return texture2D(tDepth, coords).r;
    #else
        return unpackRGBAToDepth(texture2D(tDepth, coords));
    #endif
}

const float gradOffset = 0.5;

/**
 * The offset of a pixel's samples in [0, 1) steps, against the banding of samples at the same depths: interleaved
 * gradient noise (Jimenez 2014) in the frame's pixels (\`uFrameRect\`: a tile of an image draws the whole frame's noise),
 * varied by the sub-pixel offset of multi-sampling (\`uViewOffset\`, 0 otherwise) so that multi-sampling averages the
 * noise out
 */
float rayJitter(const in vec2 fragCoord) {
    vec2 coord = fragCoord + uFrameRect.xy;
    float noise = fract(52.9829189 * fract(dot(coord, vec2(0.06711056, 0.00583715))));
    return fract(noise + fract(sin(dot(uViewOffset, vec2(12.9898, 78.233))) * 43758.5453));
}

// the edge of a brick in cells, \`BrickSize\` of the direct-volume geometry
const float BrickSize = 8.0;

vec3 v3m4(vec3 p, mat4 m) {
    return (m * vec4(p, 1.0)).xyz;
}

float preFogAlphaBlended = 0.0;

// the surface of the marking, pick and depth variants: where the opacity of the samples the pass looks at (all, but
// for marking: unmarked ones in its depth pass, marked ones in its mask pass) first reaches \`uSurfaceOpacity\` (the
// \`surfaceOpacity\` param, low so that it is where the volume looks solid)
float surfaceDepth = -1.0;
float surfaceMarker = 0.0;
float surfaceGroup = 0.0;

/** 1 / v, with components close to 0 as a large positive number (a ray parallel to a slab) */
vec3 safeInverse(const in vec3 v) {
    return vec3(
        abs(v.x) > 1e-8 ? 1.0 / v.x : 1e8,
        abs(v.y) > 1e-8 ? 1.0 / v.y : 1e8,
        abs(v.z) > 1e-8 ? 1.0 / v.z : 1e8
    );
}

#if defined(dRenderMode_maximum) || defined(dRenderMode_attenuated) || defined(dRenderMode_additive)
    #define dProjection
#endif
// drawn by coarser levels where a pixel covers more than a cell (\`direct-volume-levels.ts\`): a program of its own, so
// that those without are neither slower nor longer to compile
#ifdef dLevels
    // the samples of a ray through the box at least: one of as many cells as a pixel covers would miss a thin one
    const float MinSamples = 4.0;

    // the opacity per cell, the value, the lit opacity and the slope at \`pos\` in unit grid coordinates, of a level from
    // 1 (two cells across) on
    vec4 levelVal(const in vec3 pos, const in float level) {
        return textureLod(tLevelsTex, pos + (vec3(0.5) / uGridDim), level - 1.0);
    }

    #if defined(dColorType_direct) && defined(dUsePalette)
        // the colors there by how opaque what they are of is
        vec3 levelColors(const in vec3 pos, const in float level) {
            return textureLod(tLevelColorsTex, pos + (vec3(0.5) / uGridDim), level - 1.0).rgb;
        }
    #endif

    // the cells a pixel covers at a depth (times the tolerance): one up to 1.5 (\`BlendFrom\`), two at 2
    float cellsPerPixel(const in float viewZ) {
        float size = 2.0 / (uProjection[1][1] * uViewport.w) * mix(abs(viewZ), 1.0, uIsOrtho);
        float cells = size * uLevelScale / uModelScale;
        return min(cells, 2.0 * cells - 2.0);
    }
#endif
vec4 raymarch(vec3 startLoc, vec3 step, vec3 rayDir) {
    mat4 cartnToUnit = uCartnToUnit * inverse4(vTransform);
    #if defined(dClipVariant_pixel) && defined(dClipObjects)
        mat4 modelTransform = uModel * vTransform * uTransform;
    #endif
    mat4 modelViewTransform = uModelView * vTransform * uTransform;

    vec3 scaleVol = vec3(1.0) / uGridDim;
    vec4 cell;
    float value = 0.0;
    // the value of the previous sample (\`preIntegration\`), -1 where there is none to integrate from
    float prevValue = -1.0;
    vec4 src = vec4(0.0);
    vec4 dst = vec4(0.0);
    float fragmentDepth;
    #if defined(dRenderMode_maximum) || defined(dRenderMode_attenuated)
        // the brightest sample so far (\`renderMode\`), -1 before one
        float maxValue = -1.0;
    #endif
    #if defined(dRenderMode_attenuated)
        float attSum = 0.0;
    #endif
    #if defined(dRenderMode_additive)
        float addSum = 0.0;
    #endif

    vec3 posMin = vec3(0.0);
    vec3 posMax = vec3(1.0) - vec3(1.0) / uGridDim;

    // the samples of the ray, in unit grid coordinates and in view space, are affine in the step \`t\`
    vec3 unitStart = v3m4(startLoc / uModelScale, cartnToUnit);
    vec3 unitStep = (cartnToUnit * vec4(step / uModelScale, 0.0)).xyz;
    vec3 viewStart = (modelViewTransform * vec4(unitStart * uGridDim, 1.0)).xyz;
    vec3 viewStep = (modelViewTransform * vec4(unitStep * uGridDim, 0.0)).xyz;

    // the steps inside the grid's box (slab test)
    vec3 invStep = safeInverse(unitStep);
    vec3 t0 = (posMin - unitStart) * invStep;
    vec3 t1 = (posMax - unitStart) * invStep;
    vec3 slabNear = min(t0, t1);
    vec3 slabFar = max(t0, t1);
    float enterT = max(max(slabNear.x, slabNear.y), slabNear.z);
    float endT = min(min(slabFar.x, slabFar.y), slabFar.z);

    float boxEndT = endT;

    // before the far plane
    float stepLength = length(step);
    endT = min(endT, (uFar - uNear) / stepLength);

    // before the opaque depth (depth is reversed: a sample is behind it where its view z is smaller), at the fragment's
    // position over the drawing buffer size (at a reduced scale the frame's grid, \`VolumePass\`): a texel's center
    // falls on a pixel's edge there (its \`1 / scale\` pixels even), so read inside the pixel past it, as the composite
    // takes it (an eighth of a texel on: a division's rounding moves no pixel, at any scale down to a quarter)
    float opaqueViewZ = depthToViewZ(uIsOrtho, getDepth((gl_FragCoord.xy + 0.125) / uDrawingBufferSize), uNear, uFar);
    if (viewStep.z < 0.0) {
        endT = min(endT, (opaqueViewZ - viewStart.z) / viewStep.z);
    } else if (viewStart.z < opaqueViewZ) {
        return dst;
    }

    #if defined(dRenderVariant_marking) || defined(dRenderVariant_pick) || defined(dRenderVariant_depth)
        // the same phase for neighboring rays: a coherent surface, its edges not frayed by noise
        float jitter = 0.5;
    #else
        float jitter = rayJitter(gl_FragCoord.xy);
    #endif
    // what a sample stands for: a step, or as many as a pixel covers cells there (fewer in a thin box), of the level
    // \`log2\` of those cells
    #ifdef dLevels
        float level = 0.0;
        vec4 coarse = vec4(0.0);
        float maxCells = exp2(uLevelCount);
        float maxStep = max((boxEndT - enterT) / MinSamples, 1.0);
        float cells = clamp(cellsPerPixel(viewStart.z + max(enterT, 0.0) * viewStep.z), 1.0, maxCells);
        float s = min(cells, maxStep);
        float gridOpacity = 0.0;
        float sampleOpacity = 0.0;
    #else
        const float s = 1.0;
        const float cells = 1.0;
    #endif
    float t = (max(0.0, ceil(enterT / s - jitter)) + jitter) * s;
    float jumpSteps = uJumpLength / stepLength;

    vec3 unitPos;
    float nextT;
    float currentBrick = -1.0;
    // 1 what the transfer function shows, a half what its neighbors reach into (\`getBrickVisibility\`)
    float brickVisibility = 1.0;
    float visibleFrom = 0.75;

    vec4 material;
    vec4 overpaint;
    float metalness = uMetalness;
    float roughness = uRoughness;
    float emissive = uEmissive;

    vec3 gradient = vec3(1.0);
    vec3 dx = vec3(gradOffset * scaleVol.x, 0.0, 0.0);
    vec3 dy = vec3(0.0, gradOffset * scaleVol.y, 0.0);
    vec3 dz = vec3(0.0, 0.0, gradOffset * scaleVol.z);

    #if defined(dRenderVariant_marking) || defined(dRenderVariant_pick) || defined(dRenderVariant_depth)
        float surfaceOpacity = 0.0;
    #endif

    for (int i = 0; i < uMaxSteps; ++i) {
        if (t > endT) break;

        unitPos = unitStart + t * unitStep;

        #ifdef dLevels
            cells = clamp(cellsPerPixel(viewStart.z + t * viewStep.z), 1.0, maxCells);
            level = log2(cells);
            s = min(cells, maxStep);
            // a cell of the first two levels reaches into the next brick, of those after past it
            visibleFrom = level > 2.0 ? -1.0 : level > 0.0 ? 0.25 : 0.75;
        #endif

        // the rest of a brick the transfer function makes transparent is skipped
        if (uBrickDim.x > 0.0) {
            vec3 brick = floor(unitPos * uGridDim / BrickSize);
            float brickIndex = brick.x + uBrickDim.x * (brick.y + uBrickDim.y * brick.z);
            if (brickIndex != currentBrick) {
                currentBrick = brickIndex;
                brickVisibility = readFromTexture(tBrickTex, brickIndex, uBrickTexDim).r;
            }
            if (brickVisibility < visibleFrom) {
                // the first step past the brick's exit face (a step on the face is tested again)
                vec3 exitFace = vec3(
                    invStep.x > 0.0 ? brick.x + 1.0 : brick.x,
                    invStep.y > 0.0 ? brick.y + 1.0 : brick.y,
                    invStep.z > 0.0 ? brick.z + 1.0 : brick.z
                ) * BrickSize / uGridDim;
                vec3 exits = (exitFace - unitStart) * invStep;
                t = max(t + s, (ceil(min(min(exits.x, exits.y), exits.z) / s - jitter - 1e-3) + jitter) * s);
                prevValue = -1.0;
                continue;
            }
        }

        #ifdef dLevels
            if (level > 0.0) coarse = levelVal(unitPos, max(level, 1.0));
            cell = level < 1.0 ? textureVal(unitPos) : vec4(0.0, 0.0, 0.0, coarse.g);
        #else
            cell = textureVal(unitPos);
        #endif
        value = cell.a; // current voxel value

        if (uJumpLength > 0.0 && cells <= 1.0 && value < 0.01) {
            nextT = t + jumpSteps;
            if (textureVal(unitStart + nextT * unitStep).a < 0.01) {
                t = nextT;
                prevValue = -1.0;
                continue;
            }
        }

        #if defined(dProjection)
            #if defined(dClipVariant_pixel) && defined(dClipObjects)
                // a clipped sample adds nothing to the projection: tested before it counts
                vec3 modelPosition = v3m4(unitPos * uGridDim, modelTransform);
                if (clipTest(modelPosition)) {
                    t += s;
                    continue;
                }
            #endif
            #if defined(dRenderVariant_marking) || defined(dRenderVariant_pick) || defined(dRenderVariant_depth)
                // the surface of the marking, pick and depth variants: the first sample from the window's start on
                if (value < uMaximumStart) {
                    t += s;
                    continue;
                }
                material.a = 1.0;
            #elif defined(dRenderMode_maximum)
                // the brightest sample from the window's start on, as bright as the transfer function makes its value
                if (value < uMaximumStart || value <= maxValue) {
                    t += s;
                    continue;
                }
                maxValue = value;
                material.a = transferFunction(value);
            #elif defined(dRenderMode_attenuated)
                // the sample brightest by the transfer function, each dimmed by the transfer function's opacity summed in
                // front of it (per cell, the first cell free) and the \`attenuation\`; past a dimming no sample can
                // beat, the ray ends
                float ta = transferFunction(value);
                attSum += ta * uTransferScale;
                float scale = exp(-uAttenuation * max(attSum - 1.0, 0.0));
                if (maxValue >= scale) break;
                if (ta * scale <= maxValue) {
                    t += s;
                    continue;
                }
                maxValue = ta * scale;
                material.a = maxValue;
            #elif defined(dRenderMode_additive)
                // the transfer function's opacities summed per cell, as brightness by the \`attenuation\` as gain; an
                // empty sample adds nothing and is not drawn, so the color, depth and fog are those of a dense one
                float ta = transferFunction(value);
                #ifdef dLevels
                    gridOpacity = ta;
                    // the grid's part of it less the closer to the first level
                    if (level > 0.0) ta = mix(ta, coarse.r, min(level, 1.0));
                    sampleOpacity = ta;
                #endif
                if (ta <= 0.0) {
                    t += s;
                    continue;
                }
                addSum += ta * uTransferScale * s;
                material.a = 1.0 - exp(-uAttenuation * addSum);
            #endif
        #else
        // transparent samples add nothing (markers don't lift them either)
        #ifdef dPreIntegration
            // from the previous sample's value (none after skipped steps)
            material.a = prevValue < 0.0 ? transferFunction(value) : transferSegment(prevValue, value);
            prevValue = value;
        #else
            material.a = transferFunction(value);
        #endif
        #ifdef dLevels
            // faint samples are not lit
            float litOpacity = material.a >= 0.01 ? material.a : 0.0;
            gridOpacity = material.a;
            if (level > 0.0) {
                // the grid's part of it less the closer to the first level
                litOpacity = mix(litOpacity, coarse.b, min(level, 1.0));
                material.a = mix(material.a, coarse.r, min(level, 1.0));
            }
            sampleOpacity = material.a;
        #endif
        if (material.a <= 0.0) {
            t += s;
            continue;
        }
        #endif

        #if defined(dClipVariant_pixel) && defined(dClipObjects) && !defined(dProjection)
            vec3 modelPosition = v3m4(unitPos * uGridDim, modelTransform);
            // the ghost pass (\`uClipGhost\`) keeps what the clip objects remove
            if (clipTest(modelPosition) != uClipGhost) {
                t += s;
                continue;
            }
        #endif

        vec3 vViewPosition = viewStart + t * viewStep;

        #ifdef dPackedGroup
            // a cell without a group (packed 0: no atom within reach, density about 0) takes group 0, as the clamped
            // reads of index -1 did
            float group = max(unpackRGBToInt(textureGroup(floor(unitPos * uGridDim + 0.5) / uGridDim).rgb), 0.0);
        #else
            vec3 g = floor(unitPos * uGridDim + 0.5);
            // note that we swap x and z because the texture is flipped around y
            #if defined(dAxisOrder_012)
                float group = g.z + g.y * uGridDim.z + g.x * uGridDim.z * uGridDim.y; // 210
            #elif defined(dAxisOrder_021)
                float group = g.y + g.z * uGridDim.y + g.x * uGridDim.y * uGridDim.z; // 120
            #elif defined(dAxisOrder_102)
                float group = g.z + g.x * uGridDim.z + g.y * uGridDim.z * uGridDim.x; // 201
            #elif defined(dAxisOrder_120)
                float group = g.x + g.z * uGridDim.x + g.y * uGridDim.x * uGridDim.z; // 021
            #elif defined(dAxisOrder_201)
                float group = g.y + g.x * uGridDim.y + g.z * uGridDim.y * uGridDim.x; // 102
            #elif defined(dAxisOrder_210)
                float group = g.x + g.y * uGridDim.x + g.z * uGridDim.x * uGridDim.y; // 012
            #endif
        #endif

        #if defined(dRenderVariant_marking) || defined(dRenderVariant_pick) || defined(dRenderVariant_depth)
            #if defined(dRenderVariant_marking)
                float sampleMarker = uMarker;
                if (uMarker == -1.0) {
                    sampleMarker = read_tMarker((uInstanceGranularity ? vInstance : vInstance * float(uGroupCount) + group)).r;
                    sampleMarker = floor(sampleMarker * 255.0 + 0.5);
                }
                bool surfaceSample = (uMarkingType == 1) == (sampleMarker == 0.0);
            #else
                float sampleMarker = 0.0;
                bool surfaceSample = true;
            #endif
            if (surfaceSample) {
                surfaceOpacity += (1.0 - surfaceOpacity) * (1.0 - pow(1.0 - clamp(material.a * uAlpha, 0.0, 1.0), uTransferScale));
                if (surfaceOpacity >= uSurfaceOpacity) {
                    surfaceDepth = calcDepth(vViewPosition);
                    surfaceMarker = sampleMarker;
                    surfaceGroup = group;
                    break;
                }
            }
            t += s;
        #else

        #if defined(dColorType_direct) && defined(dUsePalette)
            float paletteValue = (value - uPaletteDomain[0]) / (uPaletteDomain[1] - uPaletteDomain[0]);
            material.rgb = texture2D(tPalette, vec2(clamp(paletteValue, 0.0, 1.0), 0.0)).rgb;
            #ifdef dLevels
                if (level > 0.0) {
                    // both parts by how opaque they are: not the color of a mean value, which may not show at all
                    #ifdef dLinearColor
                        material.rgb = sRGBToLinear(vec4(material.rgb, 1.0)).rgb;
                    #endif
                    vec3 colors = mix(material.rgb * gridOpacity, levelColors(unitPos, max(level, 1.0)), min(level, 1.0));
                    material.rgb = clamp(colors / sampleOpacity, 0.0, 1.0);
                    #ifdef dLinearColor
                        // (as the overpaint is, decoded with it)
                        material.rgb = linearTosRGB(vec4(material.rgb, 1.0)).rgb;
                    #endif
                }
            #endif
        #elif defined(dColorType_uniform)
            material.rgb = uColor;
        #elif defined(dColorType_texture)
            // by the color type (\`ColorTypeIndex\`): instance, group, groupInstance, vertex, vertexInstance
            if (uColorIndexType == 0) {
                material.rgb = read_tColor(vInstance).rgb;
            } else if (uColorIndexType == 1) {
                material.rgb = read_tColor(group).rgb;
            } else if (uColorIndexType == 2) {
                material.rgb = read_tColor(vInstance * float(uGroupCount) + group).rgb;
            } else if (uColorIndexType == 3) {
                material.rgb = texture3dFrom1dTrilinear(0, unitPos, uGridDim, 0.0).rgb;
            } else {
                material.rgb = texture3dFrom1dTrilinear(0, unitPos, uGridDim, vInstance * float(uVertexCount)).rgb;
            }
        #endif

        #ifdef dOverpaint
            #if defined(dOverpaintType_texture)
                overpaint = read_tOverpaint((uInstanceGranularity ? vInstance : vInstance * float(uGroupCount) + group));
            #elif defined(dOverpaintType_vertexInstance)
                overpaint = texture3dFrom1dTrilinear(1, unitPos, uGridDim, vInstance * float(uVertexCount));
            #endif

            material.rgb = mix(material.rgb, overpaint.rgb, overpaint.a);
        #endif

        // the colour in linear light (dLinearColor)
        #ifdef dLinearColor
            material.rgb = sRGBToLinear(vec4(material.rgb, 1.0)).rgb;
        #endif

        #if defined(dIgnoreLight) || defined(dProjection)
            gl_FragColor.rgb = material.rgb;
        #else
            #ifdef dLevels
                // a level's samples are lit in part
                float lit = min(litOpacity / material.a, 1.0);
                bool isLit = lit >= 0.02;
            #else
                bool isLit = material.a >= 0.01;
            #endif
            if (isLit) {
                #if defined(dGridTexType_3d) || defined(dPackedGroup)
                    // compute gradient by central differences (3d grids store no gradients, packed ones groups in rgb):
                    // one-sided ones light noisy data by the side it is seen from
                    #ifdef dLevels
                    if (level >= 1.0) {
                        gradient.x = levelVal(unitPos - cells * dx, level).g - levelVal(unitPos + cells * dx, level).g;
                        gradient.y = levelVal(unitPos - cells * dy, level).g - levelVal(unitPos + cells * dy, level).g;
                        gradient.z = levelVal(unitPos - cells * dz, level).g - levelVal(unitPos + cells * dz, level).g;
                    } else
                    #endif
                    {
                        gradient.x = textureVal(unitPos - cells * dx).a - textureVal(unitPos + cells * dx).a;
                        gradient.y = textureVal(unitPos - cells * dy).a - textureVal(unitPos + cells * dy).a;
                        gradient.z = textureVal(unitPos - cells * dz).a - textureVal(unitPos + cells * dz).a;
                    }
                #else
                    gradient = cell.xyz * 2.0 - 1.0;
                #endif
                // a zero gradient (byte normals filtered halfway between 127 and 128) faces the camera, not NaN
                vec3 normal = dot(gradient, gradient) > 1e-12 ? -normalize(vNormalMatrix * gradient) : vec3(0.0, 0.0, -1.0);
                #ifdef dLevels
                    shownDetail = 1.0;
                    if (level > 0.0) {
                        // as far as the values are as steep as the level shows
                        float shown = clamp(length(gradient) / max(2.0 * gradOffset * cells * coarse.a, 1e-6), 0.0, 1.0);
                        shownDetail = mix(1.0, shown, min(level, 1.0));
                    }
                #endif
                ${apply_light_color}
                #ifdef dLevels
                    gl_FragColor.rgb = mix(material.rgb, gl_FragColor.rgb, lit);
                #endif
            } else {
                gl_FragColor.rgb = material.rgb;
            }
        #endif

        #if defined(dProjection)
            gl_FragColor.a = material.a * uAlpha;
        #else
        // the transfer function's opacity is per cell: a step of 1 / stepsPerCell cells (\`uTransferScale\`) is as opaque
        // as that fraction of a cell, exactly (the linear \`a * uTransferScale\` is only close for small opacities)
        gl_FragColor.a = 1.0 - pow(1.0 - clamp(material.a * uAlpha, 0.0, 1.0), uTransferScale * s);
        #endif

        #if defined(dColorMarker)
            float marker = uMarker;
            if (uMarker == -1.0) {
                marker = read_tMarker((uInstanceGranularity ? vInstance : vInstance * float(uGroupCount) + group)).r;
                marker = floor(marker * 255.0 + 0.5); // rounding required to work on some cards on win
            }
        #endif
        ${apply_marker_color}

        #if defined(dProjection)
            preFogAlphaBlended = gl_FragColor.a;
        #else
        preFogAlphaBlended = (1.0 - preFogAlphaBlended) * gl_FragColor.a + preFogAlphaBlended;
        #endif
        fragmentDepth = calcDepth(vViewPosition);
        ${apply_fog}

        src = gl_FragColor;

        if (!uTransparentBackground || !uFog) {
            // done in 'apply_fog' otherwise
            src.rgb *= src.a;
        }
        #if defined(dProjection)
            // the projection so far replaces the one before
            dst = src;
        #else
        dst = (1.0 - dst.a) * src + dst; // standard blending

        // break if the color is opaque enough
        if (dst.a > 0.95)
            break;
        #endif

        t += s;
        #endif
    }

    return dst;
}

// TODO: support float texture for higher precision values???
// TODO: support clipping exclusion texture support

void main() {
    #if defined(dRenderVariant_tracing) || defined(dRenderVariant_emissive)
        discard;
    #else
        if (gl_FrontFacing)
            discard;

        vec3 rayDir = mix(normalize(vModelPosition - uCameraPosition), uCameraDir, uIsOrtho);
        vec3 step = rayDir * uStepScale * uModelScale;

        float boundingSphereNear = distance(vBoundingSphere.xyz, uCameraPosition) - vBoundingSphere.w;
        float d = max(uNear, boundingSphereNear) - mix(0.0, distance(vModelPosition, uCameraPosition), uIsOrtho);
        vec3 start = mix(uCameraPosition, vModelPosition, uIsOrtho) + (d * rayDir);

        #if defined(dRenderVariant_marking) || defined(dRenderVariant_pick) || defined(dRenderVariant_depth)
            #if defined(enabledFragDepth)
                raymarch(start, step, rayDir);
                if (surfaceDepth < 0.0) discard;
                float fragmentDepth = surfaceDepth;
                gl_FragDepthEXT = fragmentDepth;
                #if defined(dRenderVariant_marking)
                    float marker = surfaceMarker;
                    vec4 material = vec4(0.0, 0.0, 0.0, 1.0);
                    ${apply_marking}
                    gl_FragColor = material;
                #elif defined(dRenderVariant_pick)
                    // too deep in the fog to be picked, as other objects (\`check_picking_alpha\`)
                    float viewZ = depthToViewZ(uIsOrtho, fragmentDepth, uNear, uFar);
                    if ((1.0 - smoothstep(uFogNear, uFogFar, abs(viewZ))) * uAlpha < 0.1) discard;
                    #ifdef requiredDrawBuffers
                        gl_FragColor = packPickId(uObjectId);
                        gl_FragData[1] = packPickId(vInstance);
                        gl_FragData[2] = packPickId(surfaceGroup);
                        gl_FragData[3] = packDepthToRGBA(fragmentDepth);
                    #else
                        if (uPickType == 1) {
                            gl_FragColor = packPickId(uObjectId);
                        } else if (uPickType == 2) {
                            gl_FragColor = packPickId(vInstance);
                        } else {
                            gl_FragColor = packPickId(surfaceGroup);
                        }
                    #endif
                #else
                    gl_FragColor = packDepthToRGBA(fragmentDepth);
                #endif
            #else
                // the surface's depth can't be written
                discard;
            #endif
        #else
            gl_FragColor = raymarch(start, step, rayDir);

            float fragmentDepth = calcDepth((uView * vec4(start, 1.0)).xyz);
            float preFogAlpha = clamp(preFogAlphaBlended, 0.0, 1.0);
            ${wboit_write}
        #endif
    #endif
}
`;

/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author Alexander Rose <alexander.rose@weirdbyte.de>
 * @author Tadej Satler <tadej.satler@gmail.com>
 * @author David Sehnal <david.sehnal@gmail.com>
 */

import { clip_functions_wgsl } from './chunks/clip.wgsl.js';
import { common_wgsl } from './chunks/common.wgsl.js';
import { light_wgsl } from './chunks/light.wgsl.js';
import { fragment_output_wgsl, marking_output_wgsl, wboit_output_wgsl } from './chunks/output.wgsl.js';
import { packing_wgsl } from './chunks/packing.wgsl.js';
import { texture_sample_wgsl } from './chunks/quad.wgsl.js';
import { read_from_texture_wgsl } from './chunks/read-from-texture.wgsl.js';

/**
 * Direct volume rendering: the back faces of the grid box, ray marched front to back through the 3d grid texture
 * (\`tGridTex\`, values in alpha, gradients in rgb) with a transfer function, lighting, markers and fog; color variants
 * only, as on WebGL
 */
export const direct_volume_wgsl = /* wgsl */ `
${common_wgsl}
${read_from_texture_wgsl}
${light_wgsl}
${clip_functions_wgsl}
${packing_wgsl}
${texture_sample_wgsl('tTransferTex')}
#if defined(dPreIntegration)
    ${texture_sample_wgsl('tPreIntegratedTex')}
#endif
#if defined(dUsePalette)
    ${texture_sample_wgsl('tPalette')}
#endif

struct VertexOutput {
    @builtin(position) position: vec4<f32>,
    @location(0) vModelPosition: vec3<f32>,
    @location(1) @interpolate(flat) vInstance: f32,
    @location(2) @interpolate(flat) vBoundingSphere: vec4<f32>,
    // the transform's rows (\`affine-rows.ts\`)
    @location(3) @interpolate(flat) vTransform0: vec4<f32>,
    @location(4) @interpolate(flat) vTransform1: vec4<f32>,
    @location(5) @interpolate(flat) vTransform2: vec4<f32>,
    // the normal matrix per instance: per fragment it costs as if it were computed per lit sample
    @location(7) @interpolate(flat) vNormalMatrix0: vec3<f32>,
    @location(8) @interpolate(flat) vNormalMatrix1: vec3<f32>,
    @location(9) @interpolate(flat) vNormalMatrix2: vec3<f32>,
};

${fragment_output_wgsl(`#if defined(dRenderVariant_marking) || defined(dRenderVariant_pick)
    @builtin(frag_depth) fragDepth: f32,
#endif`)}

@vertex
fn vertexMain(in: VertexInput) -> VertexOutput {
    var out: VertexOutput;
    // the transient transform of an object shown moved (\`uObjectTransform\`) after the instance's; the fragment stage
    // applies it again to the instance's rows
    let aTransform = uObject.uObjectTransform * affineTransform(in.aTransform0, in.aTransform1, in.aTransform2);
    let unitCoord = vec4<f32>(in.aPosition + vec3<f32>(0.5), 1.0);
    let mvPosition = uGlobal.uModelView * aTransform * uObject.uUnitToCartn * unitCoord;

    out.vModelPosition = (uGlobal.uModel * aTransform * uObject.uUnitToCartn * unitCoord).xyz;
    out.vInstance = f32(in.aInstance);
    let sphere = uObject.uInvariantBoundingSphere;
    out.vBoundingSphere = vec4<f32>((uGlobal.uModel * aTransform * vec4<f32>(sphere.xyz, 1.0)).xyz, uGlobal.uModelScale * sphere.w);
    out.vTransform0 = in.aTransform0;
    out.vTransform1 = in.aTransform1;
    out.vTransform2 = in.aTransform2;
    // the gradient is in grid axes; a mirroring transform flips what the adjoint gives
    let gradientToView = uGlobal.uModelView * aTransform * uObject.uTransform;
    let normalMatrix = adjoint(gradientToView) * sign(determinant(mat3x3<f32>(gradientToView[0].xyz, gradientToView[1].xyz, gradientToView[2].xyz)));
    out.vNormalMatrix0 = normalMatrix[0];
    out.vNormalMatrix1 = normalMatrix[1];
    out.vNormalMatrix2 = normalMatrix[2];

    out.position = uGlobal.uProjection * mvPosition;
    // close to the far plane (but not too close to get precision issues), the window depth of WebGL's \`-w + 0.01\` (depth is reversed)
    out.position.z = 0.005;
    return out;
}

fn inverse4(m: mat4x4<f32>) -> mat4x4<f32> {
    let a00 = m[0][0]; let a01 = m[0][1]; let a02 = m[0][2]; let a03 = m[0][3];
    let a10 = m[1][0]; let a11 = m[1][1]; let a12 = m[1][2]; let a13 = m[1][3];
    let a20 = m[2][0]; let a21 = m[2][1]; let a22 = m[2][2]; let a23 = m[2][3];
    let a30 = m[3][0]; let a31 = m[3][1]; let a32 = m[3][2]; let a33 = m[3][3];

    let b00 = a00 * a11 - a01 * a10;
    let b01 = a00 * a12 - a02 * a10;
    let b02 = a00 * a13 - a03 * a10;
    let b03 = a01 * a12 - a02 * a11;
    let b04 = a01 * a13 - a03 * a11;
    let b05 = a02 * a13 - a03 * a12;
    let b06 = a20 * a31 - a21 * a30;
    let b07 = a20 * a32 - a22 * a30;
    let b08 = a20 * a33 - a23 * a30;
    let b09 = a21 * a32 - a22 * a31;
    let b10 = a21 * a33 - a23 * a31;
    let b11 = a22 * a33 - a23 * a32;

    let det = b00 * b11 - b01 * b10 + b02 * b09 + b03 * b08 - b04 * b07 + b05 * b06;

    return mat4x4<f32>(
        a11 * b11 - a12 * b10 + a13 * b09,
        a02 * b10 - a01 * b11 - a03 * b09,
        a31 * b05 - a32 * b04 + a33 * b03,
        a22 * b04 - a21 * b05 - a23 * b03,
        a12 * b08 - a10 * b11 - a13 * b07,
        a00 * b11 - a02 * b08 + a03 * b07,
        a32 * b02 - a30 * b05 - a33 * b01,
        a20 * b05 - a22 * b02 + a23 * b01,
        a10 * b10 - a11 * b08 + a13 * b06,
        a01 * b08 - a00 * b10 - a03 * b06,
        a30 * b04 - a31 * b02 + a33 * b00,
        a21 * b02 - a20 * b04 - a23 * b00,
        a11 * b07 - a10 * b09 - a12 * b06,
        a00 * b09 - a01 * b07 + a02 * b06,
        a31 * b01 - a30 * b03 - a32 * b00,
        a20 * b03 - a21 * b01 + a22 * b00
    ) * (1.0 / det);
}

/**
 * the value (alpha) at \`pos\` in unit grid coordinates, filtered where the format allows: volumes' grids hold the
 * values only, the Gaussian density's packed groups in rgb too
 */
fn textureVal(pos: vec3<f32>) -> vec4<f32> {
    let p = pos + (vec3<f32>(0.5) / uObject.uGridDim);
    #if defined(dLinear_tGridTex)
        let sample = textureSampleLevel(tGridTex, sLinear, p, 0.0);
    #else
        let size = vec3<i32>(textureDimensions(tGridTex));
        let sample = textureLoad(tGridTex, clamp(vec3<i32>(floor(p * vec3<f32>(size))), vec3<i32>(0), size - 1), 0);
    #endif
    #if defined(dPackedGroup)
        return sample;
    #else
        return vec4<f32>(0.0, 0.0, 0.0, sample.r);
    #endif
}

fn textureGroup(pos: vec3<f32>) -> vec4<f32> {
    return textureLoad(tGridTex, vec3<i32>(pos * uObject.uGridDim), 0);
}

/** element \`i\` of the data layer \`layer\`: 0 \`tColor\`, 1 \`tOverpaint\` (generated accessors) */
fn readLayer(layer: u32, i: i32) -> vec4<f32> {
    if (layer == 0u) { return read_tColor(i); }
    return read_tOverpaint(i);
}

/** trilinear interpolation of per-vertex data (stored z fastest) of the data layer \`layer\` from offset \`offset\` */
fn texture3dFrom1dTrilinear(layer: u32, pos: vec3<f32>, gridDim: vec3<f32>, offset: f32) -> vec4<f32> {
    let gdYZ = gridDim.z * gridDim.y;
    let gdZ = gridDim.z;
    let p0 = floor(pos * gridDim);
    let p1 = ceil(pos * gridDim);
    // not \`(pos * gridDim - p0) / (p1 - p0)\`: 0 / 0 on grid coordinates
    let pd = pos * gridDim - p0;
    let s000 = readLayer(layer, i32(offset + p0.z + p0.y * gdZ + p0.x * gdYZ));
    let s100 = readLayer(layer, i32(offset + p0.z + p0.y * gdZ + p1.x * gdYZ));
    let s001 = readLayer(layer, i32(offset + p1.z + p0.y * gdZ + p0.x * gdYZ));
    let s101 = readLayer(layer, i32(offset + p1.z + p0.y * gdZ + p1.x * gdYZ));
    let s010 = readLayer(layer, i32(offset + p0.z + p1.y * gdZ + p0.x * gdYZ));
    let s110 = readLayer(layer, i32(offset + p0.z + p1.y * gdZ + p1.x * gdYZ));
    let s011 = readLayer(layer, i32(offset + p1.z + p1.y * gdZ + p0.x * gdYZ));
    let s111 = readLayer(layer, i32(offset + p1.z + p1.y * gdZ + p1.x * gdYZ));
    let s00 = mix(s000, s100, pd.x);
    let s01 = mix(s001, s101, pd.x);
    let s10 = mix(s010, s110, pd.x);
    let s11 = mix(s011, s111, pd.x);
    let s0 = mix(s00, s10, pd.y);
    let s1 = mix(s01, s11, pd.y);
    return mix(s0, s1, pd.z);
}

fn transferFunction(value: f32) -> f32 {
    return sample_tTransferTex(vec2<f32>(value, 0.0)).r;
}

#if defined(dPreIntegration)
    /** the opacity per cell between the values of two samples, the table's entries at its texels' centers */
    fn transferSegment(front: f32, back: f32) -> f32 {
        return sample_tPreIntegratedTex((vec2<f32>(front, back) * 255.0 + 0.5) / 256.0).r;
    }
#endif

fn v3m4(p: vec3<f32>, m: mat4x4<f32>) -> vec3<f32> {
    return (m * vec4<f32>(p, 1.0)).xyz;
}

const GradOffset = 0.5;

/**
 * The offset of a pixel's samples in [0, 1) steps, against the banding of samples at the same depths: interleaved
 * gradient noise (Jimenez 2014) in the frame's pixels from its bottom-left, as WebGL counts (uFrameRect: a tile of an
 * image draws the whole frame's noise), varied by the sub-pixel offset of multi-sampling (uViewOffset, 0 otherwise) so
 * that multi-sampling averages the noise out
 */
fn rayJitter(fragCoord: vec2<f32>) -> f32 {
    // the target's rows: at a reduced scale the frame's grid is the drawing buffer's size, the last row in part
    let coord = vec2<f32>(fragCoord.x, ceil(uGlobal.uDrawingBufferSize.y) - fragCoord.y) + uGlobal.uFrameRect.xy;
    let noise = fract(52.9829189 * fract(dot(coord, vec2<f32>(0.06711056, 0.00583715))));
    return fract(noise + fract(sin(dot(uGlobal.uViewOffset, vec2<f32>(12.9898, 78.233))) * 43758.5453));
}

/** the edge of a brick in cells, \`BrickSize\` of the direct-volume geometry */
const BrickSize = 8.0;

var<private> preFogAlphaBlended = 0.0;

/**
 * the surface of the marking and pick variants: where the opacity of the samples the pass looks at (all, but for
 * marking: unmarked ones in its depth pass, marked ones in its mask pass) first reaches \`uSurfaceOpacity\` (the
 * \`surfaceOpacity\` param, low so that it is where the volume looks solid)
 */
var<private> surfaceDepth = -1.0;
var<private> surfaceMarker = 0.0;
var<private> surfaceGroup = 0.0;

/** 1 / v, with components close to 0 as a large positive number (a ray parallel to a slab) */
fn safeInverse(v: vec3<f32>) -> vec3<f32> {
    return select(vec3<f32>(1e8), vec3<f32>(1.0) / v, abs(v) > vec3<f32>(1e-8));
}

#if defined(dRenderMode_maximum) || defined(dRenderMode_attenuated) || defined(dRenderMode_additive)
    #define dProjection
#endif
// drawn by coarser levels where a pixel covers more than a cell (\`direct-volume-levels.ts\`): a program of its own, so
// that those without are neither slower nor longer to compile
#if defined(dLevels)
    /** the samples of a ray through the box at least: one of as many cells as a pixel covers would miss a thin one */
    const MinSamples = 4.0;

    /**
     * the opacity per cell, the value, the lit opacity and the slope at \`pos\` in unit grid coordinates, of a level from
     * 1 (two cells across) on
     */
    fn levelVal(pos: vec3<f32>, level: f32) -> vec4<f32> {
        return textureSampleLevel(tLevelsTex, sLinearMipmap, pos + (vec3<f32>(0.5) / uObject.uGridDim), level - 1.0);
    }

    #if defined(dColorType_direct) && defined(dUsePalette)
        /** the colors there by how opaque what they are of is */
        fn levelColors(pos: vec3<f32>, level: f32) -> vec3<f32> {
            return textureSampleLevel(tLevelColorsTex, sLinearMipmap, pos + (vec3<f32>(0.5) / uObject.uGridDim), level - 1.0).rgb;
        }
    #endif

    /** the cells a pixel covers at a depth (times the tolerance): one up to 1.5 (\`BlendFrom\`), two at 2 */
    fn cellsPerPixel(viewZ: f32) -> f32 {
        let size = 2.0 / (uGlobal.uProjection[1][1] * uGlobal.uViewport.w) * mix(abs(viewZ), 1.0, uGlobal.uIsOrtho);
        let cells = size * uObject.uLevelScale / uGlobal.uModelScale;
        return min(cells, 2.0 * cells - 2.0);
    }
#endif
fn raymarch(startLoc: vec3<f32>, step: vec3<f32>, fragCoord: vec2<f32>, instance: f32, transform: mat4x4<f32>, normalMatrix: mat3x3<f32>) -> vec4<f32> {
    let cartnToUnit = uObject.uCartnToUnit * inverse4(transform);
    #if defined(dClipVariant_pixel) && defined(dClipObjects)
        let modelTransform = uGlobal.uModel * transform * uObject.uTransform;
    #endif
    let modelViewTransform = uGlobal.uModelView * transform * uObject.uTransform;

    let gridDim = uObject.uGridDim;
    let scaleVol = vec3<f32>(1.0) / gridDim;
    let modelScale = uGlobal.uModelScale;
    let groupCount = f32(uObject.uGroupCount);
    var value = 0.0;
    // the value of the previous sample (\`preIntegration\`), -1 where there is none to integrate from
    var prevValue = -1.0;
    var dst = vec4<f32>(0.0);
    #if defined(dRenderMode_maximum) || defined(dRenderMode_attenuated)
        // the brightest sample so far (\`renderMode\`), -1 before one
        var maxValue = -1.0;
    #endif
    #if defined(dRenderMode_attenuated)
        var attSum = 0.0;
    #endif
    #if defined(dRenderMode_additive)
        var addSum = 0.0;
    #endif

    let posMin = vec3<f32>(0.0);
    let posMax = vec3<f32>(1.0) - vec3<f32>(1.0) / gridDim;

    // the samples of the ray, in unit grid coordinates and in view space, are affine in the step \`t\`
    let unitStart = v3m4(startLoc / modelScale, cartnToUnit);
    let unitStep = (cartnToUnit * vec4<f32>(step / modelScale, 0.0)).xyz;
    let viewStart = (modelViewTransform * vec4<f32>(unitStart * gridDim, 1.0)).xyz;
    let viewStep = (modelViewTransform * vec4<f32>(unitStep * gridDim, 0.0)).xyz;

    // the steps inside the grid's box (slab test)
    let invStep = safeInverse(unitStep);
    let t0 = (posMin - unitStart) * invStep;
    let t1 = (posMax - unitStart) * invStep;
    let slabNear = min(t0, t1);
    let slabFar = max(t0, t1);
    let enterT = max(max(slabNear.x, slabNear.y), slabNear.z);
    let boxEndT = min(min(slabFar.x, slabFar.y), slabFar.z);
    var endT = boxEndT;

    // before the far plane
    let stepLength = length(step);
    endT = min(endT, (uGlobal.uFar - uGlobal.uNear) / stepLength);

    // before the opaque depth (depth is reversed: a sample is behind it where its view z is smaller)
    // at the fragment's position over the drawing buffer size: volumes may be drawn at a lower resolution than the depth
    // (the frame's grid, VolumePass), where a texel's center falls on a pixel's edge (its 1 / scale pixels even): read
    // inside the pixel past it, as the composite takes it (an eighth of a texel on: a division's rounding moves no
    // pixel, at any scale down to a quarter), within the frame (a texel's center past its edge)
    let depthSize = vec2<f32>(textureDimensions(tDepth));
    let depthPixel = min((fragCoord + 0.125) * depthSize / uGlobal.uDrawingBufferSize, depthSize - 1.0);
    let opaqueDepth = textureLoad(tDepth, vec2<i32>(depthPixel), 0);
    let opaqueViewZ = depthToViewZ(uGlobal.uIsOrtho, opaqueDepth, uGlobal.uNear, uGlobal.uFar);
    if (viewStep.z < 0.0) {
        endT = min(endT, (opaqueViewZ - viewStart.z) / viewStep.z);
    } else if (viewStart.z < opaqueViewZ) {
        return dst;
    }

    #if defined(dRenderVariant_marking) || defined(dRenderVariant_pick)
        // the same phase for neighboring rays: a coherent surface, its edges not frayed by noise
        let jitter = 0.5;
    #else
        let jitter = rayJitter(fragCoord);
    #endif
    // what a sample stands for: a step, or as many as a pixel covers cells there (fewer in a thin box), of the level
    // \`log2\` of those cells
    #if defined(dLevels)
        var level = 0.0;
        var coarse = vec4<f32>(0.0);
        let maxCells = exp2(uObject.uLevelCount);
        let maxStep = max((boxEndT - enterT) / MinSamples, 1.0);
        var cells = clamp(cellsPerPixel(viewStart.z + max(enterT, 0.0) * viewStep.z), 1.0, maxCells);
        var s = min(cells, maxStep);
        var gridOpacity = 0.0;
        var sampleOpacity = 0.0;
    #else
        let s = 1.0;
        let cells = 1.0;
    #endif
    var t = (max(0.0, ceil(enterT / s - jitter)) + jitter) * s;
    let jumpSteps = uObject.uJumpLength / stepLength;
    let brickDim = uObject.uBrickDim;
    var currentBrick = -1;
    // 1 what the transfer function shows, a half what its neighbors reach into (\`getBrickVisibility\`)
    var brickVisibility = 1.0;
    var visibleFrom = 0.75;

    var material = vec4<f32>(0.0);
    let metalness = uMaterial.uMetalness;
    let roughness = uMaterial.uRoughness;
    let emissive = uMaterial.uEmissive;

    let dx = vec3<f32>(GradOffset * scaleVol.x, 0.0, 0.0);
    let dy = vec3<f32>(0.0, GradOffset * scaleVol.y, 0.0);
    let dz = vec3<f32>(0.0, 0.0, GradOffset * scaleVol.z);

    #if defined(dRenderVariant_marking) || defined(dRenderVariant_pick)
        var surfaceOpacity = 0.0;
    #endif

    let transparentBackground = uGlobal.uTransparentBackground != 0u;
    let fog = uGlobal.uFog != 0u;

    for (var i = 0; i < uObject.uMaxSteps; i++) {
        if (t > endT) {
            break;
        }

        let unitPos = unitStart + t * unitStep;

        #if defined(dLevels)
            cells = clamp(cellsPerPixel(viewStart.z + t * viewStep.z), 1.0, maxCells);
            level = log2(cells);
            s = min(cells, maxStep);
            // a cell of the first two levels reaches into the next brick, of those after past it
            visibleFrom = select(select(0.75, 0.25, level > 0.0), -1.0, level > 2.0);
        #endif

        // the rest of a brick the transfer function makes transparent is skipped
        if (brickDim.x > 0.0) {
            let brick = floor(unitPos * gridDim / BrickSize);
            let brickIndex = i32(brick.x + brickDim.x * (brick.y + brickDim.y * brick.z));
            if (brickIndex != currentBrick) {
                currentBrick = brickIndex;
                brickVisibility = readFromTexture(tBrickTex, brickIndex).r;
            }
            if (brickVisibility < visibleFrom) {
                // the first step past the brick's exit face (a step on the face is tested again)
                let exitFace = select(brick, brick + 1.0, invStep > vec3<f32>(0.0)) * BrickSize / gridDim;
                let exits = (exitFace - unitStart) * invStep;
                t = max(t + s, (ceil(min(min(exits.x, exits.y), exits.z) / s - jitter - 1e-3) + jitter) * s);
                prevValue = -1.0;
                continue;
            }
        }

        #if defined(dLevels)
            if (level > 0.0) {
                coarse = levelVal(unitPos, max(level, 1.0));
            }
            if (level < 1.0) {
                value = textureVal(unitPos).a;
            } else {
                value = coarse.g;
            }
        #else
            value = textureVal(unitPos).a; // current voxel value
        #endif

        if (uObject.uJumpLength > 0.0 && cells <= 1.0 && value < 0.01) {
            let nextT = t + jumpSteps;
            if (textureVal(unitStart + nextT * unitStep).a < 0.01) {
                t = nextT;
                prevValue = -1.0;
                continue;
            }
        }

        #if defined(dProjection)
            #if defined(dClipVariant_pixel) && defined(dClipObjects)
                // a clipped sample adds nothing to the projection: tested before it counts
                let modelPosition = v3m4(unitPos * gridDim, modelTransform);
                // direct volumes have no per-group clipping flags
                if (clipTest(modelPosition, 0)) {
                    t += s;
                    continue;
                }
            #endif
            #if defined(dRenderVariant_marking) || defined(dRenderVariant_pick)
                // the surface of the marking and pick variants: the first sample from the window's start on
                if (value < uObject.uMaximumStart) {
                    t += s;
                    continue;
                }
                material.a = 1.0;
            #elif defined(dRenderMode_maximum)
                // the brightest sample from the window's start on, as bright as the transfer function makes its value
                if (value < uObject.uMaximumStart || value <= maxValue) {
                    t += s;
                    continue;
                }
                maxValue = value;
                material.a = transferFunction(value);
            #elif defined(dRenderMode_attenuated)
                // the sample brightest by the transfer function, each dimmed by the transfer function's opacity summed in
                // front of it (per cell, the first cell free) and the \`attenuation\`; past a dimming no sample can
                // beat, the ray ends
                let ta = transferFunction(value);
                attSum += ta * uMaterial.uTransferScale;
                let scale = exp(-uObject.uAttenuation * max(attSum - 1.0, 0.0));
                if (maxValue >= scale) { break; }
                if (ta * scale <= maxValue) {
                    t += s;
                    continue;
                }
                maxValue = ta * scale;
                material.a = maxValue;
            #elif defined(dRenderMode_additive)
                // the transfer function's opacities summed per cell, as brightness by the \`attenuation\` as gain; an
                // empty sample adds nothing and is not drawn, so the color, depth and fog are those of a dense one
                var ta = transferFunction(value);
                #if defined(dLevels)
                    gridOpacity = ta;
                    if (level > 0.0) {
                        // the grid's part of it less the closer to the first level
                        ta = mix(ta, coarse.r, min(level, 1.0));
                    }
                    sampleOpacity = ta;
                #endif
                if (ta <= 0.0) {
                    t += s;
                    continue;
                }
                addSum += ta * uMaterial.uTransferScale * s;
                material.a = 1.0 - exp(-uObject.uAttenuation * addSum);
            #endif
        #else
        // transparent samples add nothing (markers don't lift them either)
        #if defined(dPreIntegration)
            // from the previous sample's value (none after skipped steps)
            material.a = select(transferSegment(prevValue, value), transferFunction(value), prevValue < 0.0);
            prevValue = value;
        #else
            material.a = transferFunction(value);
        #endif
        #if defined(dLevels)
            // faint samples are not lit
            var litOpacity = select(0.0, material.a, material.a >= 0.01);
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
            let modelPosition = v3m4(unitPos * gridDim, modelTransform);
            // direct volumes have no per-group clipping flags; the ghost pass (\`uClipGhost\`) keeps what the clip
            // objects remove
            if (clipTest(modelPosition, 0) != (uGlobal.uClipGhost != 0u)) {
                t += s;
                continue;
            }
        #endif

        let viewPosition = viewStart + t * viewStep;

        #if defined(dPackedGroup)
            // a cell without a group (packed 0: no atom within reach, density about 0) takes group 0, as the clamped
            // reads of index -1 did
            let group = max(unpackRGBToInt(textureGroup(floor(unitPos * gridDim + 0.5) / gridDim).rgb), 0.0);
        #else
            let g = floor(unitPos * gridDim + 0.5);
            // x and z are swapped because the texture is flipped around y
            #if defined(dAxisOrder_012)
                let group = g.z + g.y * gridDim.z + g.x * gridDim.z * gridDim.y; // 210
            #elif defined(dAxisOrder_021)
                let group = g.y + g.z * gridDim.y + g.x * gridDim.y * gridDim.z; // 120
            #elif defined(dAxisOrder_102)
                let group = g.z + g.x * gridDim.z + g.y * gridDim.z * gridDim.x; // 201
            #elif defined(dAxisOrder_120)
                let group = g.x + g.z * gridDim.x + g.y * gridDim.x * gridDim.z; // 021
            #elif defined(dAxisOrder_201)
                let group = g.y + g.x * gridDim.y + g.z * gridDim.y * gridDim.x; // 102
            #else
                let group = g.x + g.y * gridDim.x + g.z * gridDim.x * gridDim.y; // 012
            #endif
        #endif
        // the marker and layer data per instance or group instance
        let dataIndex = select(i32(instance * groupCount + group), i32(instance), uObject.uInstanceGranularity != 0u);

        #if defined(dRenderVariant_marking) || defined(dRenderVariant_pick)
            #if defined(dRenderVariant_marking)
                var sampleMarker = uObject.uMarker;
                if (uObject.uMarker == -1.0) {
                    sampleMarker = floor(read_tMarker(dataIndex).r * 255.0 + 0.5);
                }
                let surfaceSample = (uGlobal.uMarkingType == 1) == (sampleMarker == 0.0);
            #else
                let sampleMarker = 0.0;
                let surfaceSample = true;
            #endif
            if (surfaceSample) {
                surfaceOpacity += (1.0 - surfaceOpacity) * (1.0 - pow(1.0 - clamp(material.a * uMaterial.uAlpha, 0.0, 1.0), uMaterial.uTransferScale));
                if (surfaceOpacity >= uObject.uSurfaceOpacity) {
                    surfaceDepth = calcDepth(viewPosition);
                    surfaceMarker = sampleMarker;
                    surfaceGroup = group;
                    break;
                }
            }
            t += s;
        #else

        #if defined(dColorType_direct) && defined(dUsePalette)
            let domain = uObject.uPaletteDomain;
            let paletteValue = (value - domain.x) / (domain.y - domain.x);
            material = vec4<f32>(sample_tPalette(vec2<f32>(clamp(paletteValue, 0.0, 1.0), 0.0)).rgb, material.a);
            #if defined(dLevels)
                if (level > 0.0) {
                    // both parts by how opaque they are: not the color of a mean value, which may not show at all
                    var gridColor = material.rgb;
                    #if defined(dLinearColor)
                        gridColor = sRGBToLinear3(gridColor);
                    #endif
                    let colors = mix(gridColor * gridOpacity, levelColors(unitPos, max(level, 1.0)), min(level, 1.0));
                    var levelColor = saturate(colors / sampleOpacity);
                    #if defined(dLinearColor)
                        // (as the overpaint is, decoded with it)
                        levelColor = linearToSRGB3(levelColor);
                    #endif
                    material = vec4<f32>(levelColor, material.a);
                }
            #endif
        #elif defined(dColorType_uniform)
            material = vec4<f32>(uMaterial.uColor, material.a);
        #elif defined(dColorType_texture)
            // by the color type (\`ColorTypeIndex\`): instance, group, groupInstance, vertex, vertexInstance
            switch uObject.uColorIndexType {
                case 1: { material = vec4<f32>(read_tColor(i32(group)).rgb, material.a); }
                case 2: { material = vec4<f32>(read_tColor(i32(instance * groupCount + group)).rgb, material.a); }
                case 3: { material = vec4<f32>(texture3dFrom1dTrilinear(0u, unitPos, gridDim, 0.0).rgb, material.a); }
                case 4: {
                    material = vec4<f32>(texture3dFrom1dTrilinear(0u, unitPos, gridDim, instance * f32(uObject.uVertexCount)).rgb, material.a);
                }
                default: { material = vec4<f32>(read_tColor(i32(instance)).rgb, material.a); }
            }
        #endif

        #if defined(dOverpaint)
            #if defined(dOverpaintType_texture)
                let overpaint = read_tOverpaint(dataIndex);
            #elif defined(dOverpaintType_vertexInstance)
                let overpaint = texture3dFrom1dTrilinear(1u, unitPos, gridDim, instance * f32(uObject.uVertexCount));
            #else
                let overpaint = vec4<f32>(0.0);
            #endif
            material = vec4<f32>(mix(material.rgb, overpaint.rgb, overpaint.a), material.a);
        #endif

        // the colour in linear light (dLinearColor)
        #if defined(dLinearColor)
            material = vec4<f32>(sRGBToLinear3(material.rgb), material.a);
        #endif

        var color = vec4<f32>(material.rgb, 0.0);
        #if !defined(dIgnoreLight) && !defined(dProjection)
            #if defined(dLevels)
                // a level's samples are lit in part
                let lit = min(litOpacity / material.a, 1.0);
                let isLit = lit >= 0.02;
            #else
                let isLit = material.a >= 0.01;
            #endif
            if (isLit) {
                // gradient by central differences (the grids store no gradients): one-sided ones light noisy data by the
                // side it is seen from
                var gradient: vec3<f32>;
                #if defined(dLevels)
                if (level >= 1.0) {
                    gradient = vec3<f32>(
                        levelVal(unitPos - cells * dx, level).g - levelVal(unitPos + cells * dx, level).g,
                        levelVal(unitPos - cells * dy, level).g - levelVal(unitPos + cells * dy, level).g,
                        levelVal(unitPos - cells * dz, level).g - levelVal(unitPos + cells * dz, level).g
                    );
                } else
                #endif
                {
                    gradient = vec3<f32>(
                        textureVal(unitPos - cells * dx).a - textureVal(unitPos + cells * dx).a,
                        textureVal(unitPos - cells * dy).a - textureVal(unitPos + cells * dy).a,
                        textureVal(unitPos - cells * dz).a - textureVal(unitPos + cells * dz).a
                    );
                }
                // a zero gradient (byte normals filtered halfway between 127 and 128) faces the camera, not NaN
                let normal = select(vec3<f32>(0.0, 0.0, -1.0), -normalize(normalMatrix * gradient), dot(gradient, gradient) > 1e-12);
                #if defined(dLevels)
                    shownDetail = 1.0;
                    if (level > 0.0) {
                        // as far as the values are as steep as the level shows
                        let shown = clamp(length(gradient) / max(2.0 * GradOffset * cells * coarse.a, 1e-6), 0.0, 1.0);
                        shownDetail = mix(1.0, shown, min(level, 1.0));
                    }
                #endif
                color = applyLight(material, normal, viewPosition, metalness, roughness, emissive);
                color = vec4<f32>(color.rgb * uGlobal.uExposure, color.a);
                #if defined(dLevels)
                    color = vec4<f32>(mix(material.rgb, color.rgb, lit), color.a);
                #endif
            }
        #endif

        #if defined(dProjection)
            color.a = material.a * uMaterial.uAlpha;
        #else
        // the transfer function's opacity is per cell: a step of 1 / stepsPerCell cells (\`uTransferScale\`) is as opaque
        // as that fraction of a cell, exactly (the linear \`a * uTransferScale\` is only close for small opacities)
        color.a = 1.0 - pow(1.0 - clamp(material.a * uMaterial.uAlpha, 0.0, 1.0), uMaterial.uTransferScale * s);
        #endif

        #if defined(dColorMarker)
            var marker = uObject.uMarker;
            if (uObject.uMarker == -1.0) {
                marker = read_tMarker(dataIndex).r;
                marker = floor(marker * 255.0 + 0.5);
            }
            let markK = markKind(marker, uGlobal.uMarkerPriority);
            if (markK >= 0.0) {
                let mc = markColor(markK);
                color = vec4<f32>(mix(color.rgb, mc.rgb, mc.a), color.a);
            } else if (uGlobal.uMarkerAverage > 0.0) {
                color = vec4<f32>(mix(color.rgb, uGlobal.uDimColor, uGlobal.uDimStrength), color.a);
            }
        #endif

        #if defined(dProjection)
            preFogAlphaBlended = color.a;
        #else
        preFogAlphaBlended = (1.0 - preFogAlphaBlended) * color.a + preFogAlphaBlended;
        #endif
        let fragmentDepth = calcDepth(viewPosition);
        if (fog) {
            let viewZ = depthToViewZ(uGlobal.uIsOrtho, fragmentDepth, uGlobal.uNear, uGlobal.uFar);
            let fogFactor = smoothstep(uGlobal.uFogNear, uGlobal.uFogFar, abs(viewZ));
            let fogAlpha = (1.0 - fogFactor) * color.a;
            if (!transparentBackground) {
                if (color.a < 1.0) {
                    // transparent objects are blended with background color
                    color.a = fogAlpha;
                } else {
                    // mix opaque objects with background color
                    color = vec4<f32>(mix(color.rgb, uGlobal.uFogColor, fogFactor), color.a);
                }
            } else {
                // pre-multiplied alpha expected for transparent background
                color = vec4<f32>(color.rgb * fogAlpha, fogAlpha);
            }
        }

        var src = color;
        if (!transparentBackground || !fog) {
            // done by the fog otherwise
            src = vec4<f32>(src.rgb * src.a, src.a);
        }
        #if defined(dProjection)
            // the projection so far replaces the one before
            dst = src;
        #else
        dst = (1.0 - dst.a) * src + dst; // standard blending

        // break if the color is opaque enough
        if (dst.a > 0.95) {
            break;
        }
        #endif

        t += s;
        #endif
    }

    return dst;
}

@fragment
fn fragmentMain(in: VertexOutput, @builtin(front_facing) frontFacing: bool) -> FragmentOutput {
    var out: FragmentOutput;
    if (frontFacing) {
        discard;
    }

    let cameraPosition = uGlobal.uCameraPosition;
    let isOrtho = uGlobal.uIsOrtho;
    let rayDir = mix(normalize(in.vModelPosition - cameraPosition), uGlobal.uCameraDir, isOrtho);
    let step = rayDir * uObject.uStepScale * uGlobal.uModelScale;

    let boundingSphere = in.vBoundingSphere;
    let boundingSphereNear = distance(boundingSphere.xyz, cameraPosition) - boundingSphere.w;
    let d = max(uGlobal.uNear, boundingSphereNear) - mix(0.0, distance(in.vModelPosition, cameraPosition), isOrtho);
    let start = mix(cameraPosition, in.vModelPosition, isOrtho) + (d * rayDir);
    let transform = uObject.uObjectTransform * affineTransform(in.vTransform0, in.vTransform1, in.vTransform2);
    let normalMatrix = mat3x3<f32>(in.vNormalMatrix0, in.vNormalMatrix1, in.vNormalMatrix2);
    #if defined(dRenderVariant_marking) || defined(dRenderVariant_pick)
        _ = raymarch(start, step, in.position.xy, in.vInstance, transform, normalMatrix);
        if (surfaceDepth < 0.0) {
            discard;
        }
        let fragmentDepth = surfaceDepth;
        out.fragDepth = fragmentDepth;
        #if defined(dRenderVariant_marking)
            let marker = surfaceMarker;
            let material = vec4<f32>(0.0, 0.0, 0.0, 1.0);
            ${marking_output_wgsl}
        #else
            // too deep in the fog to be picked, as other objects (\`pick_output_wgsl\`)
            let viewZ = depthToViewZ(uGlobal.uIsOrtho, fragmentDepth, uGlobal.uNear, uGlobal.uFar);
            if ((1.0 - smoothstep(uGlobal.uFogNear, uGlobal.uFogFar, abs(viewZ))) * uMaterial.uAlpha < 0.1) {
                discard;
            }
            out.object = packPickId(u32(uObject.uObjectId));
            out.instance = packPickId(u32(in.vInstance));
            out.group = packPickId(u32(surfaceGroup));
            out.depth = packDepthToRGBA(fragmentDepth);
        #endif
        return out;
    #else
        var color = raymarch(start, step, in.position.xy, in.vInstance, transform, normalMatrix);

        let fragmentDepth = calcDepth((uGlobal.uView * vec4<f32>(start, 1.0)).xyz);
        let preFogAlpha = clamp(preFogAlphaBlended, 0.0, 1.0);
        let interior = false;
        ${wboit_output_wgsl}
        #if defined(dRenderVariant_colorDpoit)
            out.dpoitBack = vec4<f32>(0.0);
            out.dpoitDepth = vec4<f32>(0.0);
        #endif
        out.color = color;
        return out;
    #endif
}
`;

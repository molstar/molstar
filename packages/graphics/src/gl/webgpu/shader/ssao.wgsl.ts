/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author Alexander Rose <alexander.rose@weirdbyte.de>
 */

import { packing_wgsl } from './chunks/packing.wgsl.js';
import { quad_vert_wgsl, texture_read_wgsl } from './chunks/quad.wgsl.js';
import type { DefineLookup } from '../../renderable/schema.js';

const DepthTextures = ['tDepth'];
/** read with `dIncludeTransparent` */
const TransparentDepthTextures = ['tDepthTransparent'];

/**
 * `load_<name>(rect, t)`: texel `t` (floored, clamped to the level) of the level at `rect` (its texels in the atlas
 * `name`, `DepthLevels`)
 */
function level_load_wgsl(name: string) {
  return /* wgsl */ `
fn load_${name}(rect: vec4<f32>, t: vec2<f32>) -> vec4<f32> {
    let texel = clamp(floor(t), vec2<f32>(0.0), rect.zw - 1.0);
    return textureLoad(${name}, vec2<i32>(rect.xy + texel), 0);
}
`;
}

/**
 * Screen space ambient occlusion (StarCraft II AO, Filion and McNaughton 2008) into a packed SSAO texel (occlusion in
 * r, the view z in gba: the packing chunk's); the transparent depths are read by the variants that include
 * transparency.
 */
export const ssao_wgsl = (d: DefineLookup) => /* wgsl */ `
${packing_wgsl}
${quad_vert_wgsl}
${DepthTextures.map(texture_read_wgsl).join('\n')}
${d('dIncludeTransparent') ? TransparentDepthTextures.map(texture_read_wgsl).join('\n') : ''}
${d('dFrameContext') ? texture_read_wgsl('tContextDepth') : ''}
${d('dFrameContext') && d('dIncludeTransparent') ? texture_read_wgsl('tContextDepthTransparent') : ''}
${level_load_wgsl('tDepthLevels')}
${d('dIncludeTransparent') ? level_load_wgsl('tDepthLevelsTransparent') : ''}
${d('dFrameContext') ? level_load_wgsl('tContextLevels') : ''}
${d('dFrameContext') && d('dIncludeTransparent') ? level_load_wgsl('tContextLevelsTransparent') : ''}

override oNSamples: i32 = 32;
override oLevels: i32 = 4;

const PI = 3.14159265;
// a sample past 2 * \`LevelTexels\` (SSAO texels) from the pixel reads the depth's level whose texels are at
// most 1/\`LevelTexels\` of its offset wide (\`DepthLevels\`: level j a texel of 2^j), without rings where the level
// changes; closer to the full depth than a fraction of the screen (0.05 / 0.1) picked them on targets up to about 640
// texels, a little coarser on larger ones
const LevelTexels = 16.0;

fn smootherstep(edge0: f32, edge1: f32, x: f32) -> f32 {
    let t = clamp((x - edge0) / (edge1 - edge0), 0.0, 1.0);
    return t * t * t * (t * (t * 6.0 - 15.0) + 10.0);
}

/** ordered dither of a 2x2 and a 4x4 block (values k / 4 and k / 16), \`pixel\` in whole pixels */
fn bayer2(p: vec2<f32>) -> f32 {
    let pixel = floor(p);
    return fract(dot(pixel, vec2<f32>(0.5, pixel.y * 0.75)));
}

fn bayer4(pixel: vec2<f32>) -> f32 {
    return bayer2(0.5 * pixel) * 0.25 + bayer2(pixel);
}

/**
 * rotation of the sample kernel at \`pixel\`: the 16 angles of a 4x4 block in ordered dither, so that the blur (wider
 * than a block) averages all of them
 */
fn getKernelRotation(pixel: vec2<f32>) -> vec2<f32> {
    let angle = 2.0 * PI * (bayer4(pixel) + 0.5 / 16.0);
    return vec2<f32>(cos(angle), sin(angle));
}

fn isBackground(depth: f32) -> bool {
    return depth == 0.0;
}

// inset by half a texel to avoid sampling texels outside the viewport; an image with its frame's context: the frame's
// and its guard band (\`FrameContext.guard\`), a sample past the tile reads the context
fn clampToBounds(coords: vec2<f32>) -> vec2<f32> {
    let halfTexel = 0.5 / uObject.uTexSize;
    #if defined(dFrameContext)
        return clamp(coords, uObject.uReadBounds.xy + halfTexel, uObject.uReadBounds.zw - halfTexel);
    #else
        return clamp(coords, uObject.uBounds.xy + halfTexel, uObject.uBounds.zw - halfTexel);
    #endif
}

#if defined(dFrameContext)
    fn isInTile(coords: vec2<f32>) -> bool {
        return all(coords >= uObject.uBounds.xy) && all(coords <= uObject.uBounds.zw);
    }

    /** the context's uv of the tile's \`coords\`: the frame's, mapped (\`uContextUv\`) */
    fn frameUv(coords: vec2<f32>) -> vec2<f32> {
        let uv = (coords - uObject.uFrameBounds.xy) / (uObject.uFrameBounds.zw - uObject.uFrameBounds.xy);
        return uv * uObject.uContextUv.xy + uObject.uContextUv.zw;
    }
#endif

fn getDepth(coords: vec2<f32>, transparentFlag: i32) -> f32 {
    if (transparentFlag == 1) {
        #if defined(dIncludeTransparent)
            return unpackRGBAToDepthWithAlpha(read_tDepthTransparent(coords)).x;
        #else
            return 0.0;
        #endif
    }
    #if defined(dPackedDepth)
        return unpackRGBAToDepth(read_tDepth(coords));
    #else
        return read_tDepth(coords).r;
    #endif
}

fn getLevelDepth(v: vec4<f32>) -> f32 {
    #if defined(dPackedDepthLevels)
        return unpackRGBAToDepth(v);
    #else
        return v.r;
    #endif
}

#if defined(dIncludeTransparent)
    fn getDepthTransparentWithAlpha(coords: vec2<f32>) -> vec2<f32> {
        return unpackRGBAToDepthWithAlpha(read_tDepthTransparent(coords));
    }
#endif

/** the level a multi-scale sample at \`coords\` reads (\`LevelTexels\`), 0 the full depth */
fn getSampleLevel(coords: vec2<f32>, selfCoords: vec2<f32>) -> i32 {
    let d = distance(coords * uObject.uTexSize, selfCoords * uObject.uTexSize);
    if (d <= 2.0 * LevelTexels) {
        return 0;
    }
    return min(i32(floor(log2(d / LevelTexels))), uObject.uLevelCount);
}

/**
 * the frame's cell of \`level\` (1 ..) at \`coords\`: whole texels of 2^level from the frame's first texel (uLevelOffset: the
 * target's in the frame), the whole ones of the frame and its band (uLevelBounds), as a whole render has them
 */
fn getLevelCell(coords: vec2<f32>, level: i32) -> vec2<f32> {
    let k = exp2(f32(level));
    let cell = floor((coords * uObject.uTexSize + uObject.uLevelOffset) / k);
    return clamp(cell, ceil(uObject.uLevelBounds.xy / k), floor(uObject.uLevelBounds.zw / k) - 1.0);
}

/** the texel of the frame's \`cell\` of \`level\` in the pyramid (\`DepthLevels\`: its first the cell of the target's first) */
fn getLevelTexel(cell: vec2<f32>, level: i32) -> vec2<f32> {
    return cell - floor(uObject.uLevelOffset / exp2(f32(level)));
}

#if defined(dFrameContext)
    /** the context's level of the pass's \`level\` (as wide in the frame), clamped to its pyramid */
    fn getContextLevel(level: i32) -> i32 {
        // level 0 the full depth, the frame's pixels: the context's finest
        if (level == 0) {
            return 0;
        }
        return clamp(level + uObject.uContextLevelShift, 0, uObject.uContextLevelCount);
    }

    /**
     * whether a sample at \`coords\` of \`level\` reads the context: past the tile, or a level's cell whose center is
     * (the depth it holds)
     */
    fn readsContext(coords: vec2<f32>, level: i32) -> bool {
        if (level == 0) {
            return !isInTile(coords);
        }
        let k = exp2(f32(level));
        return !isInTile(((getLevelCell(coords, level) + 0.5) * k - uObject.uLevelOffset) / uObject.uTexSize);
    }

    /** the tile's uv of the centre of the context's texel that \`getContextDepth\` reads at the context's \`uv\` */
    fn getContextReadCoords(uv: vec2<f32>, level: i32) -> vec2<f32> {
        let k = exp2(f32(getContextLevel(level)));
        let center = (floor(uv * uObject.uContextSize / k) + 0.5) * k / uObject.uContextSize;
        let frame = (center - uObject.uContextUv.zw) / uObject.uContextUv.xy;
        return frame * (uObject.uFrameBounds.zw - uObject.uFrameBounds.xy) + uObject.uFrameBounds.xy;
    }

    fn getContextDepth(uv: vec2<f32>, level: i32) -> f32 {
        let c = getContextLevel(level);
        if (c > 0) {
            let t = uv * uObject.uContextSize / exp2(f32(c));
            return getLevelDepth(load_tContextLevels(uObject.uContextLevelRects[c - 1], t));
        }
        return getLevelDepth(read_tContextDepth(uv));
    }

    #if defined(dIncludeTransparent)
        fn getContextDepthTransparentWithAlpha(uv: vec2<f32>, level: i32) -> vec2<f32> {
            let c = getContextLevel(level);
            if (c > 0) {
                let t = uv * uObject.uContextSize / exp2(f32(c));
                return unpackRGBAToDepthWithAlpha(load_tContextLevelsTransparent(uObject.uContextLevelRects[c - 1], t));
            }
            return unpackRGBAToDepthWithAlpha(read_tContextDepthTransparent(uv));
        }
    #endif
#endif

// the full depth's size in pixels and a pixel's and an SSAO texel's size in uv, set once a fragment: a sample's texel
// centre without a division
var<private> depthSize: vec2<f32>;
var<private> invDepthSize: vec2<f32>;
var<private> invTexSize: vec2<f32>;
// from which window depth a pixel is what the near plane clips
var<private> nearClipDepth: f32;

/**
 * a sample's opaque depth (z): of the level of its distance (\`getSampleLevel\`, 0 the full depth), its frame's cell; in a
 * tile with the frame's context, the context's past the tile. With the uv of the centre of the texel read (xy): the
 * full depth's pixel, the level's cell (it holds the pixel at its centre) or the context's texel
 */
fn readSampleDepth(coords: vec2<f32>, level: i32) -> vec3<f32> {
    #if defined(dFrameContext)
        if (readsContext(coords, level)) {
            let uv = frameUv(coords);
            return vec3<f32>(getContextReadCoords(uv, level), getContextDepth(uv, level));
        }
    #endif
    if (level > 0) {
        let cell = getLevelCell(coords, level);
        let depth = getLevelDepth(load_tDepthLevels(uObject.uLevelRects[level - 1], getLevelTexel(cell, level)));
        return vec3<f32>(((cell + 0.5) * exp2(f32(level)) - uObject.uLevelOffset) * invTexSize, depth);
    }
    return vec3<f32>((floor(coords * depthSize) + 0.5) * invDepthSize, getDepth(coords, 0));
}

#if defined(dIncludeTransparent)
    /** a sample's transparent depth and alpha (zw) and where it is read (xy), as \`readSampleDepth\` */
    fn readSampleDepthTransparentWithAlpha(coords: vec2<f32>, level: i32) -> vec4<f32> {
        #if defined(dFrameContext)
            if (readsContext(coords, level)) {
                let uv = frameUv(coords);
                return vec4<f32>(getContextReadCoords(uv, level), getContextDepthTransparentWithAlpha(uv, level));
            }
        #endif
        if (level > 0) {
            let cell = getLevelCell(coords, level);
            let texel = load_tDepthLevelsTransparent(uObject.uLevelRects[level - 1], getLevelTexel(cell, level));
            let center = ((cell + 0.5) * exp2(f32(level)) - uObject.uLevelOffset) * invTexSize;
            return vec4<f32>(center, unpackRGBAToDepthWithAlpha(texel));
        }
        return vec4<f32>((floor(coords * depthSize) + 0.5) * invDepthSize, getDepthTransparentWithAlpha(coords));
    }
#endif

fn viewPos(coords: vec2<f32>, depth: f32) -> vec3<f32> {
    return screenSpaceToViewSpace(vec3<f32>(coords, depth), uObject.uInvProjection);
}

// adapted from https://gist.github.com/bgolus/a07ed65602c009d5e2f753826e8078a0
fn viewNormalAtPixelPositionAccurate(vpos: vec2<f32>, transparentFlag: i32) -> vec3<f32> {
    // the neighbours are pixels of the full depth, not texels of the pass: at half its resolution a texel away is two
    // pixels, the one between skipped
    let texel = invDepthSize;
    let dx = vec2<f32>(texel.x, 0.0);
    // up, as in the GLSL program (uv has a top-left origin)
    let dy = vec2<f32>(0.0, -texel.y);

    // current pixel's depth and view space position
    let c = getDepth(vpos, transparentFlag);
    let viewSpacePos_c = viewPos(vpos, c);

    // depth values at 1 & 2 pixels offsets from current along the horizontal and vertical axes
    let H = vec4<f32>(
        getDepth(vpos - dx, transparentFlag),
        getDepth(vpos + dx, transparentFlag),
        getDepth(vpos - 2.0 * dx, transparentFlag),
        getDepth(vpos + 2.0 * dx, transparentFlag)
    );
    let V = vec4<f32>(
        getDepth(vpos - dy, transparentFlag),
        getDepth(vpos + dy, transparentFlag),
        getDepth(vpos - 2.0 * dy, transparentFlag),
        getDepth(vpos + 2.0 * dy, transparentFlag)
    );

    // view space positions at 1 pixel offsets in each major direction
    let viewSpacePos_l = viewPos(vpos - dx, H.x);
    let viewSpacePos_r = viewPos(vpos + dx, H.y);
    let viewSpacePos_d = viewPos(vpos - dy, V.x);
    let viewSpacePos_u = viewPos(vpos + dy, V.y);

    let l = viewSpacePos_c - viewSpacePos_l;
    let r = viewSpacePos_r - viewSpacePos_c;
    let d = viewSpacePos_c - viewSpacePos_d;
    let u = viewSpacePos_u - viewSpacePos_c;

    // current pixel's depth difference from slope of offset depth samples (non-linear depth values)
    // a side whose neighbour is no surface (the background, or what the near plane clips: its depth the plane's) is the
    // last choice, of two such the same one: their difference is not a slope, and which is the smaller changes with
    // the far plane (the background's depth is 0 whatever it is)
    let clip = vec2<f32>(nearClipDepth);
    let none = vec2<f32>(4.0);
    // (one two pixels away that is no surface: not extrapolated from, the pixel's own depth in its place)
    let hFar = select(H.zw, vec2<f32>(c), (H.zw == vec2<f32>(0.0)) | (H.zw >= clip));
    let vFar = select(V.zw, vec2<f32>(c), (V.zw == vec2<f32>(0.0)) | (V.zw >= clip));
    let he = select(abs((2.0 * H.xy - hFar) - c), none, (H.xy == vec2<f32>(0.0)) | (H.xy >= clip));
    let ve = select(abs((2.0 * V.xy - vFar) - c), none, (V.xy == vec2<f32>(0.0)) | (V.xy >= clip));

    // horizontal and vertical diff with the smallest depth difference from slopes
    let hDeriv = select(r, l, he.x < he.y);
    let vDeriv = select(u, d, ve.x < ve.y);

    return normalize(cross(hDeriv, vDeriv));
}

fn getPixelSize(coords: vec2<f32>, depth: f32) -> f32 {
    let viewPos0 = viewPos(coords, depth);
    let viewPos1 = viewPos(coords + vec2<f32>(1.0, 0.0) / uObject.uTexSize, depth);
    return distance(viewPos0, viewPos1);
}

/** Window uv (top-left origin) of a view space position */
fn projectToWindow(p: vec3<f32>) -> vec2<f32> {
    let offset = uObject.uProjection * vec4<f32>(p, 1.0);
    return clampToBounds((offset.xy / offset.w) * vec2<f32>(0.5, -0.5) + 0.5);
}

// the view z of the surface read for a sample as it would be at the sample (x), and as read (y): the depth is read at
// its texel's centre, up to half a texel off the sample, where a surface of the pixel's slope (\`planeGradient\`: its tangent plane's z by
// x and y) is nearer or farther by that slope. Without it a flat surface occludes itself once a pixel is about 1 Å.
// A level's texel is read up to half of it off the sample, many pixels and as likely another surface: \`levelGradient\`,
// the plane at most 45° (steeper, the occlusion follows where the level's cells lie: a tile's edge, an image's size)
fn surfaceZAtSample(readCoords: vec2<f32>, depth: f32, sampleViewPos: vec3<f32>, planeGradient: vec2<f32>) -> vec2<f32> {
    let p = viewPos(readCoords, depth);
    return vec2<f32>(p.z - dot(planeGradient, p.xy - sampleViewPos.xy), p.z);
}

/** occlusion of a sample, from opaque and (with dIncludeTransparent) transparent depth */
fn sampleOcclusion(sampleViewPos: vec3<f32>, coords: vec2<f32>, selfCoords: vec2<f32>, selfViewZ: f32, radius: f32, pixelGradient: vec2<f32>, levelGradient: vec2<f32>) -> f32 {
    var sampleOcc = 0.0;
    let level = getSampleLevel(coords, selfCoords);
    let planeGradient = select(pixelGradient, levelGradient, level > 0);
    #if defined(dIllumination)
        if (uObject.uTransparencyFlag == 1) {
    #endif
            let read = readSampleDepth(coords, level);
            if (!isBackground(read.z)) {
                let z = surfaceZAtSample(read.xy, read.z, sampleViewPos, planeGradient);
                sampleOcc = step(sampleViewPos.z + uObject.uSampleBias, z.x) * smootherstep(0.0, 1.0, radius / abs(selfViewZ - z.y));
            }
    #if defined(dIllumination)
        }
    #endif
    #if defined(dIncludeTransparent)
        let readTransparent = readSampleDepthTransparentWithAlpha(coords, level);
        if (!isBackground(readTransparent.z)) {
            let z = surfaceZAtSample(readTransparent.xy, readTransparent.z, sampleViewPos, planeGradient);
            sampleOcc = max(sampleOcc, step(sampleViewPos.z + uObject.uSampleBias, z.x) * smootherstep(0.0, 1.0, radius / abs(selfViewZ - z.y)) * readTransparent.w);
        }
    #endif
    return sampleOcc;
}

@fragment
fn fragmentMain(in: VertexOutput) -> @location(0) vec4<f32> {
    // the sizes the samples' reads share, once a fragment
    depthSize = uObject.uTexSize / (2.0 * uObject.uSampleShift + 1.0);
    invDepthSize = 1.0 / depthSize;
    nearClipDepth = getSsaoNearClipDepth(uObject.uProjection, uObject.uNear, uObject.uFar);
    invTexSize = 1.0 / uObject.uTexSize;
    // at the center of a full-resolution pixel (uSampleShift)
    let selfCoords = (in.position.xy + uObject.uSampleShift) / uObject.uTexSize;
    let selfDepth = getDepth(selfCoords, uObject.uTransparencyFlag);
    if (isBackground(selfDepth)) {
        return vec4<f32>(1.0, 0.0, 0.0, 0.0);
    }

    let selfViewNormal = viewNormalAtPixelPositionAccurate(selfCoords, uObject.uTransparencyFlag);
    let selfViewPos = viewPos(selfCoords, selfDepth);
    // the view z for the blur and the upsampling, linear in 24 bits (\`packSsaoViewZ\`): a constant view z precision,
    // unlike the window depth
    let selfPackedDepth = packSsaoViewZ(selfViewPos.z, uObject.uNear, uObject.uFar, selfDepth >= nearClipDepth);

    // the pattern of the GLSL program, from pixels with a bottom-left origin, the frame's (uFrameOffset: a tile of an
    // image's offset in it)
    let randomVec = vec3<f32>(getKernelRotation(vec2<f32>(in.position.x, ceil(uObject.uTexSize.y) - in.position.y) + uObject.uFrameOffset), 0.0);
    // a normal along the kernel's direction (both in the screen plane) leaves no tangent: the one across them
    let across = randomVec - selfViewNormal * dot(randomVec, selfViewNormal);
    let tangent = normalize(select(across, cross(selfViewNormal, vec3<f32>(0.0, 0.0, 1.0)), dot(across, across) < 1e-8));
    let bitangent = cross(selfViewNormal, tangent);
    let TBN = mat3x3<f32>(tangent, bitangent, selfViewNormal);

    // the tangent plane's z by x and y, at most 8 (83°): past it a pixel's normal is not its surface's
    let gradient = -selfViewNormal.xy / max(selfViewNormal.z, 1e-6);
    let steepness = max(length(gradient), 1e-6);
    let planeGradient = gradient * min(1.0, 8.0 / steepness);
    let levelGradient = gradient * min(1.0, 1.0 / steepness);

    var occlusion = 0.0;
    #if defined(dMultiScale)
        // the levels are radii of a lattice, \`uBaseRadius * 2^(k * uSpacing)\` for any integer k; the \`oLevels\` from
        // the first whose size on screen (CSS pixels) is at least \`uNearThreshold\` run, each faded in and out over an
        // octave at the ends of [\`uNearThreshold\`, \`uFarThreshold\`]: continuous with the distance, at any distance
        let pixelSize = getPixelSize(selfCoords, selfDepth) * uObject.uPixelScale;
        let firstLevel = ceil(log2(uObject.uNearThreshold * pixelSize / uObject.uBaseRadius) / uObject.uSpacing);
        for (var l = 0; l < oLevels; l++) {
            let radius = uObject.uBaseRadius * exp2((firstLevel + f32(l)) * uObject.uSpacing);
            let levelPixels = radius / pixelSize;
            let weight = smoothstep(uObject.uNearThreshold, 2.0 * uObject.uNearThreshold, levelPixels) * (1.0 - smoothstep(0.5 * uObject.uFarThreshold, uObject.uFarThreshold, levelPixels));
            if (weight <= 0.0) {
                continue;
            }
            var levelOcclusion = 0.0;
            for (var i = 0; i < oNSamples; i++) {
                let sampleViewPos = selfViewPos + (TBN * uObject.uSamples[i]) * radius;
                let coords = projectToWindow(sampleViewPos);
                levelOcclusion += sampleOcclusion(sampleViewPos, coords, selfCoords, selfViewPos.z, radius, planeGradient, levelGradient);
            }
            levelOcclusion /= f32(oNSamples);
            occlusion = max(occlusion, weight * levelOcclusion);
        }
    #else
        for (var i = 0; i < oNSamples; i++) {
            let sampleViewPos = selfViewPos + (TBN * uObject.uSamples[i]) * uObject.uRadius;
            let coords = projectToWindow(sampleViewPos);
            occlusion += sampleOcclusion(sampleViewPos, coords, selfCoords, selfViewPos.z, uObject.uRadius, planeGradient, levelGradient);
        }
        occlusion /= f32(oNSamples);
    #endif
    occlusion = 1.0 - (uObject.uBias * occlusion);

    return vec4<f32>(clamp(occlusion, 0.01, 1.0), selfPackedDepth);
}
`;

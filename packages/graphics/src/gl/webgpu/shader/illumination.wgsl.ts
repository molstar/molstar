/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author Alexander Rose <alexander.rose@weirdbyte.de>
 * @author Gianluca Tomasello <giagitom@gmail.com>
 * @author David Sehnal <david.sehnal@gmail.com>
 */

import { depth_wgsl } from './chunks/depth.wgsl.js';
import { dither_wgsl } from './chunks/dither.wgsl.js';
import { environment_light_wgsl } from './chunks/environment-light.wgsl.js';
import { occluder_grid_wgsl } from './chunks/occluder-grid.wgsl.js';
import { packing_wgsl } from './chunks/packing.wgsl.js';
import { quad_vert_wgsl, texture_read_wgsl } from './chunks/quad.wgsl.js';
import { outline_read_wgsl, pack_2x4_wgsl } from './outlines.wgsl.js';
import type { DefineLookup } from '../../renderable/schema.js';

const TraceTextures = ['tColor', 'tNormal', 'tThickness', 'tDepth'];
/** the tracing input of the image's frame (`FrameContext.trace`): a ray past the tile reads it */
const ContextTextures = ['tContextDepth', 'tContextThickness', 'tContextColor', 'tContextNormal'];

/**
 * Screen space path tracing of the opaque scene, blended into the average of the previous frames (the pass's blend
 * constant, see `TracingPass`): the light on each pixel's surface, the compose joins it with the surface; the random
 * numbers are seeded with the GL fragment coordinates, so that the noise matches WebGL
 *
 * parts adapted from
 * - https://blog.demofox.org/2020/05/25/casual-shadertoy-path-tracing-1-basic-camera-diffuse-emissive/
 * - https://github.com/0beqz/realism-effects/blob/v2-debug/src/ssgi/shader/ssgi.frag
 */
export const trace_wgsl = /* wgsl */ `
${depth_wgsl}
${dither_wgsl}
${packing_wgsl}
${quad_vert_wgsl}
${TraceTextures.map(texture_read_wgsl).join('\n')}
${environment_light_wgsl('uObject')}
#if defined(dDensityGrid)
    ${occluder_grid_wgsl}
#endif
#if defined(dShadowEnable)
    ${texture_read_wgsl('tShaded')}
#endif
#if defined(dFrameContext)
    ${ContextTextures.map(texture_read_wgsl).join('\n')}
#endif

override oLightCount: i32 = 0;
override oBounces: i32 = 4;

const TWO_PI = 6.28318530718;

// after a hit, it moves the ray this far along the normal away from a surface.
// Helps prevent incorrect intersections when rays bounce off of objects.
const RayPosNormalNudge = 0.0001;

// \`MaxRangeLevel\` of \`TraceRanges\`
const MaxRangeLevel = 10;
// the most stretches of a ray (\`rayMarch\`)
const MaxStretches = 24;
// how much denser the grid is taken to be for a ray (\`getHiddenDensity\`): its density is that of molecules spread evenly
// over a cell, but they stand close, and a ray starts at one (\`effects.md §4\`)
const HiddenDensity = 3.0;

// https://www.pcg-random.org/
// https://jcgt.org/published/0009/03/02/
fn pcg(seed: ptr<function, u32>) -> u32 {
    *seed = *seed * 747796405u + 2891336453u;
    let word = ((*seed >> ((*seed >> 28u) + 4u)) ^ *seed) * 277803737u;
    return (word >> 22u) ^ word;
}

fn randomFloat(state: ptr<function, u32>) -> f32 {
    return f32(pcg(state)) / 4294967296.0;
}

// the point of the unit sphere at \`u\`, both from 0 to 1
fn unitVector(u: vec2<f32>) -> vec3<f32> {
    let z = u.x * 2.0 - 1.0;
    let a = u.y * TWO_PI;
    let r = sqrt(1.0 - z * z);
    let x = r * cos(a);
    let y = r * sin(a);
    return vec3<f32>(x, y, z);
}

/** the optical depth of hidden space a ray gets through, by chance: 1 on average */
fn getHiddenReach(state: ptr<function, u32>) -> f32 {
    if (uObject.uFrontThickness == 0.0) {
        return 0.0;
    }
    return -log(max(randomFloat(state), 1e-6));
}

fn randomUnitVector(state: ptr<function, u32>) -> vec3<f32> {
    let u = randomFloat(state);
    return unitVector(vec2<f32>(u, randomFloat(state)));
}

// For the \`index\`th ray of the frame at \`pixel\`. All of a pixel's rays are evenly spread, however many: a sequence
// (\`RayStep\` of the tracing pass, uSpreadOffset where the frame's rays begin in it) from a start that is evenly spread
// over the pixels around, whose light the denoiser averages
fn spreadUnitVector(pixel: vec2<f32>, index: i32) -> vec3<f32> {
    let start = vec2<f32>(ditherNoise(pixel), ditherNoise(pixel.yx));
    return unitVector(fract(start + uObject.uSpreadOffset + f32(index) * vec2<f32>(0.7548776662, 0.5698402910)));
}

struct RayHitInfo {
    missed: bool,
    position: vec3<f32>,
    normal: vec3<f32>,
    // of its tangent plane (\`getSlope\`)
    slope: vec2<f32>,
    color: vec3<f32>,
    emissive: vec3<f32>,
};

//

// inset by half a texel to avoid sampling texels outside the viewport
fn clampToBounds(coords: vec2<f32>) -> vec2<f32> {
    let halfTexel = 0.5 / uObject.uTexSize;
    return clamp(coords, uObject.uBounds.xy + halfTexel, uObject.uBounds.zw - halfTexel);
}

#if defined(dFrameContext)
    // an image with its frame's context (\`FrameContext\`): a ray past the tile reads its tracing input, within the
    // frame and its guard band (\`uReadBounds\`)
    fn clampToRead(coords: vec2<f32>) -> vec2<f32> {
        let halfTexel = 0.5 / uObject.uTexSize;
        return clamp(coords, uObject.uReadBounds.xy + halfTexel, uObject.uReadBounds.zw - halfTexel);
    }

    fn inTile(c: vec2<f32>) -> bool {
        return all(c >= uObject.uBounds.xy) && all(c <= uObject.uBounds.zw);
    }

    // the frame's uv mapped to the context's (\`uContextUv\`)
    fn contextUv(c: vec2<f32>) -> vec2<f32> {
        let f = uObject.uFrameBounds;
        return (c - f.xy) / (f.zw - f.xy) * uObject.uContextUv.xy + uObject.uContextUv.zw;
    }

    fn getDepth(coords: vec2<f32>) -> f32 {
        if (inTile(coords)) {
            return read_tDepth(clampToBounds(coords)).r;
        }
        #if defined(dPackedContextDepth)
            return unpackRGBAToDepth(read_tContextDepth(contextUv(coords)));
        #else
            return read_tContextDepth(contextUv(coords)).r;
        #endif
    }

    fn getThickness(coords: vec2<f32>) -> f32 {
        if (inTile(coords)) {
            return unpackRGBAToDepth(read_tThickness(clampToBounds(coords)));
        }
        return unpackRGBAToDepth(read_tContextThickness(contextUv(coords)));
    }

    fn getColor(coords: vec2<f32>) -> vec4<f32> {
        if (inTile(coords)) {
            return read_tColor(coords);
        }
        return read_tContextColor(contextUv(coords));
    }

    fn getNormal(coords: vec2<f32>) -> vec4<f32> {
        if (inTile(coords)) {
            return read_tNormal(coords);
        }
        return read_tContextNormal(contextUv(coords));
    }

    // the centre of the texel \`getDepth\` reads at \`coords\`, past the tile the context's
    fn depthTexel(coords: vec2<f32>) -> vec2<f32> {
        if (inTile(coords)) {
            return (floor(coords * uObject.uTexSize) + 0.5) / uObject.uTexSize;
        }
        let center = (floor(contextUv(coords) * uObject.uContextSize) + 0.5) / uObject.uContextSize;
        let frame = (center - uObject.uContextUv.zw) / uObject.uContextUv.xy;
        return frame * (uObject.uFrameBounds.zw - uObject.uFrameBounds.xy) + uObject.uFrameBounds.xy;
    }
#else
    fn clampToRead(coords: vec2<f32>) -> vec2<f32> {
        return clampToBounds(coords);
    }

    fn getDepth(coords: vec2<f32>) -> f32 {
        return read_tDepth(clampToBounds(coords)).r;
    }

    fn getThickness(coords: vec2<f32>) -> f32 {
        return unpackRGBAToDepth(read_tThickness(clampToBounds(coords)));
    }

    fn getColor(coords: vec2<f32>) -> vec4<f32> {
        return read_tColor(coords);
    }

    fn getNormal(coords: vec2<f32>) -> vec4<f32> {
        return read_tNormal(coords);
    }

    // the centre of the texel \`getDepth\` reads at \`coords\`
    fn depthTexel(coords: vec2<f32>) -> vec2<f32> {
        return (floor(coords * uObject.uTexSize) + 0.5) / uObject.uTexSize;
    }
#endif

fn isBackground(depth: f32) -> bool {
    return depth == 0.0;
}

fn getViewZ(depth: f32) -> f32 {
    #if dOrthographic == 1
        return orthographicDepthToViewZ(depth, uObject.uNear, uObject.uFar);
    #else
        return perspectiveDepthToViewZ(depth, uObject.uNear, uObject.uFar);
    #endif
}

// how dense the hidden space around the view space \`position\` is taken to be (1/Å), by the grid; without one it is not
// compiled: in every call of \`rayMarch\` it is more than half of the program's compile time
fn getHiddenDensity(position: vec3<f32>) -> f32 {
    #if defined(dDensityGrid)
    // what its objects do not draw blocks nothing: by distance, or cut away
    if (-position.z < uObject.uGridRange.x || -position.z > uObject.uGridRange.y) {
        return 0.0;
    }
    let p = (uObject.uGridTransform * vec4<f32>(position, 1.0)).xyz;
    if (any(p < uObject.uGridMin) || any(p > uObject.uGridMax) || (uObject.uClipCount > 0 && clipTest(p, 0))) {
        return 0.0;
    }
    // between the centers of the cells
    let g = (p - uObject.uGridMin) / (uObject.uGridMax - uObject.uGridMin) * uObject.uGridDims - 0.5;
    let first = floor(g);
    let f = g - first;
    let last = vec3<i32>(uObject.uGridDims) - 1;
    var density = 0.0;
    for (var i = 0; i < 8; i++) {
        let corner = vec3<i32>(i & 1, (i >> 1u) & 1, i >> 2u);
        let w = select(1.0 - f, f, corner == vec3<i32>(1));
        density += w.x * w.y * w.z * gridDensity(clamp(vec3<i32>(first) + corner, vec3<i32>(0), last));
    }
    return density * HiddenDensity;
    #else
        return 0.0;
    #endif
}

// how far behind its front, at view \`z\`, the back of the surface read at \`coords\` is taken to be (\`TraceRanges\` has the same)
fn getSurfaceThickness(coords: vec2<f32>, z: f32) -> f32 {
    if (uObject.uFrontThickness > 0.0) {
        return max(uObject.uMinThickness, uObject.uFrontThickness * getColor(coords).a);
    }
    #if defined(dThicknessMode_auto)
        return max(uObject.uMinThickness, (z - getViewZ(getThickness(coords))) * uObject.uThicknessFactor * getColor(coords).a);
    #else
        return uObject.uThickness;
    #endif
}

fn viewSpaceToScreenSpace(position: vec3<f32>) -> vec2<f32> {
    let projectedCoord = uObject.uProjection * vec4<f32>(position, 1.0);
    // NDC to window uv (top-left origin)
    return (projectedCoord.xy / projectedCoord.w) * vec2<f32>(0.5, -0.5) + 0.5;
}

// how large a pixel is at \`position\`
fn getPixelSize(position: vec3<f32>) -> f32 {
    let projectedCoord = uObject.uProjection * vec4<f32>(position, 1.0);
    // window coordinates (depth already in [0, 1])
    let screenCoord = vec3<f32>((projectedCoord.xy / projectedCoord.w) * vec2<f32>(0.5, -0.5) + 0.5, projectedCoord.z / projectedCoord.w);
    let adjacentPosition = screenSpaceToViewSpace(vec3<f32>(screenCoord.xy + vec2<f32>(1.0 / uObject.uTexSize.x, 0.0), screenCoord.z), uObject.uInvProjection);
    return max(distance(position, adjacentPosition), 0.01);
}

// the slope of a surface's tangent plane on screen: its view space z by uv, with a perspective at a distance of 1. At
// most 8 by x and y: the texels around a pixel of a steeper surface are as likely another's
fn getSlope(position: vec3<f32>, normal: vec3<f32>) -> vec2<f32> {
    #if dOrthographic == 1
        let facing = normal.z;
    #else
        let facing = dot(normal, position) / position.z;
    #endif
    let slope = -normal.xy / max(facing, max(length(normal.xy) / 8.0, 1e-6));
    return slope * vec2<f32>(uObject.uInvProjection[0][0], uObject.uInvProjection[1][1]) * vec2<f32>(2.0, -2.0);
}

// where the surface is whose depth is read at \`coords\`
fn getTexelPosition(coords: vec2<f32>) -> vec3<f32> {
    return screenSpaceToViewSpace(vec3<f32>(depthTexel(coords), getDepth(coords)), uObject.uInvProjection);
}

// the slope of the surface whose depth is read at \`coords\`
fn getTexelSlope(coords: vec2<f32>) -> vec2<f32> {
    return getSlope(getTexelPosition(coords), -unpackRGBAToNormal(getNormal(coords)));
}

// how much nearer a surface of \`slope\` is at \`coords\`, at the ray's \`viewZ\`, than at the centre of the texel read there.
// A depth is that centre's, up to half a texel off the ray: without this a ray's first steps, shorter than a pixel, hit
// the surface they leave (\`effects.md §4\`)
fn getSlopeShift(slope: vec2<f32>, viewZ: f32, coords: vec2<f32>) -> f32 {
    let shift = dot(slope, coords - depthTexel(coords));
    #if dOrthographic == 1
        return shift;
    #else
        return shift * -viewZ;
    #endif
}

// brings together where a ray was last \`seen\` before a surface and where it was first \`hidden\` behind one
fn binarySearch(seen: ptr<function, vec3<f32>>, hidden: ptr<function, vec3<f32>>) {
    for (var i = 0; i < uObject.uRefineSteps; i++) {
        let middle = 0.5 * (*seen + *hidden);
        if (getViewZ(getDepth(clampToRead(viewSpaceToScreenSpace(middle)))) >= middle.z) {
            *hidden = middle;
        } else {
            *seen = middle;
        }
    }
}

// a ray: at \`t\` it is at \`origin + dir * t\`, projected to the xyw \`h + dh * t\`
struct Ray {
    origin: vec3<f32>,
    dir: vec3<f32>,
    h: vec3<f32>,
    dh: vec3<f32>,
};

// what a ray came to (\`rayMarch\`): whether nothing, where it was last looked at, the uv read there, how far on from the
// look before, how large a pixel is where it started, and whether it is still within a few pixels of there
struct Hit {
    missed: bool,
    position: vec3<f32>,
    coords: vec2<f32>,
    stride: f32,
    pixel: f32,
    near: bool,
    // in hidden space, by its density alone (\`getHiddenDensity\`)
    hidden: bool,
};

// where a ray is at \`t\`: the uv read there, its view z, \`t\`
fn getPoint(ray: Ray, t: f32) -> vec4<f32> {
    let h = ray.h + ray.dh * t;
    let coords = (h.xy / h.z) * vec2<f32>(0.5, -0.5) + 0.5;
    return vec4<f32>(clampToRead(coords), ray.origin.z + ray.dir.z * t, t);
}

// The nearest front and the farthest back in the two cells of \`ranges\` that \`a\` and \`b\` are in, as large as those are
// apart or larger: \`TraceRanges\` of a depth of \`size\` texels, \`a\` and \`b\` in its texels
fn getRange(ranges: texture_2d<f32>, size: vec2<i32>, a: vec2<f32>, b: vec2<f32>) -> vec2<f32> {
    let apart = abs(b - a);
    let needed = i32(ceil(log2(max(max(apart.x, apart.y), 2.0))));
    let level = min(needed, MaxRangeLevel);
    // (\`getOrigin\` of \`TraceRanges\`)
    let beside = vec2<i32>((size.x + 1) >> 1u, (size.y >> 1u) - (size.y >> u32(level - 1)) + level - 2);
    let origin = select(beside, vec2<i32>(0), level == 1);
    let i = (vec4<i32>(vec4<f32>(a, b)) >> vec4<u32>(u32(level))) + vec4<i32>(origin, origin);
    let c = textureLoad(ranges, i.xy, 0).xy;
    let d = textureLoad(ranges, i.zw, 0).xy;
    // (anything may be between them where no cells are as large)
    return select(vec2<f32>(max(c.x, d.x), min(c.y, d.y)), vec2<f32>(1e10, -1e10), needed > MaxRangeLevel);
}

// whether a ray may hit a surface between two of its points (\`getPoint\`)
fn mayHit(a: vec4<f32>, b: vec4<f32>, thickness: f32) -> bool {
    #if defined(dFrameContext)
        var range: vec2<f32>;
        if (inTile(a.xy) && inTile(b.xy)) {
            range = getRange(tRanges, vec2<i32>(uObject.uTexSize), a.xy * uObject.uTexSize, b.xy * uObject.uTexSize);
        } else {
            // (the context shows the tile's part of the frame too)
            let size = uObject.uContextSize;
            range = getRange(tContextRanges, vec2<i32>(size), contextUv(a.xy) * size, contextUv(b.xy) * size);
        }
    #else
        let range = getRange(tRanges, vec2<i32>(uObject.uTexSize), a.xy * uObject.uTexSize, b.xy * uObject.uTexSize);
    #endif
    // (with a grid anywhere behind a front)
    return b.w > a.w && min(a.z, b.z) <= range.x && (uObject.uFrontThickness > 0.0 || max(a.z, b.z) >= range.y - thickness);
}

// view z of the front and of the back of the surface read at \`coords\`, the farthest of two by two texels
fn getSurface(coords: vec2<f32>) -> vec2<f32> {
    #if defined(dFrameContext)
        // (the context's texels are as large already)
        if (!inTile(coords)) {
            let z = getViewZ(getDepth(coords));
            return vec2<f32>(z, z - getSurfaceThickness(coords, z));
        }
    #endif
    return textureLoad(tRanges, vec2<i32>(coords * uObject.uTexSize) >> vec2<u32>(1u), 0).zw;
}

// \`coords\`, or where its texel shows nothing that of the farthest surface of its two by two (\`getSurface\`)
fn getSurfaceTexel(coords: vec2<f32>) -> vec2<f32> {
    var texel = coords;
    var depth = getDepth(coords);
    if (isBackground(depth)) {
        let first = floor(coords * uObject.uTexSize * 0.5) * 2.0 + 0.5;
        for (var i = 0; i < 4; i++) {
            let other = clampToRead((first + vec2<f32>(f32(i & 1), f32(i >> 1u))) / uObject.uTexSize);
            let d = getDepth(other);
            if (!isBackground(d) && (isBackground(depth) || d < depth)) {
                texel = other;
                depth = d;
            }
        }
    }
    return texel;
}

// whether a ray at view \`z\` is in the \`surface\` read there, or came through its front by the last \`stride\` in z.
// \`leeway\`: how far behind the front it still counts as before it
fn isHit(surface: vec2<f32>, z: f32, leeway: f32, thickness: f32, stride: f32) -> bool {
    let behind = surface.x - z;
    return behind >= leeway && behind < max(select(surface.x - surface.y, thickness, thickness > 0.0), stride);
}

// The way of a ray beyond its first pixels, in stretches each longer than the one before: stretch \`i\` starts at
// \`first + scale * (growth ^ i - 1)\`, all end where the ray does
struct Way {
    first: f32,
    scale: f32,
    growth: f32,
    end: f32,
};

// The looks at a ray, shared evenly among the stretches that something may be hit in
struct Looks {
    // the stretches still to be looked at, a bit each
    left: u32,
    // how many of them were, where the last of those starts and how long it is
    count: f32,
    start: f32,
    size: f32,
};

// where to look at the ray after \`u\` of those stretches: more than at the look before, by one at most
fn getLook(looks: ptr<function, Looks>, way: Way, u: f32) -> f32 {
    if (u > (*looks).count) {
        let g = pow(way.growth, f32(firstTrailingBit((*looks).left)));
        (*looks).left &= (*looks).left - 1u;
        (*looks).count += 1.0;
        (*looks).start = way.first + way.scale * (g - 1.0);
        (*looks).size = min(way.scale * g * (way.growth - 1.0), way.end - (*looks).start);
    }
    return (*looks).start + (*looks).size * (u - (*looks).count + 1.0);
}

// What a ray hits (\`effects.md §4\`). It is looked at \`nearSteps\` times within its first pixels, once (4 of them on) or 3
// times (2, 4 and 8 on), where the surface it leaves is near (\`startSlope\`: \`getSlope\` of it), then \`steps\` times. For
// these its way is cut into stretches, and only those are looked at that may have a hit, by the cells they are in
// (\`mayHit\`): few looks find thin things far off. \`dive\`: how far beneath the surface, by the length of its way, the ray
// may be until it comes out (\`getDive\`). \`thickness\`: of every surface, 0 for its own. \`shift\`, 0 to 1: how much of the
// way to the next look each is moved. \`reach\`: \`getHiddenReach\`
fn rayMarch(origin: vec3<f32>, dir: vec3<f32>, startSlope: vec2<f32>, dive: f32, thickness: f32, shift: f32, nearSteps: i32, steps: i32, reach: f32) -> Hit {
    let ray = Ray(origin, dir, (uObject.uProjection * vec4<f32>(origin, 1.0)).xyw, (uObject.uProjection * vec4<f32>(dir, 0.0)).xyw);
    let pixel = getPixelSize(origin);
    // nothing is drawn past the near and the far plane: there the ray left the scene
    let end = select(-uObject.uNear - origin.z, uObject.uFar + origin.z, dir.z < 0.0) / max(abs(dir.z), 1e-6);
    var hit = Hit(true, origin, vec2<f32>(0.0), 0.0, pixel, false, false);
    // the optical depth of the hidden space passed
    var passed = 0.0;

    let start = viewSpaceToScreenSpace(origin);
    var t = 0.0;
    var leeway = dive;
    let first = pixel * select(2.0, 4.0, nearSteps == 1) * (1.0 + 0.5 * shift);
    for (var i = 0; i < nearSteps; i++) {
        hit.stride = first * exp2(f32(i)) - t;
        t += hit.stride;
        if (t > end) {
            return hit;
        }
        let point = getPoint(ray, t);
        hit.coords = point.xy;
        // more than a few pixels away the surface read is another
        hit.near = all(abs(point.xy - start) * uObject.uTexSize <= vec2<f32>(4.0));
        let z = getViewZ(getDepth(point.xy));
        var behind = z + getSlopeShift(select(vec2<f32>(0.0), startSlope, hit.near), point.z, point.xy) - point.z;
        if (behind >= 0.0) {
            let limit = max(select(getSurfaceThickness(point.xy, z), thickness, thickness > 0.0), abs(dir.z) * hit.stride);
            // nearer it may be another too, one that meets the ray's there: hit only if its own plane is as well
            if (hit.near && behind < limit) {
                behind = z + getSlopeShift(getTexelSlope(point.xy), point.z, point.xy) - point.z;
            }
            if (behind >= leeway * t && behind < limit) {
                hit.missed = false;
                break;
            }
            if (uObject.uFrontThickness > 0.0 && behind >= limit) {
                passed += getHiddenDensity(origin + dir * t) * hit.stride;
                if (passed > reach) {
                    hit.missed = false;
                    hit.hidden = true;
                    break;
                }
            }
        }
        leeway = select(leeway, 0.0, behind < -pixel);
    }

    if (hit.missed) {
        // about three stretches for four looks. Two of each a turn: what a turn reads is waited for once
        let count = clamp(2 * ((3 * steps + 4) / 8), 2, MaxStretches);
        let scale = pixel * 16.0;
        let growth = pow(1.0 + min(uObject.uRayDistance, uObject.uFar - uObject.uNear) / scale, 1.0 / f32(count));
        let way = Way(t, scale, growth, end);
        var looks = Looks(0u, 0.0, 0.0, 0.0);
        var size = scale * (growth - 1.0);
        var a = getPoint(ray, t);
        for (var i = 0; i < count; i += 2) {
            let b = getPoint(ray, min(a.w + size, end));
            let c = getPoint(ray, min(b.w + size * growth, end));
            looks.left |= (select(0u, 1u, mayHit(a, b, thickness)) | select(0u, 2u, mayHit(b, c, thickness))) << u32(i);
            a = c;
            size *= growth * growth;
        }
        if (looks.left == 0u) {
            return hit;
        }

        // (a little less: the last look is not past the last stretch, however it is rounded)
        let share = f32(countOneBits(looks.left)) / (f32(2 * ((steps + 1) / 2)) + 0.01);
        for (var i = 1; i <= steps; i += 2) {
            let a = getPoint(ray, getLook(&looks, way, (f32(i) - shift) * share));
            let strideA = looks.size * share;
            let b = getPoint(ray, getLook(&looks, way, (f32(i + 1) - shift) * share));
            let strideB = looks.size * share;
            let surfaceA = getSurface(a.xy);
            let surfaceB = getSurface(b.xy);
            let isA = isHit(surfaceA, a.z, leeway * a.w, thickness, abs(dir.z) * strideA);
            // behind a front, past what the ray may dive beneath its own
            let isBehindA = surfaceA.x - a.z > leeway * a.w;
            leeway = select(leeway, 0.0, surfaceA.x < a.z - pixel);
            let isB = isHit(surfaceB, b.z, leeway * b.w, thickness, abs(dir.z) * strideB);
            let isBehindB = surfaceB.x - b.z > leeway * b.w;
            leeway = select(leeway, 0.0, surfaceB.x < b.z - pixel);
            if (isA || isB) {
                hit.missed = false;
                hit.near = false;
                hit.stride = select(strideB, strideA, isA);
                t = select(b.w, a.w, isA);
                hit.coords = select(b.xy, a.xy, isA);
                break;
            }
            // and by more than the front reaches back: blocked by what is likely there
            if (uObject.uFrontThickness > 0.0) {
                if (isBehindA) {
                    passed += getHiddenDensity(origin + dir * a.w) * strideA;
                }
                let inA = passed > reach;
                if (!inA && isBehindB) {
                    passed += getHiddenDensity(origin + dir * b.w) * strideB;
                }
                if (passed > reach) {
                    hit.missed = false;
                    hit.near = false;
                    hit.hidden = true;
                    hit.stride = select(strideB, strideA, inA);
                    t = select(b.w, a.w, inA);
                    hit.coords = select(b.xy, a.xy, inA);
                    break;
                }
            }
        }
    }

    hit.position = origin + dir * t;
    return hit;
}

//

// what a ray from a surface of \`slope\` hits; one that was \`bounced\` before counts for less and is looked at less
fn trace(rayPos: vec3<f32>, rayDir: vec3<f32>, slope: vec2<f32>, bounced: bool, reach: f32) -> RayHitInfo {
    var hit: Hit;
    if (bounced) {
        hit = rayMarch(rayPos, rayDir, slope, 0.0, 0.0, 0.0, 1, max(uObject.uSteps / 5, 6), reach);
    } else {
        hit = rayMarch(rayPos, rayDir, slope, 0.0, 0.0, 0.0, 3, uObject.uSteps, reach);
    }

    // it went behind a surface between the last two looks
    var hidden = hit.position;
    var seen = hidden - rayDir * hit.stride;
    var coords = hit.coords;
    if (!hit.missed && !hit.near && !hit.hidden) {
        binarySearch(&seen, &hidden);
        coords = clampToRead(viewSpaceToScreenSpace(hidden));
    }
    // (the look read a surface beside)
    if (!hit.missed && isBackground(getDepth(coords))) {
        coords = getSurfaceTexel(hit.coords);
    }

    var hitInfo: RayHitInfo;
    hitInfo.missed = hit.missed;
    let normal = getNormal(coords);
    let color = getColor(coords);
    hitInfo.position = getTexelPosition(coords);
    hitInfo.normal = -unpackRGBAToNormal(normal);
    hitInfo.slope = getSlope(hitInfo.position, hitInfo.normal);
    // its back or far behind its front, a side that is not drawn: a wall where the ray went behind it (\`effects.md §4\`)
    let depth = getDepth(coords);
    let behind = getViewZ(depth) + getSlopeShift(hitInfo.slope, hidden.z, coords) - hidden.z;
    let isWall = hit.hidden || behind > hit.pixel + distance(seen, hidden) || dot(hitInfo.normal, rayDir) > 0.0;
    if (isWall) {
        hitInfo.normal = normalize(vec3<f32>(-rayDir.xy, 0.0625));
        hitInfo.slope = vec2<f32>(0.0);
    }
    // goes on from where it was, beside an outline that is not at the texel
    if (isWall || !hit.near) {
        hitInfo.position = seen;
    }
    hitInfo.color = color.rgb;
    // (onto others twice what it shows itself: a stronger glow around it; what is hidden is another, of no known glow)
    hitInfo.emissive = select(color.rgb * normal.a * 2.0, vec3<f32>(0.0), hit.hidden);

    // the background is no surface, whatever color it is cleared to
    if (isBackground(depth)) {
        hitInfo.missed = true;
    }
    return hitInfo;
}

/** uv of the fragment (top-left origin) */
var<private> fragCoords: vec2<f32>;

// from \`position\`, the pixel's, along its surface by \`offset\` in uv: to the pixel there or from the one opposite, by
// which is more along the surface of \`normal\` (past an edge there is another)
fn getFacetSide(position: vec3<f32>, normal: vec3<f32>, offset: vec2<f32>) -> vec3<f32> {
    let next = getTexelPosition(clampToRead(fragCoords + offset)) - position;
    let last = position - getTexelPosition(clampToRead(fragCoords - offset));
    // (at the border there is but one)
    let isNext = all(last == vec3<f32>(0.0)) || (abs(dot(next, normal)) < abs(dot(last, normal)) && any(next != vec3<f32>(0.0)));
    return select(last, next, isNext);
}

// The normal of the flat facet that the pixel shows of its surface, a mesh coarser than its smooth \`normal\`s: by the
// depths around, or \`normal\` where they are of other surfaces
fn getFacetNormal(position: vec3<f32>, normal: vec3<f32>) -> vec3<f32> {
    let x = getFacetSide(position, normal, vec2<f32>(1.0 / uObject.uTexSize.x, 0.0));
    let y = getFacetSide(position, normal, vec2<f32>(0.0, 1.0 / uObject.uTexSize.y));
    let facet = cross(x, y);
    let facing = dot(facet, normal);
    if (abs(facing) <= 0.7 * length(facet)) {
        return normal;
    }
    return normalize(facet) * sign(facing);
}

// \`dir\`, off the surface of \`normal\` by some degrees at least: the depths are too coarse for less
fn liftOff(dir: vec3<f32>, normal: vec3<f32>) -> vec3<f32> {
    return dir + max(0.1 - dot(dir, normal), 0.0) * normal;
}

// How far a ray of \`dir\` dives beneath the \`facet\` it leaves at \`position\`, as view z by the length of its way: off the
// smooth surface it may still run into the flat facets of a coarse mesh, and comes out where the next turn its way
fn getDive(position: vec3<f32>, facet: vec3<f32>, dir: vec3<f32>) -> f32 {
    #if dOrthographic == 1
        let facing = abs(facet.z);
    #else
        let facing = abs(dot(facet, normalize(position)));
    #endif
    return max(0.1 - dot(facet, dir), 0.0) / max(facing, 0.125);
}

// The ambient light a surface gets where nothing is before it: of the room around the scene where there is one
fn getAmbientLight(normal: vec3<f32>) -> vec3<f32> {
    #if defined(dEnvironment_diffuse)
        return uObject.uAmbientColor * environmentLight(normal);
    #else
        return uObject.uAmbientColor;
    #endif
}

#if defined(dShadowEnable)
    fn luminance(c: vec3<f32>) -> f32 {
        return dot(c, vec3<f32>(0.2125, 0.7154, 0.0721));
    }

    // The share of its shading that the lights' shadows leave the pixel's \`surface\`, by color: of each light what a ray to
    // it, off by \`unitVector\` times the softness, does not find hidden. More than 1 where it is lit brighter than its
    // shading shows, which is cut off (at 0.99, with the exposure at 1): a shadow takes of that first. \`ambientPart\`: the
    // ambient light's part of the shading, by luminance (the shaded input's alpha); \`ambientShare\`: its share by color
    fn getShadowShare(surface: RayHitInfo, facet: vec3<f32>, ambientPart: f32, unitVector: vec3<f32>, rngState: ptr<function, u32>, ambientShare: ptr<function, vec3<f32>>) -> vec3<f32> {
        var irradiance = vec3<f32>(0.0);
        var hidden = vec3<f32>(0.0);
        for (var i = 0; i < oLightCount; i++) {
            let light = saturate(dot(surface.normal, -uObject.uLightDirection[i])) * uObject.uLightColor[i];
            irradiance += light;
            if (any(light > vec3<f32>(0.0))) {
                // (how the surface faces the light is in its shading)
                let dir = liftOff(-uObject.uLightDirection[i] + unitVector * uObject.uShadowSoftness, surface.normal);
                let dive = getDive(surface.position, facet, dir);
                let start = surface.position + surface.normal * RayPosNormalNudge;
                // (the rays to a light run alike: by the same looks all of them miss the same thin things)
                let shift = 0.99 * randomFloat(rngState);
                if (!rayMarch(start, dir, surface.slope, dive, uObject.uShadowThickness, shift, 3, uObject.uSteps, getHiddenReach(rngState)).missed) {
                    hidden += light;
                }
            }
        }
        // the lights' part has their color, scaled to be the rest of the shading (its gloss, no diffuse light of a metal)
        let color = max(surface.color, vec3<f32>(1.0 / 255.0));
        let ambientLight = getAmbientLight(surface.normal);
        let ambient = ambientPart * ambientLight;
        let lights = (1.0 - ambientPart) * irradiance * (luminance(color * ambientLight) / max(luminance(color * irradiance), 1e-6));
        let part = ambient / max(ambient + lights, vec3<f32>(1e-6));
        // (without ambient light its part does not tell)
        let lit = color * select(irradiance, (ambient + lights) / max(ambientPart, 1e-6), ambientPart > 0.0);
        let all = max(lit / min(0.99, 1.0 / uObject.uExposure), vec3<f32>(1.0));
        *ambientShare = all * part;
        return all * (1.0 - (1.0 - part) * hidden / max(irradiance, vec3<f32>(1e-6)));
    }
#endif

// The light a ray brings to the pixel's surface, before the surface's color (\`effects.md §4\`): in alpha a share of how
// the surface is shaded, in rgb what other surfaces reflect and emit onto it. Of the shading the ray has to leave the
// scene for the ambient light's part, for the lights' they have to be in sight (\`dShadowEnable\`; else for all of it).
// \`surface\`: the pixel's own, \`facet\`: \`getFacetNormal\`'s, \`firstUnitVector\`: what the first bounce's direction is made
// of, the others' are random
fn lightForRay(surface: RayHitInfo, facet: vec3<f32>, firstUnitVector: vec3<f32>, rngState: ptr<function, u32>) -> vec4<f32> {
    var ret = vec4<f32>(0.0);

    // what is left of the shading, and what of it the ray has to leave the scene for
    var share = vec3<f32>(1.0);
    var ambientShare = vec3<f32>(1.0);
    #if defined(dShadowEnable)
        // (none of an unlit surface's shading is the lights')
        let shaded = read_tShaded(fragCoords);
        if (shaded.a < 1.0) {
            share = getShadowShare(surface, facet, shaded.a, firstUnitVector, rngState, &ambientShare);
        }
    #endif

    var throughput = vec3<f32>(1.0);
    // the color of the surface the ray leaves
    var albedo = surface.color;
    var rayPos = surface.position + surface.normal * RayPosNormalNudge;
    // new ray direction from normal oriented cosine weighted hemisphere sample
    var rayDir = normalize(liftOff(normalize(surface.normal + firstUnitVector), facet));

    var hitInfo = surface;

    for (var bounceIndex = 1; bounceIndex <= oBounces; bounceIndex++) {
        // shoot a ray out into the world
        let lastNormal = hitInfo.normal;
        let lastColor = hitInfo.color;
        hitInfo = trace(rayPos, rayDir, hitInfo.slope, bounceIndex > 1, getHiddenReach(rngState));

        // if the ray missed, we are done
        if (hitInfo.missed) {
            if (bounceIndex > 1) {
                var accIrradiance = getAmbientLight(lastNormal);
                for (var i = 0; i < oLightCount; i++) {
                    accIrradiance += saturate(dot(lastNormal, -uObject.uLightDirection[i])) * uObject.uLightColor[i];
                }
                ret += vec4<f32>(min(lastColor * accIrradiance, vec3<f32>(0.99)) * uObject.uExposure * throughput, 0.0);
            }
            break;
        }

        // update the colorMultiplier: the light found from here on is reflected by the surface the ray left
        if (bounceIndex > 1) {
            throughput *= albedo;
        } else {
            share -= ambientShare;
        }
        albedo = hitInfo.color;

        // add emissive light
        ret += vec4<f32>(hitInfo.emissive * uObject.uExposure * throughput, 0.0);

        // update the ray position
        rayPos = hitInfo.position + hitInfo.normal * RayPosNormalNudge;
        rayDir = normalize(hitInfo.normal + randomUnitVector(rngState));

        // Russian Roulette
        // As the throughput gets smaller, the ray is more likely to get terminated early.
        // Survivors have their value boosted to make up for fewer samples being in the average.
        // The pixel's color counts at least half: the light goes to the pixels around it as well (the denoiser)
        let weight = throughput * max(surface.color, vec3<f32>(0.5));
        let p = max(weight.r, max(weight.g, weight.b));
        // \`p\` is 0 off a black surface and \`randomFloat\` may return 0: \`1 / p\` would make the throughput NaN
        if (p <= 0.0 || randomFloat(rngState) >= p) {
            break;
        }

        // Add the energy we 'lose' by randomly terminating paths
        throughput *= 1.0 / p;
    }

    #if defined(dShadowEnable)
        share = min(share, vec3<f32>(1.0));
        // rgb: the tint of a colored light's shadow, no share of the shading
        let gray = dot(share, vec3<f32>(1.0 / 3.0));
        return ret + vec4<f32>((share - gray) * shaded.rgb / max(surface.color, vec3<f32>(1.0 / 255.0)), gray);
    #else
        return ret + vec4<f32>(vec3<f32>(0.0), share.r);
    #endif
}

@fragment
fn fragmentMain(in: VertexOutput) -> @location(0) vec4<f32> {
    // the target is as large as uTexSize, or has the first of each 2 x 2 pixels
    let isQuarter = uObject.uQuarter != 0u;
    let fragCoord = select(in.position.xy, floor(in.position.xy) * 2.0 + 0.5, isQuarter);
    fragCoords = fragCoord / uObject.uTexSize;
    let depth = getDepth(fragCoords);

    if (isBackground(depth)) {
        return vec4<f32>(0.0);
    }

    let position = screenSpaceToViewSpace(vec3<f32>(fragCoords, depth), uObject.uInvProjection);
    let normal = -unpackRGBAToNormal(read_tNormal(fragCoords));
    // no surface, left as it is shaded
    if (all(normal == vec3<f32>(0.0))) {
        return vec4<f32>(0.0, 0.0, 0.0, 1.0);
    }
    let facet = getFacetNormal(position, normal);
    let surface = RayHitInfo(false, position, normal, getSlope(position, facet), read_tColor(fragCoords).rgb, vec3<f32>(0.0));

    // initialize a random number state based on the frame's pixel (uFrameOffset: a tile of an image's offset in it)
    // and uFrameNo, the pixel with a bottom-left origin as the GLSL program's \`gl_FragCoord\` (the same random
    // sequences)
    let glFragCoord = vec2<f32>(fragCoord.x, uObject.uTexSize.y - fragCoord.y) + uObject.uFrameOffset;
    var rngState = (u32(glFragCoord.x) * 1973u + u32(glFragCoord.y) * 9277u + u32(uObject.uFrameNo) * 26699u) | 1u;

    // raytrace for this pixel
    var light = vec4<f32>(0.0);
    for (var index = 0; index < uObject.uRendersPerFrame; index++) {
        // (evenly over those traced: by their place among them)
        let firstUnitVector = spreadUnitVector(select(glFragCoord, floor(glFragCoord * 0.5) + 0.5, isQuarter), index);
        light += lightForRay(surface, facet, firstUnitVector, &rngState) / f32(uObject.uRendersPerFrame);
    }

    // blended into the running average with the frame's weight
    return light;
}
`;

/** The textures a variant of the compose pass reads through `read_<name>` (upsampled occlusion samples directly) */
function getComposeTextures(d: DefineLookup) {
  const blend = d('dBlendTransparency');
  const occlusion = d('dOcclusionEnable');
  const upsample = d('dOcclusionUpsample');
  const transparentDepth = d('dTransparentOutline') || occlusion || d('dBloomEnable');
  return [
    'tLight',
    'tColor',
    'tNormal',
    'tShaded',
    'tDepthOpaque',
    blend && 'tTransparentColor',
    blend && transparentDepth && 'tDepthTransparent',
    occlusion && !upsample && 'tSsaoDepth',
    blend && occlusion && !upsample && 'tSsaoDepthTransparent',
    d('dOutlineEnable') && 'tOutlines',
    d('dBloomEnable') && 'tBloom',
  ].filter((t): t is string => !!t);
}

/** `getDepthTransparent(coords)`: depth of the blended transparency, for the compose pass with it */
const depth_transparent_wgsl = /* wgsl */ `
fn getDepthTransparent(coords: vec2<f32>) -> f32 {
    #if defined(dTransparentOutline) || defined(dOcclusionEnable) || defined(dBloomEnable)
        return unpackRGBAToDepthWithAlpha(read_tDepthTransparent(coords)).x;
    #else
        return 0.0;
    #endif
}
`;

/**
 * Lights the opaque scene with the traced light and composes fog, occlusion, outlines, blended transparency and bloom
 * onto it. Depth textures are always available on WebGPU, so the opaque depth is never packed. The texture reads and
 * the outline helper are included by the variant's defines (`WgslProgram.source`).
 */
export const illumination_compose_wgsl = (d: DefineLookup) => /* wgsl */ `
${depth_wgsl}
${packing_wgsl}
${quad_vert_wgsl}
${getComposeTextures(d).map(texture_read_wgsl).join('\n')}
${d('dOutlineEnable') ? `${pack_2x4_wgsl}\n${outline_read_wgsl}` : ''}
${d('dBlendTransparency') ? depth_transparent_wgsl : ''}

fn getViewZ(depth: f32) -> f32 {
    #if dOrthographic == 1
        return orthographicDepthToViewZ(depth, uObject.uNear, uObject.uFar);
    #else
        return perspectiveDepthToViewZ(depth, uObject.uNear, uObject.uFar);
    #endif
}

fn isBackground(depth: f32) -> bool {
    // the far plane (depth is reversed), packed or raw
    return depth == 0.0;
}

${compose_fragment_wgsl}`;

const compose_fragment_wgsl = /* wgsl */ `
fn bloomDecode(x: vec3<f32>) -> vec3<f32> {
    return select(pow(x * 0.9478672986 + vec3<f32>(0.0521327014), vec3<f32>(2.4)), x * 0.0773993808, x <= vec3<f32>(0.04045));
}

// the bloom, blurred in display values, decoded to linear light (uBloomLinear): over the scene (its \`alpha\`) and a
// background composited beneath light added; over one left transparent (\`uBloomTransparent\`) a premultiplied glow,
// its colour decoded and premultiplied again by its cover (the output step's unpremultiply then gives back the display
// value, as without the linear colour space)
fn bloomFromDisplay(c: vec3<f32>, alpha: f32) -> vec3<f32> {
    if (uObject.uBloomLinear == 0u) {
        return c;
    }
    let x = max(c, vec3<f32>(0.0));
    if (uObject.uBloomTransparent == 0u) {
        return bloomDecode(x);
    }
    let a = min(max(x.r, max(x.g, x.b)), 1.0);
    let under = select(vec3<f32>(0.0), bloomDecode(x / max(a, 1e-6)) * a, a > 0.0);
    return mix(under, bloomDecode(x), clamp(alpha, 0.0, 1.0));
}

// the opaque scene as the traced light lights it (\`effects.md §4\`): the share that leaves the scene as it is shaded, what
// other surfaces reflect onto it in its color. What it emits is in its shading: that share takes of it too, what it
// takes comes back
fn getLit(coords: vec2<f32>) -> vec3<f32> {
    let light = read_tLight(coords);
    let emissive = read_tNormal(coords).a * uObject.uExposure;
    return light.a * read_tShaded(coords).rgb + (light.rgb + (1.0 - light.a) * emissive) * read_tColor(coords).rgb;
}

@fragment
fn fragmentMain(in: VertexOutput) -> @location(0) vec4<f32> {
    let coords = fragmentUv(in.position, uObject.uTexSize);
    let transparentBackground = uObject.uTransparentBackground != 0u;

    let opaqueDepth = read_tDepthOpaque(coords).r;
    var color = vec4<f32>(select(getLit(coords), read_tColor(coords).rgb, isBackground(opaqueDepth)), 1.0);
    let backgroundViewZ = 2.0 * uObject.uFar;
    let opaqueSelfViewZ = select(getViewZ(opaqueDepth), backgroundViewZ, isBackground(opaqueDepth));
    let fogFactor = smoothstep(uObject.uFogNear, uObject.uFogFar, abs(opaqueSelfViewZ));
    let fogAlpha = 1.0 - fogFactor;

    #if defined(dBlendTransparency)
        var blendTransparency = true;
        var transparentColor = read_tTransparentColor(coords);
        let transparentDepth = getDepthTransparent(coords);
    #endif

    var alpha = 1.0;
    if (!transparentBackground) {
        // mix opaque objects with background color
        color = vec4<f32>(mix(color.rgb, uObject.uFogColor, fogFactor), color.a);
    } else {
        // pre-multiplied alpha expected for transparent background
        alpha = fogAlpha;
        color = vec4<f32>(color.rgb * fogAlpha, color.a);
    }

    #if defined(dOcclusionEnable)
        if (!isBackground(opaqueDepth)) {
            #if defined(dOcclusionUpsample)
                let occlusionFactor = getSsaoUpsampled(tSsaoDepth, uObject.uOcclusionGridSize, coords, opaqueSelfViewZ, uObject.uNear, uObject.uFar);
            #else
                let occlusionFactor = unpackSsao(read_tSsaoDepth(coords));
            #endif
            if (!transparentBackground) {
                color = vec4<f32>(mix(mix(uObject.uOcclusionColor, uObject.uFogColor, fogFactor), color.rgb, occlusionFactor), color.a);
            } else {
                color = vec4<f32>(mix(uObject.uOcclusionColor * (1.0 - fogFactor), color.rgb, occlusionFactor), color.a);
            }
        }
        #if defined(dBlendTransparency)
            if (!isBackground(transparentDepth)) {
                let transparentFogFactor = smoothstep(uObject.uFogNear, uObject.uFogFar, abs(getViewZ(transparentDepth)));
                #if defined(dOcclusionUpsample)
                    let occlusionFactor = getSsaoUpsampled(tSsaoDepthTransparent, uObject.uOcclusionGridSize, coords, getViewZ(transparentDepth), uObject.uNear, uObject.uFar);
                #else
                    let occlusionFactor = unpackSsao(read_tSsaoDepthTransparent(coords));
                #endif
                transparentColor = vec4<f32>(mix(uObject.uOcclusionColor * (1.0 - transparentFogFactor), transparentColor.rgb, occlusionFactor), transparentColor.a);
            }
        #endif
    #endif

    #if defined(dOutlineEnable)
        let outline = getOutline(coords);

        if (outline.hasOpaque) {
            let outlineFogFactor = smoothstep(uObject.uFogNear, uObject.uFogFar, abs(getViewZ(outline.opaqueDepth)));
            if (!transparentBackground) {
                color = vec4<f32>(mix(uObject.uOutlineColor, uObject.uFogColor, outlineFogFactor), color.a);
            } else {
                alpha = 1.0 - outlineFogFactor;
                color = vec4<f32>(mix(uObject.uOutlineColor, vec3<f32>(0.0), outlineFogFactor), color.a);
            }
        }

        #if defined(dBlendTransparency)
            if (outline.hasTransparent) {
                if (outline.hasOpaque && outline.opaqueDepth > outline.transparentDepth) {
                    blendTransparency = false;
                } else {
                    let finalOutlineAlpha = clamp(outline.alpha * 2.0, 0.0, 1.0);
                    let outlineFogFactor = smoothstep(uObject.uFogNear, uObject.uFogFar, abs(getViewZ(outline.transparentDepth)));
                    let finalAlpha = max(transparentColor.a, finalOutlineAlpha * (1.0 - outlineFogFactor));
                    transparentColor = vec4<f32>(uObject.uOutlineColor * finalAlpha, finalAlpha);
                }
            }
        #endif
    #endif

    #if defined(dBlendTransparency)
        // splats that add light have color without alpha
        if (blendTransparency && any(transparentColor != vec4<f32>(0.0))) {
            // blending
            color = transparentColor + color * (1.0 - transparentColor.a);
            alpha = transparentColor.a + alpha * (1.0 - transparentColor.a);
        }
    #endif

    #if defined(dBloomEnable)
        let bloomDisplay = read_tBloom(coords);
        // the glow's cover of the background by its display value (as in display, whatever the colour space)
        let bloomCover = max(bloomDisplay.r, max(bloomDisplay.g, bloomDisplay.b));
        let bloom = vec4<f32>(bloomFromDisplay(bloomDisplay.rgb, alpha), 0.0);
        // additive glow over geometry and background alike; alpha just covers the premultiplied rgb
        color = vec4<f32>(color.rgb + bloom.rgb, color.a);
        alpha = min(max(max(alpha, bloomCover), max(color.r, max(color.g, color.b))), 1.0);
    #endif

    return vec4<f32>(color.rgb, alpha);
}
`;

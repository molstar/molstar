/**
 * Copyright (c) 2024-2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author Alexander Rose <alexander.rose@weirdbyte.de>
 * @author Gianluca Tomasello <giagitom@gmail.com>
 */

import { common } from '../chunks/common.glsl.js';
import { dither_glsl } from '../chunks/dither.glsl.js';
import { environment_light } from '../chunks/environment-light.glsl.js';

export const trace_frag = `
precision highp int;
precision highp float;
precision highp sampler2D;

${common}
${dither_glsl}

// Every texture here has one level: read at that, not at one told by derivatives. Direct3D's compiler takes a read by
// derivatives out of the branch it is in, so all of them are made: more than twice the time
#ifdef enabledShaderTextureLod
    #define readTexture(tex, coords) texture2DLodEXT(tex, coords, 0.0)
#else
    #define readTexture(tex, coords) texture2D(tex, coords)
#endif

// parts adapted from
// - https://blog.demofox.org/2020/05/25/casual-shadertoy-path-tracing-1-basic-camera-diffuse-emissive/
// - https://github.com/0beqz/realism-effects/blob/v2-debug/src/ssgi/shader/ssgi.frag

//

// of the pixel traced, in the full size where the target has the first of each 2 x 2 pixels alone (uQuarter)
vec2 fragCoord;

// after a hit, it moves the ray this far along the normal away from a surface.
// Helps prevent incorrect intersections when rays bounce off of objects.
#define RayPosNormalNudge 0.0001

// The most that the parameters allow (\`TracingParams\`). Loops end at these, WebGL1 needs constants, and are left at what
// is asked for: one program for any quality
#define MaxSteps 1024
#define MaxRefineSteps 8
#define MaxRendersPerFrame 64

// \`MaxRangeLevel\` of \`TraceRanges\`
#define MaxRangeLevel 10.0

// the most stretches of a ray (\`rayMarch\`)
#define MaxStretches 24

// Those still to be looked at, a bit each: \`takeStretch\` finds the first and clears it
#if __VERSION__ == 100
    // (of two floats, twelve bits each, the first the highest: \`log2\` and \`exp2\` need not be exact for so few)
    #define StretchBits vec2

    vec2 stretchBit(const in int i) {
        float bit = floor(exp2(float(i < 12 ? 11 - i : 23 - i)) + 0.5);
        return i < 12 ? vec2(bit, 0.0) : vec2(0.0, bit);
    }

    float takeStretch(inout vec2 bits) {
        bool isFirst = bits.x > 0.0;
        float i = floor(log2((isFirst ? bits.x : bits.y) + 0.5));
        float bit = floor(exp2(i) + 0.5);
        bits -= isFirst ? vec2(bit, 0.0) : vec2(0.0, bit);
        return (isFirst ? 11.0 : 23.0) - i;
    }
#else
    #define StretchBits uint

    uint stretchBit(const in int i) {
        return 1u << uint(i);
    }

    float takeStretch(inout uint bits) {
        uint first = bits & (~bits + 1u);
        bits ^= first;
        return floor(log2(float(first)) + 0.5);
    }
#endif

#if __VERSION__ == 100
    #define StateType float

    // from https://www.shadertoy.com/view/4djSRW
    float hash14(vec4 p4) {
        p4 = fract(p4  * vec4(0.1031, 0.1030, 0.0973, 0.1099));
        p4 += dot(p4, p4.wzxy + 33.33);
        return fract((p4.x + p4.y) * (p4.z + p4.w));
    }

    float randomFloat(inout float state) {
        state += 0.06711056;
        return 1.0 - hash14(vec4(fragCoord + uFrameOffset, float(uFrameNo), state));
    }
#else
    #define StateType uint

    // https://www.pcg-random.org/
    // https://jcgt.org/published/0009/03/02/
    uint pcg(inout uint seed) {
        seed = seed * 747796405u + 2891336453u;
        uint word = ((seed >> ((seed >> 28u) + 4u)) ^ seed) * 277803737u;
        return (word >> 22u) ^ word;
    }

    float randomFloat(inout uint state) {
        return float(pcg(state)) / 4294967296.0;
    }
#endif

// the point of the unit sphere at u, both from 0 to 1
vec3 unitVector(vec2 u) {
    float z = u.x * 2.0 - 1.0;
    float a = u.y * TWO_PI;
    float r = sqrt(1.0 - z * z);
    float x = r * cos(a);
    float y = r * sin(a);
    return vec3(x, y, z);
}

vec3 randomUnitVector(inout StateType state) {
    float u = randomFloat(state);
    return unitVector(vec2(u, randomFloat(state)));
}

// For the index-th ray of the frame at pixel. All of a pixel's rays are evenly spread, however many: a sequence
// (RayStep of the tracing pass, uSpreadOffset where the frame's rays begin in it) from a start that is evenly spread
// over the pixels around, whose light the denoiser averages
vec3 spreadUnitVector(vec2 pixel, int index) {
    vec2 start = vec2(ditherNoise(pixel), ditherNoise(pixel.yx));
    return unitVector(fract(start + uSpreadOffset + float(index) * vec2(0.7548776662, 0.5698402910)));
}

struct RayHitInfo {
    bool missed;
    vec3 position;
    vec3 normal;
    // of its tangent plane (\`getSlope\`)
    vec2 slope;
    vec3 color;
    vec3 emissive;
};

//

// inset by half a texel to avoid sampling texels outside the viewport
vec2 clampToBounds(const in vec2 coords) {
    vec2 halfTexel = 0.5 / uTexSize;
    return clamp(coords, uBounds.xy + halfTexel, uBounds.zw - halfTexel);
}

#ifdef dFrameContext
    // an image with its frame's context (\`FrameContext\`): a ray past the tile reads its tracing input there, within the
    // frame and its guard band (\`uReadBounds\`)
    vec2 clampToRead(const in vec2 coords) {
        vec2 halfTexel = 0.5 / uTexSize;
        return clamp(coords, uReadBounds.xy + halfTexel, uReadBounds.zw - halfTexel);
    }

    bool inTile(const in vec2 c) {
        return all(greaterThanEqual(c, uBounds.xy)) && all(lessThanEqual(c, uBounds.zw));
    }

    // a frame's uv (from the target's first texel) to the context's
    vec2 contextUv(const in vec2 c) {
        vec2 uv = (c - uFrameBounds.xy) / (uFrameBounds.zw - uFrameBounds.xy);
        return uv * uContextUv.xy + uContextUv.zw;
    }

    float getDepth(const in vec2 coords) {
        if (inTile(coords)) return readTexture(tDepth, clampToBounds(coords)).r;
        #ifdef dPackedContextDepth
            return unpackRGBAToDepth(readTexture(tContextDepth, contextUv(coords)));
        #else
            return readTexture(tContextDepth, contextUv(coords)).r;
        #endif
    }

    float getThickness(const in vec2 coords) {
        if (inTile(coords)) return unpackRGBAToDepth(readTexture(tThickness, clampToBounds(coords)));
        return unpackRGBAToDepth(readTexture(tContextThickness, contextUv(coords)));
    }

    vec4 getColor(const in vec2 coords) {
        return inTile(coords) ? readTexture(tColor, coords) : readTexture(tContextColor, contextUv(coords));
    }

    vec4 getNormal(const in vec2 coords) {
        return inTile(coords) ? readTexture(tNormal, coords) : readTexture(tContextNormal, contextUv(coords));
    }

    // the centre of the texel \`getDepth\` reads at \`coords\`, past the tile the context's
    vec2 depthTexel(const in vec2 coords) {
        if (inTile(coords)) return (floor(coords * uTexSize) + 0.5) / uTexSize;
        vec2 center = (floor(contextUv(coords) * uContextSize) + 0.5) / uContextSize;
        vec2 frame = (center - uContextUv.zw) / uContextUv.xy;
        return frame * (uFrameBounds.zw - uFrameBounds.xy) + uFrameBounds.xy;
    }
#else
    vec2 clampToRead(const in vec2 coords) {
        return clampToBounds(coords);
    }

    float getDepth(const in vec2 coords) {
        return readTexture(tDepth, clampToBounds(coords)).r;
    }

    float getThickness(const in vec2 coords) {
        return unpackRGBAToDepth(readTexture(tThickness, clampToBounds(coords)));
    }

    vec4 getColor(const in vec2 coords) {
        return readTexture(tColor, coords);
    }

    vec4 getNormal(const in vec2 coords) {
        return readTexture(tNormal, coords);
    }

    // the centre of the texel \`getDepth\` reads at \`coords\`
    vec2 depthTexel(const in vec2 coords) {
        return (floor(coords * uTexSize) + 0.5) / uTexSize;
    }
#endif

bool isBackground(const in float depth) {
    return depth == 0.0;
}

float getViewZ(const in float depth) {
    #if dOrthographic == 1
        return orthographicDepthToViewZ(depth, uNear, uFar);
    #else
        return perspectiveDepthToViewZ(depth, uNear, uFar);
    #endif
}

// how far behind its front, at view \`z\`, the back of the surface read at \`coords\` is taken to be (\`TraceRanges\` has the same)
float getSurfaceThickness(const in vec2 coords, const in float z) {
    #ifdef dThicknessMode_auto
        return max(uMinThickness, (z - getViewZ(getThickness(coords))) * uThicknessFactor * getColor(coords).a);
    #else
        return uThickness;
    #endif
}

vec2 viewSpaceToScreenSpace(const vec3 position) {
    vec4 projectedCoord = uProjection * vec4(position, 1.0);
    projectedCoord.xy /= projectedCoord.w;
    // [-1, 1] --> [0, 1] (NDC to screen position)
    projectedCoord.xy = projectedCoord.xy * 0.5 + 0.5;
    return projectedCoord.xy;
}

// how large a pixel is at \`position\`
float getPixelSize(const in vec3 position) {
    vec4 projectedCoord = uProjection * vec4(position, 1.0);
    projectedCoord.xyz /= projectedCoord.w;
    projectedCoord.xy = projectedCoord.xy * 0.5 + 0.5;
    projectedCoord.z = clipZToDepth(projectedCoord.z);
    vec3 adjacentPosition = screenSpaceToViewSpace(vec3(projectedCoord.xy + vec2(1.0 / uTexSize.x, 0.0), projectedCoord.z), uInvProjection);
    return max(distance(position, adjacentPosition), 0.01);
}

// the slope of a surface's tangent plane on screen: its view space z by uv, with a perspective at a distance of 1. At
// most 8 by x and y: the texels around a pixel of a steeper surface are as likely another's
vec2 getSlope(const in vec3 position, const in vec3 normal) {
    #if dOrthographic == 1
        float facing = normal.z;
    #else
        float facing = dot(normal, position) / position.z;
    #endif
    vec2 slope = -normal.xy / max(facing, max(length(normal.xy) / 8.0, 1e-6));
    return slope * vec2(uInvProjection[0][0], uInvProjection[1][1]) * 2.0;
}

// where the surface is whose depth is read at \`coords\`
vec3 getTexelPosition(const in vec2 coords) {
    return screenSpaceToViewSpace(vec3(depthTexel(coords), getDepth(coords)), uInvProjection);
}

// the slope of the surface whose depth is read at \`coords\`
vec2 getTexelSlope(const in vec2 coords) {
    return getSlope(getTexelPosition(coords), -unpackRGBAToNormal(getNormal(coords)));
}

// how much nearer a surface of \`slope\` is at \`coords\`, at the ray's \`viewZ\`, than at the centre of the texel read there.
// A depth is that centre's, up to half a texel off the ray: without this a ray's first steps, shorter than a pixel, hit
// the surface they leave (\`effects.md §4\`)
float getSlopeShift(const in vec2 slope, const in float viewZ, const in vec2 coords) {
    float shift = dot(slope, coords - depthTexel(coords));
    #if dOrthographic == 1
        return shift;
    #else
        return shift * -viewZ;
    #endif
}

// brings together where a ray was last \`seen\` before a surface and where it was first \`hidden\` behind one
void binarySearch(inout vec3 seen, inout vec3 hidden) {
    for (int i = 0; i < MaxRefineSteps; i++) {
        if (i == uRefineSteps) break;
        vec3 middle = 0.5 * (seen + hidden);
        if (getViewZ(getDepth(clampToRead(viewSpaceToScreenSpace(middle)))) >= middle.z) {
            hidden = middle;
        } else {
            seen = middle;
        }
    }
}

// a ray: at \`t\` it is at \`origin + dir * t\`, projected to the xyw \`h + dh * t\`
struct Ray {
    vec3 origin;
    vec3 dir;
    vec3 h;
    vec3 dh;
};

// what a ray came to (\`rayMarch\`): whether nothing, where it was last looked at, the uv read there, how far on from the
// look before, how large a pixel is where it started, and whether it is still within a few pixels of there
struct Hit {
    bool missed;
    vec3 position;
    vec2 coords;
    float stride;
    float pixel;
    bool near;
};

// where a ray is at \`t\`: the uv read there, its view z, \`t\`
vec4 getPoint(const in Ray ray, const in float t) {
    vec3 h = ray.h + ray.dh * t;
    return vec4(clampToRead(h.xy / h.z * 0.5 + 0.5), ray.origin.z + ray.dir.z * t, t);
}

// the cell of \`level\` that \`texel\` is in: of \`ranges\`, the \`TraceRanges\` of a depth of \`size\` texels
vec4 getCell(const in sampler2D ranges, const in vec2 size, const in float level, const in vec2 texel) {
    float texels = floor(exp2(level) + 0.5);
    // (\`getOrigin\` and \`getSize\` of \`TraceRanges\`)
    float beside = floor((size.x + 1.0) / 2.0);
    float rows = floor(size.y / 2.0);
    vec2 origin = level < 1.5 ? vec2(0.0) : vec2(beside, rows - floor((size.y + 0.25) * 2.0 / texels) + level - 2.0);
    vec2 rangesSize = vec2(beside + floor((size.x + 3.0) / 4.0), rows + MaxRangeLevel - 1.0);
    return readTexture(ranges, (floor(texel / texels) + origin + 0.5) / rangesSize);
}

// The nearest front and the farthest back in the two cells of \`ranges\` that \`a\` and \`b\` are in, as large as those are
// apart or larger: \`TraceRanges\` of a depth of \`size\` texels, \`a\` and \`b\` in its texels
vec2 getRange(const in sampler2D ranges, const in vec2 size, const in vec2 a, const in vec2 b) {
    vec2 apart = abs(b - a);
    float needed = ceil(log2(max(max(apart.x, apart.y), 2.0)));
    float level = min(needed, MaxRangeLevel);
    vec2 c = getCell(ranges, size, level, a).xy;
    vec2 d = getCell(ranges, size, level, b).xy;
    // (anything may be between them where no cells are as large)
    return needed > MaxRangeLevel ? vec2(1e10, -1e10) : vec2(max(c.x, d.x), min(c.y, d.y));
}

// whether a ray may hit a surface between two of its points (\`getPoint\`)
bool mayHit(const in vec4 a, const in vec4 b, const in float thickness) {
    vec2 range;
    #ifdef dFrameContext
        if (inTile(a.xy) && inTile(b.xy)) {
            range = getRange(tRanges, uTexSize, a.xy * uTexSize, b.xy * uTexSize);
        } else {
            // (the context shows the tile's part of the frame too)
            range = getRange(tContextRanges, uContextSize, contextUv(a.xy) * uContextSize, contextUv(b.xy) * uContextSize);
        }
    #else
        range = getRange(tRanges, uTexSize, a.xy * uTexSize, b.xy * uTexSize);
    #endif
    return b.w > a.w && min(a.z, b.z) <= range.x && max(a.z, b.z) >= range.y - thickness;
}

// view z of the front and of the back of the surface read at \`coords\`, the farthest of two by two texels
vec2 getSurface(const in vec2 coords) {
    #ifdef dFrameContext
        // (the context's texels are as large already)
        if (!inTile(coords)) {
            float z = getViewZ(getDepth(coords));
            return vec2(z, z - getSurfaceThickness(coords, z));
        }
    #endif
    return getCell(tRanges, uTexSize, 1.0, coords * uTexSize).zw;
}

// \`coords\`, or where its texel shows nothing that of the farthest surface of its two by two (\`getSurface\`)
vec2 getSurfaceTexel(const in vec2 coords) {
    vec2 texel = coords;
    float depth = getDepth(coords);
    if (isBackground(depth)) {
        vec2 first = floor(coords * uTexSize * 0.5) * 2.0 + 0.5;
        for (int y = 0; y < 2; ++y) {
            for (int x = 0; x < 2; ++x) {
                vec2 other = clampToRead((first + vec2(float(x), float(y))) / uTexSize);
                float d = getDepth(other);
                if (!isBackground(d) && (isBackground(depth) || d < depth)) {
                    texel = other;
                    depth = d;
                }
            }
        }
    }
    return texel;
}

// whether a ray at view \`z\` is in the \`surface\` read there, or came through its front by the last \`stride\` in z.
// \`leeway\`: how far behind the front it still counts as before it
bool isHit(const in vec2 surface, const in float z, const in float leeway, const in float thickness, const in float stride) {
    float behind = surface.x - z;
    return behind >= leeway && behind < max(thickness > 0.0 ? thickness : surface.x - surface.y, stride);
}

// The way of a ray beyond its first pixels, in stretches each longer than the one before: stretch \`i\` starts at
// \`first + scale * (growth ^ i - 1)\`, all end where the ray does
struct Way {
    float first;
    float scale;
    float growth;
    float end;
};

// The looks at a ray, shared evenly among the stretches that something may be hit in
struct Looks {
    // the stretches still to be looked at
    StretchBits left;
    // how many of them were, where the last of those starts and how long it is
    float count;
    float start;
    float size;
};

// where to look at the ray after \`u\` of those stretches: more than at the look before, by one at most
float getLook(inout Looks looks, const in Way way, const in float u) {
    if (u > looks.count) {
        float g = pow(way.growth, takeStretch(looks.left));
        looks.count += 1.0;
        looks.start = way.first + way.scale * (g - 1.0);
        looks.size = min(way.scale * g * (way.growth - 1.0), way.end - looks.start);
    }
    return looks.start + looks.size * (u - looks.count + 1.0);
}

// What a ray hits (\`effects.md §4\`). It is looked at \`nearSteps\` times within its first pixels, once (4 of them on) or 3
// times (2, 4 and 8 on), where the surface it leaves is near (\`startSlope\`: \`getSlope\` of it), then \`steps\` times. For
// these its way is cut into stretches, and only those are looked at that may have a hit, by the cells they are in
// (\`mayHit\`): few looks find thin things far off. \`dive\`: how far beneath the surface, by the length of its way, the ray
// may be until it comes out (\`getDive\`). \`thickness\`: of every surface, 0 for its own. \`shift\`, 0 to 1: how much of the
// way to the next look each is moved
Hit rayMarch(const in vec3 origin, const in vec3 dir, const in vec2 startSlope, const in float dive, const in float thickness, const in float shift, const in int nearSteps, const in int steps) {
    Ray ray = Ray(origin, dir, (uProjection * vec4(origin, 1.0)).xyw, (uProjection * vec4(dir, 0.0)).xyw);
    float pixel = getPixelSize(origin);
    // nothing is drawn past the near and the far plane: there the ray left the scene
    float end = (dir.z < 0.0 ? uFar + origin.z : -uNear - origin.z) / max(abs(dir.z), 1e-6);
    Hit hit = Hit(true, origin, vec2(0.0), 0.0, pixel, false);

    vec2 start = viewSpaceToScreenSpace(origin);
    float t = 0.0;
    float leeway = dive;
    float first = pixel * (nearSteps == 1 ? 4.0 : 2.0) * (1.0 + 0.5 * shift);
    for (int i = 0; i < 3; ++i) {
        if (i == nearSteps) break;
        // (not the look before doubled: the D3D11 compiler loses that)
        hit.stride = first * exp2(float(i)) - t;
        t += hit.stride;
        if (t > end) return hit;

        vec4 point = getPoint(ray, t);
        hit.coords = point.xy;
        // more than a few pixels away the surface read is another
        hit.near = all(lessThanEqual(abs(point.xy - start) * uTexSize, vec2(4.0)));
        float z = getViewZ(getDepth(point.xy));
        float behind = z + getSlopeShift(hit.near ? startSlope : vec2(0.0), point.z, point.xy) - point.z;
        if (behind >= 0.0) {
            float limit = max(thickness > 0.0 ? thickness : getSurfaceThickness(point.xy, z), abs(dir.z) * hit.stride);
            // nearer it may be another too, one that meets the ray's there: hit only if its own plane is as well
            if (hit.near && behind < limit) {
                behind = z + getSlopeShift(getTexelSlope(point.xy), point.z, point.xy) - point.z;
            }
            if (behind >= leeway * t && behind < limit) {
                hit.missed = false;
                break;
            }
        }
        if (behind < -pixel) leeway = 0.0;
    }

    if (hit.missed) {
        // about three stretches for four looks. Two of each a turn: what a turn reads is waited for once
        int count = 2 * ((3 * steps + 4) / 8);
        count = count < 2 ? 2 : (count > MaxStretches ? MaxStretches : count);
        float scale = pixel * 16.0;
        float growth = pow(1.0 + min(uRayDistance, uFar - uNear) / scale, 1.0 / float(count));
        Way way = Way(t, scale, growth, end);
        Looks looks;
        looks.left = StretchBits(0);
        looks.count = 0.0;
        looks.start = 0.0;
        looks.size = 0.0;
        float held = 0.0;
        float size = scale * (growth - 1.0);
        vec4 a = getPoint(ray, t);
        for (int i = 0; i < MaxStretches; i += 2) {
            if (i >= count) break;
            vec4 b = getPoint(ray, min(a.w + size, end));
            vec4 c = getPoint(ray, min(b.w + size * growth, end));
            bool isFirst = mayHit(a, b, thickness);
            bool isSecond = mayHit(b, c, thickness);
            if (isFirst) {
                looks.left += stretchBit(i);
                held += 1.0;
            }
            if (isSecond) {
                looks.left += stretchBit(i + 1);
                held += 1.0;
            }
            a = c;
            size *= growth * growth;
        }
        if (held == 0.0) return hit;

        // (a little less: the last look is not past the last stretch, however it is rounded)
        float share = held / (float(2 * ((steps + 1) / 2)) + 0.01);
        for (int i = 1; i <= MaxSteps; i += 2) {
            if (i > steps) break;
            vec4 a = getPoint(ray, getLook(looks, way, (float(i) - shift) * share));
            float strideA = looks.size * share;
            vec4 b = getPoint(ray, getLook(looks, way, (float(i + 1) - shift) * share));
            float strideB = looks.size * share;
            vec2 surfaceA = getSurface(a.xy);
            vec2 surfaceB = getSurface(b.xy);
            bool isA = isHit(surfaceA, a.z, leeway * a.w, thickness, abs(dir.z) * strideA);
            if (surfaceA.x < a.z - pixel) leeway = 0.0;
            bool isB = isHit(surfaceB, b.z, leeway * b.w, thickness, abs(dir.z) * strideB);
            if (surfaceB.x < b.z - pixel) leeway = 0.0;
            if (isA || isB) {
                hit.missed = false;
                hit.near = false;
                hit.stride = isA ? strideA : strideB;
                t = isA ? a.w : b.w;
                hit.coords = isA ? a.xy : b.xy;
                break;
            }
        }
    }

    hit.position = origin + dir * t;
    return hit;
}

//

// what a ray from a surface of \`slope\` hits; one that was \`bounced\` before counts for less and is looked at less
void trace(in vec3 rayPos, in vec3 rayDir, const in vec2 slope, const in bool bounced, inout RayHitInfo hitInfo) {
    // (one call for both, not two as on WebGPU: ANGLE compiles it in half the time to a faster program)
    int nearSteps = bounced ? 1 : 3;
    int steps = bounced ? (uSteps > 30 ? uSteps / 5 : 6) : uSteps;
    Hit hit = rayMarch(rayPos, rayDir, slope, 0.0, 0.0, 0.0, nearSteps, steps);

    // it went behind a surface between the last two looks
    vec3 hidden = hit.position;
    vec3 seen = hidden - rayDir * hit.stride;
    vec2 coords = hit.coords;
    if (!hit.missed && !hit.near) {
        binarySearch(seen, hidden);
        coords = clampToRead(viewSpaceToScreenSpace(hidden));
    }
    // (the look read a surface beside)
    if (!hit.missed && isBackground(getDepth(coords))) {
        coords = getSurfaceTexel(hit.coords);
    }

    hitInfo.missed = hit.missed;
    vec4 normal = getNormal(coords);
    vec4 color = getColor(coords);
    hitInfo.position = getTexelPosition(coords);
    hitInfo.normal = -unpackRGBAToNormal(normal);
    hitInfo.slope = getSlope(hitInfo.position, hitInfo.normal);
    // its back or far behind its front, a side that is not drawn: a wall where the ray went behind it (\`effects.md §4\`)
    float depth = getDepth(coords);
    float behind = getViewZ(depth) + getSlopeShift(hitInfo.slope, hidden.z, coords) - hidden.z;
    bool isWall = behind > hit.pixel + distance(seen, hidden) || dot(hitInfo.normal, rayDir) > 0.0;
    if (isWall) {
        hitInfo.normal = normalize(vec3(-rayDir.xy, 0.0625));
        hitInfo.slope = vec2(0.0);
    }
    // goes on from where it was, beside an outline that is not at the texel
    if (isWall || !hit.near) {
        hitInfo.position = seen;
    }
    hitInfo.color = color.rgb;
    // (onto others twice what it shows itself: a stronger glow around it)
    hitInfo.emissive = color.rgb * normal.a * 2.0;

    // the background is no surface, whatever color it is cleared to
    if (isBackground(depth)) {
        hitInfo.missed = true;
    }
}

// from \`position\`, the pixel's, along its surface by \`offset\` in uv: to the pixel there or from the one opposite, by
// which is more along the surface of \`normal\` (past an edge there is another)
vec3 getFacetSide(const in vec3 position, const in vec3 normal, const in vec2 offset) {
    vec2 coords = fragCoord / uTexSize;
    vec3 next = getTexelPosition(clampToRead(coords + offset)) - position;
    vec3 last = position - getTexelPosition(clampToRead(coords - offset));
    // (at the border there is but one)
    bool isNext = all(equal(last, vec3(0.0))) || (abs(dot(next, normal)) < abs(dot(last, normal)) && any(notEqual(next, vec3(0.0))));
    return isNext ? next : last;
}

// The normal of the flat facet that the pixel shows of its surface, a mesh coarser than its smooth \`normal\`s: by the
// depths around, or \`normal\` where they are of other surfaces
vec3 getFacetNormal(const in vec3 position, const in vec3 normal) {
    vec3 x = getFacetSide(position, normal, vec2(1.0 / uTexSize.x, 0.0));
    vec3 y = getFacetSide(position, normal, vec2(0.0, 1.0 / uTexSize.y));
    vec3 facet = cross(x, y);
    float facing = dot(facet, normal);
    if (abs(facing) <= 0.7 * length(facet)) return normal;
    return normalize(facet) * sign(facing);
}

// \`dir\`, off the surface of \`normal\` by some degrees at least: the depths are too coarse for less
vec3 liftOff(const in vec3 dir, const in vec3 normal) {
    return dir + max(0.1 - dot(dir, normal), 0.0) * normal;
}

// How far a ray of \`dir\` dives beneath the \`facet\` it leaves at \`position\`, as view z by the length of its way: off the
// smooth surface it may still run into the flat facets of a coarse mesh, and comes out where the next turn its way
float getDive(const in vec3 position, const in vec3 facet, const in vec3 dir) {
    #if dOrthographic == 1
        float facing = abs(facet.z);
    #else
        float facing = abs(dot(facet, normalize(position)));
    #endif
    return max(0.1 - dot(facet, dir), 0.0) / max(facing, 0.125);
}

${environment_light}

// The ambient light a surface gets where nothing is before it: of the room around the scene where there is one
vec3 getAmbientLight(const in vec3 normal) {
    #if defined(dEnvironment_diffuse)
        return uAmbientColor * environmentLight(normal);
    #else
        return uAmbientColor;
    #endif
}

#if defined(dShadowEnable) && dLightCount != 0
    // The share of its shading that the lights' shadows leave the pixel's \`surface\`, by color: of each light what a ray to
    // it, off by \`unitVector\` times the softness, does not find hidden. More than 1 where it is lit brighter than its
    // shading shows, which is cut off (at 0.99, with the exposure at 1): a shadow takes of that first. \`ambientPart\`: the
    // ambient light's part of the shading, by luminance (the shaded input's alpha); \`ambientShare\`: its share by color
    vec3 getShadowShare(const in RayHitInfo surface, const in vec3 facet, const in float ambientPart, const in vec3 unitVector, inout StateType rngState, out vec3 ambientShare) {
        vec3 irradiance = vec3(0.0);
        vec3 hidden = vec3(0.0);
        vec3 light;
        vec3 dir;
        vec3 start;
        float dive;
        #pragma unroll_loop_start
        for (int i = 0; i < dLightCount; ++i) {
            light = saturate(dot(surface.normal, -uLightDirection[i])) * uLightColor[i];
            irradiance += light;
            if (any(greaterThan(light, vec3(0.0)))) {
                // (how the surface faces the light is in its shading)
                dir = liftOff(-uLightDirection[i] + unitVector * uShadowSoftness, surface.normal);
                dive = getDive(surface.position, facet, dir);
                start = surface.position + surface.normal * RayPosNormalNudge;
                // (the rays to a light run alike: by the same looks all of them miss the same thin things)
                if (!rayMarch(start, dir, surface.slope, dive, uShadowThickness, 0.99 * randomFloat(rngState), 3, uSteps).missed) hidden += light;
            }
        }
        #pragma unroll_loop_end
        // the lights' part has their color, scaled to be the rest of the shading (its gloss, no diffuse light of a metal)
        vec3 color = max(surface.color, vec3(1.0 / 255.0));
        vec3 ambientLight = getAmbientLight(surface.normal);
        vec3 ambient = ambientPart * ambientLight;
        vec3 lights = (1.0 - ambientPart) * irradiance * (luminance(color * ambientLight) / max(luminance(color * irradiance), 1e-6));
        vec3 part = ambient / max(ambient + lights, vec3(1e-6));
        // (without ambient light its part does not tell)
        vec3 lit = color * (ambientPart > 0.0 ? (ambient + lights) / ambientPart : irradiance);
        vec3 all = max(lit / min(0.99, 1.0 / uExposure), vec3(1.0));
        ambientShare = all * part;
        return all * (1.0 - (1.0 - part) * hidden / max(irradiance, vec3(1e-6)));
    }
#endif

// The light a ray brings to the pixel's surface, before the surface's color (\`effects.md §4\`): in alpha a share of how
// the surface is shaded, in rgb what other surfaces reflect and emit onto it. Of the shading the ray has to leave the
// scene for the ambient light's part, for the lights' they have to be in sight (\`dShadowEnable\`; else for all of it).
// \`surface\`: the pixel's own, \`facet\`: \`getFacetNormal\`'s, \`firstUnitVector\`: what the first bounce's direction is made
// of, the others' are random
vec4 lightForRay(const in RayHitInfo surface, const in vec3 facet, const in vec3 firstUnitVector, inout StateType rngState) {
    vec4 ret = vec4(0.0);

    // what is left of the shading, and what of it the ray has to leave the scene for
    vec3 share = vec3(1.0);
    vec3 ambientShare = vec3(1.0);
    #if defined(dShadowEnable) && dLightCount != 0
        // (none of an unlit surface's shading is the lights')
        vec4 shaded = readTexture(tShaded, fragCoord / uTexSize);
        if (shaded.a < 1.0) share = getShadowShare(surface, facet, shaded.a, firstUnitVector, rngState, ambientShare);
    #endif

    vec3 throughput = vec3(1.0, 1.0, 1.0);
    // the color of the surface the ray leaves
    vec3 albedo = surface.color;
    vec3 rayPos = surface.position + surface.normal * RayPosNormalNudge;
    // new ray direction from normal oriented cosine weighted hemisphere sample
    vec3 rayDir = normalize(liftOff(normalize(surface.normal + firstUnitVector), facet));

    RayHitInfo hitInfo = surface;
    vec3 lastNormal;
    vec3 lastColor;

    for (int bounceIndex = 1; bounceIndex <= dBounces; ++bounceIndex) {
        // shoot a ray out into the world
        lastNormal = hitInfo.normal;
        lastColor = hitInfo.color;
        trace(rayPos, rayDir, hitInfo.slope, bounceIndex > 1, hitInfo);

        // if the ray missed, we are done
        if (hitInfo.missed) {
            if (bounceIndex > 1) {
                vec3 accIrradiance = getAmbientLight(lastNormal);
                #if dLightCount != 0
                    #pragma unroll_loop_start
                    for (int i = 0; i < dLightCount; ++i) {
                        accIrradiance += saturate(dot(lastNormal, -uLightDirection[i])) * uLightColor[i];
                    }
                    #pragma unroll_loop_end
                #endif
                ret.rgb += min(lastColor * accIrradiance, 0.99) * uExposure * throughput;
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
        ret.rgb += hitInfo.emissive * uExposure * throughput;

        // update the ray position
        rayPos = hitInfo.position + hitInfo.normal * RayPosNormalNudge;
        rayDir = normalize(hitInfo.normal + randomUnitVector(rngState));

        // Russian Roulette
        // As the throughput gets smaller, the ray is more likely to get terminated early.
        // Survivors have their value boosted to make up for fewer samples being in the average.
        // The pixel's color counts at least half: the light goes to the pixels around it as well (the denoiser)
        {
            vec3 weight = throughput * max(surface.color, vec3(0.5));
            float p = max(weight.r, max(weight.g, weight.b));
            // p is 0 off a black surface and randomFloat may return 0: 1 / p would make the throughput NaN
            if (p <= 0.0 || randomFloat(rngState) >= p)
                break;

            // Add the energy we 'lose' by randomly terminating paths
            throughput *= 1.0 / p;
        }
    }

    #if defined(dShadowEnable) && dLightCount != 0
        share = min(share, vec3(1.0));
        // rgb: the tint of a colored light's shadow, no share of the shading
        float gray = dot(share, vec3(1.0 / 3.0));
        return ret + vec4((share - gray) * shaded.rgb / max(surface.color, vec3(1.0 / 255.0)), gray);
    #else
        return ret + vec4(vec3(0.0), share.r);
    #endif
}

void main() {
    fragCoord = uQuarter ? floor(gl_FragCoord.xy) * 2.0 + 0.5 : gl_FragCoord.xy;
    vec2 coords = fragCoord / uTexSize;
    float depth = getDepth(coords);

    if (isBackground(depth)) {
        gl_FragColor = vec4(0.0);
        return;
    }

    RayHitInfo surface;
    surface.normal = -unpackRGBAToNormal(readTexture(tNormal, coords));
    // no surface, left as it is shaded
    if (surface.normal == vec3(0.0)) {
        gl_FragColor = vec4(0.0, 0.0, 0.0, 1.0);
        return;
    }
    surface.missed = false;
    surface.position = screenSpaceToViewSpace(vec3(coords, depth), uInvProjection);
    vec3 facet = getFacetNormal(surface.position, surface.normal);
    surface.slope = getSlope(surface.position, facet);
    surface.color = readTexture(tColor, coords).rgb;
    surface.emissive = vec3(0.0);

    #if __VERSION__ == 100
        float rngState = 26699.0;
    #else
        // initialize a random number state based on the frame's pixel (uFrameOffset: a tile of an image's offset in
        // it) and uFrameNo
        vec2 framePixel = fragCoord + uFrameOffset;
        uint rngState = uint(uint(framePixel.x) * 1973u + uint(framePixel.y) * 9277u + uint(uFrameNo) * 26699u) | 1u;
    #endif

    // raytrace for this pixel
    vec4 light = vec4(0.0);
    for (int index = 0; index < MaxRendersPerFrame; ++index) {
        if (index == uRendersPerFrame) break;
        vec2 pixel = fragCoord + uFrameOffset;
        // (evenly over those traced: by their place among them)
        if (uQuarter) pixel = floor(pixel * 0.5) + 0.5;
        vec3 firstUnitVector = spreadUnitVector(pixel, index);
        light += lightForRay(surface, facet, firstUnitVector, rngState) / float(uRendersPerFrame);
    }

    // blended into the running average with the frame's weight
    gl_FragColor = light;
}
`;

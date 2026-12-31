/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author Alexander Rose <alexander.rose@weirdbyte.de>
 */

import { quad_vert_wgsl } from './chunks/quad.wgsl.js';
import { occluder_grid_wgsl } from './chunks/occluder-grid.wgsl.js';
import { packing_wgsl } from './chunks/packing.wgsl.js';

/**
 * A level of the hierarchical depth buffer: the min (the farthest, depth is reversed) of the texels of the previous
 * level (or the depth texture) the texel covers: 2x2 of a level, up to 3x3 of the depth texture (level 0 maps the
 * viewport onto a power-of-two square, e.g. 1280 pixels onto 1024 texels: a texel's span can touch three pixels)
 */
export const hi_z_wgsl = /* wgsl */ `
${quad_vert_wgsl}

@fragment
fn fragmentMain(in: VertexOutput) -> @location(0) vec4<f32> {
    let size = vec2<i32>(textureDimensions(tPreviousLevel));
    let s = vec2<f32>(size);
    // the texel's span in the previous level's texels: those it touches (at most three a side)
    let start = ((in.position.xy - 0.5) * uObject.uInvSize + uObject.uRect.xy) * s;
    let end = ((in.position.xy + 0.5) * uObject.uInvSize + uObject.uRect.xy) * s;
    let lo = clamp(vec2<i32>(floor(start)), vec2<i32>(0), size - 1);
    let hi = clamp(vec2<i32>(ceil(end)) - 1, lo, min(lo + 2, size - 1));

    var depth = 1.0;
    for (var y = lo.y; y <= hi.y; y++) {
        for (var x = lo.x; x <= hi.x; x++) {
            depth = min(depth, textureLoad(tPreviousLevel, vec2<i32>(x, y), 0).r);
        }
    }
    return vec4<f32>(depth);
}
`;

/**
 * The first level of the farthest back faces (`HiZBackSchema`): the nearest of the packed depths the texel covers,
 * negated, so that the levels after it are `hi_z_wgsl`'s; where nothing is drawn the near plane, which hides nothing
 */
export const hi_z_back_wgsl = /* wgsl */ `
${quad_vert_wgsl}
${packing_wgsl}

@fragment
fn fragmentMain(in: VertexOutput) -> @location(0) vec4<f32> {
    let size = vec2<i32>(textureDimensions(tPreviousLevel));
    let s = vec2<f32>(size);
    let start = ((in.position.xy - 0.5) * uObject.uInvSize + uObject.uRect.xy) * s;
    let end = ((in.position.xy + 0.5) * uObject.uInvSize + uObject.uRect.xy) * s;
    let lo = clamp(vec2<i32>(floor(start)), vec2<i32>(0), size - 1);
    let hi = clamp(vec2<i32>(ceil(end)) - 1, lo, min(lo + 2, size - 1));

    var depth = 1.0;
    for (var y = lo.y; y <= hi.y; y++) {
        for (var x = lo.x; x <= hi.x; x++) {
            depth = min(depth, -unpackRGBAToDepth(textureLoad(tPreviousLevel, vec2<i32>(x, y), 0)));
        }
    }
    return vec4<f32>(depth);
}
`;

/**
 * The first level primed from an occluder grid (`HiZOccluderSchema`): the depth texture's farthest (as `hi_z_wgsl`), the
 * nearer (larger, depth reversed) where the texel's center ray through the grid reaches `uOpticalDepth`: at the far end
 * of the step it is reached in (a density a lower bound, so a depth not nearer than the content's statistically); the
 * samples the grid's object's clip objects remove (`uClipData`) adding nothing: what is cut away hides nothing
 */
/** the clip objects a ray's intervals are kept for (`Clip.MaxObjectCount`) */
const MaxClipObjects = 16;

export const hi_z_occluder_wgsl = /* wgsl */ `
${quad_vert_wgsl}
${occluder_grid_wgsl}

/** the depth where the ray through the texel at \`position\` reaches the threshold in the grid, 0 where not */
fn gridDepth(position: vec2<f32>) -> f32 {
    // its center in the drawing buffer's uv, then the viewport's normalized device coordinates (y up)
    let uv = position * uObject.uInvSize + uObject.uRect.xy;
    let vr = uObject.uViewportRect;
    let ndc = vec2<f32>((uv.x - vr.x) / vr.z * 2.0 - 1.0, 1.0 - (uv.y - vr.y) / vr.w * 2.0);
    // the near plane's point (depth reversed: 1) and one farther along the ray
    let a = uObject.uInvViewProjection * vec4<f32>(ndc, 1.0, 1.0);
    let b = uObject.uInvViewProjection * vec4<f32>(ndc, 0.5, 1.0);
    let origin = a.xyz / a.w;
    let dir = normalize(b.xyz / b.w - origin);
    let lo = uObject.uGridMin;
    let hi = uObject.uGridMax;
    // the slabs' latest entry and earliest exit (an axis the ray runs along: within or not)
    var tn = 0.0;
    var tf = 1e30;
    for (var k = 0; k < 3; k++) {
        if (abs(dir[k]) < 1e-12) {
            if (origin[k] < lo[k] || origin[k] > hi[k]) {
                return 0.0;
            }
            continue;
        }
        let t1 = (lo[k] - origin[k]) / dir[k];
        let t2 = (hi[k] - origin[k]) / dir[k];
        tn = max(tn, min(t1, t2));
        tf = min(tf, max(t1, t2));
    }
    // the distances the content is drawn at alone: what is not drawn hides nothing
    let along = dot(uObject.uGridPlane.xyz, dir);
    if (along > 1e-6) {
        let d = dot(uObject.uGridPlane.xyz, origin) + uObject.uGridPlane.w;
        tn = max(tn, (uObject.uGridRange.x - d) / along);
        tf = min(tf, (uObject.uGridRange.y - d) / along);
    }
    if (!(tf > tn)) {
        return 0.0;
    }
    let n = uObject.uGridDims;
    let cell = (hi - lo) / n;
    let step = min(cell.x, min(cell.y, cell.z)) * 0.5;
    let steps = min(i32(ceil((tf - tn) / step)), 1024);
    // the clip objects' intervals along the ray in the grid, once a ray (\`clipObjectInterval\`: its part inside one, from
    // 0 at its entry to 1 at its exit), not a shape tested at every sample
    // only those that cut the ray: an object it misses (or an inverted one about all of it) clips none of it, one
    // about all of it (or an inverted one it misses) all of it (nothing it passes hides)
    var intervals: array<vec2<f32>, ${MaxClipObjects}>;
    var inverted: array<bool, ${MaxClipObjects}>;
    var clipCount = 0;
    let front = origin + dir * tn;
    let back = origin + dir * tf;
    for (var i = 0; i < min(uObject.uClipCount, ${MaxClipObjects}); i++) {
        let iv = clipObjectInterval(i, front, back);
        let inv = isClipObjectInverted(i);
        let misses = iv.x > iv.y || iv.y <= 0.0 || iv.x >= 1.0;
        let covers = !misses && iv.x <= 0.0 && iv.y >= 1.0;
        if ((covers && !inv) || (misses && inv)) {
            return 0.0;
        }
        if (misses || covers) {
            continue;
        }
        intervals[clipCount] = iv;
        inverted[clipCount] = inv;
        clipCount++;
    }

    var sum = 0.0;
    for (var k = 0; k < steps; k++) {
        let done = f32(k) * step;
        // the last one to the end alone: what is past it is not drawn
        let part = min(step, tf - tn - done);
        let t = tn + done;
        let p = origin + dir * (t + 0.5 * part);
        // what the clip objects remove hides nothing, as the object draws it: within an object's interval (outside an
        // inverted one's)
        let s = (t + 0.5 * part - tn) / (tf - tn);
        var clipped = false;
        for (var i = 0; i < clipCount; i++) {
            let iv = intervals[i];
            let inside = s >= iv.x && s <= iv.y;
            if (inside != inverted[i]) {
                clipped = true;
                break;
            }
        }
        if (clipped) {
            continue;
        }
        let c = clamp(vec3<i32>(floor((p - lo) / cell)), vec3<i32>(0), vec3<i32>(n) - 1);
        sum += gridDensity(c) * part;

        if (sum >= uObject.uOpticalDepth) {
            let clip = uObject.uViewProjection * vec4<f32>(origin + dir * (t + part), 1.0);
            return clamp(clip.z / clip.w, 0.0, 1.0);
        }
    }
    return 0.0;
}

@fragment
fn fragmentMain(in: VertexOutput) -> @location(0) vec4<f32> {
    let size = vec2<i32>(textureDimensions(tPreviousLevel));
    let s = vec2<f32>(size);
    let start = ((in.position.xy - 0.5) * uObject.uInvSize + uObject.uRect.xy) * s;
    let end = ((in.position.xy + 0.5) * uObject.uInvSize + uObject.uRect.xy) * s;
    let lo = clamp(vec2<i32>(floor(start)), vec2<i32>(0), size - 1);
    let hi = clamp(vec2<i32>(ceil(end)) - 1, lo, min(lo + 2, size - 1));
    var depth = 1.0;
    for (var y = lo.y; y <= hi.y; y++) {
        for (var x = lo.x; x <= hi.x; x++) {
            depth = min(depth, textureLoad(tPreviousLevel, vec2<i32>(x, y), 0).r);
        }
    }
    return vec4<f32>(max(depth, gridDepth(in.position.xy)));
}
`;

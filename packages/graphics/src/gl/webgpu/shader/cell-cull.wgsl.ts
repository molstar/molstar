/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author Alexander Rose <alexander.rose@weirdbyte.de>
 * @author David Sehnal <david.sehnal@gmail.com>
 */

import { clip_storage_wgsl } from './chunks/clip.wgsl.js';
import { lod_at_wgsl } from './chunks/lod.wgsl.js';
import { SharedCellBits, WorkgroupSegmentAlone } from '../../compute/cell-cull.js';
import { GroupUnseen, GroupWork } from '../../compute/instance-groups.js';
import { CulledData, CulledRegionAnyLevel } from '../../culled-data.js';

/**
 * The occlusion test of a sphere (world space, `occluded`) against a pyramid (`HiZSchema` in `cell-cull.ts`), as
 * `HiZPass.isOccluded` tests on the CPU
 */
export const hiz_occlusion_wgsl = /* wgsl */ `
// the occlusion test of \`HiZPass.isOccluded\` against the pyramid of the previous frame (depth reversed: near at 1)
fn hiZViewZ(depth: f32) -> f32 {
    let near = uParams.uHiZDepthRange.x;
    let far = uParams.uHiZDepthRange.y;
    if (uParams.uHiZProjection[2][3] == -1.0) {
        return -(near * far) / (near + (far - near) * depth);
    }
    return depth * (far - near) - far;
}

/**
 * the screen rectangle (min x, min y, max x, max y in [0, 1], y from the top) of a sphere at \`p\` (view space) by
 * projection \`P\`, as \`projectSphere\` (its off-axis terms: stereo's eyes)
 */
fn hiZProjectSphere(p: vec3<f32>, r: f32, P: mat4x4<f32>) -> vec4<f32> {
    if (P[2][3] == -1.0) {
        // Mara and McGuire 2013, as specialized by Kapoulkine (niagara)
        let pr = p * r;
        let pzr2 = p.z * p.z - r * r;
        let vx = sqrt(p.x * p.x + pzr2);
        let minx = ((vx * p.x - pr.z) / (vx * p.z + pr.x)) * P[0][0];
        let maxx = ((vx * p.x + pr.z) / (vx * p.z - pr.x)) * P[0][0];
        let vy = sqrt(p.y * p.y + pzr2);
        let miny = ((vy * p.y - pr.z) / (vy * p.z + pr.y)) * P[1][1];
        let maxy = ((vy * p.y + pr.z) / (vy * p.z - pr.y)) * P[1][1];
        let o = vec2<f32>(P[2][0] * -0.5, P[2][1] * 0.5);
        return vec4<f32>(maxx * -0.5 + 0.5, miny * 0.5 + 0.5, minx * -0.5 + 0.5, maxy * 0.5 + 0.5) + o.xyxy;
    }
    let minx = (p.x + r) * P[0][0];
    let maxx = (p.x - r) * P[0][0];
    let miny = (p.y + r) * P[1][1];
    let maxy = (p.y - r) * P[1][1];
    let o = vec2<f32>(P[3][0] * 0.5, P[3][1] * -0.5);
    return vec4<f32>(maxx * 0.5 + 0.5, miny * -0.5 + 0.5, minx * 0.5 + 0.5, maxy * -0.5 + 0.5) + o.xyxy;
}

fn hiZDepth(x: i32, y: i32) -> f32 {
    // (those of the backs negated)
    return hiZViewZ(abs(textureLoad(tHiZ, vec2<i32>(x, y), 0).r));
}

/**
 * whether a sphere is behind the pyramid in one view: its camera \`view\` and \`projection\`, its levels from \`x0\` over
 * \`xw\` of the pyramid's width (\`uHiZSplit\`); outside the view not occluded
 */
fn occludedIn(sphere: vec4<f32>, view: mat4x4<f32>, projection: mat4x4<f32>, x0: f32, xw: f32) -> bool {
    let vp = (view * vec4<f32>(sphere.xyz, 1.0)).xyz;
    let r = sphere.w * 1.2 + 1.52;
    let z = vp.z + r;
    if (-z < uParams.uHiZDepthRange.x) {
        return false;
    }
    var rect = hiZProjectSphere(vp, r, projection);
    if (uParams.uHiZBack != 0u) {
        // of the backs its part in view: close to the camera most of what is before them reaches past the border. Not
        // the fronts' in one phase (stereo): what the camera brings into view would show a frame late
        rect = vec4<f32>(max(rect.xy, vec2<f32>(0.0)), min(rect.zw, vec2<f32>(0.99999)));
        if (rect.x > rect.z || rect.y > rect.w) {
            return false;
        }
    }
    // within the view: its rectangle not reaching into the other view's levels
    if (rect.x < 0.0 || rect.y < 0.0 || rect.z >= 1.0 || rect.w >= 1.0) {
        return false;
    }
    let aabb = vec4<f32>(x0 + rect.x * xw, rect.y, x0 + rect.z * xw, rect.w);
    let w = aabb.z - aabb.x;
    let h = aabb.w - aabb.y;
    let pr = max(w * uParams.uHiZViewport.x, h * uParams.uHiZViewport.y);
    let levels = uParams.uHiZLevelCount;
    let minLevel = uParams.uHiZMinLevel;
    var lod = max(i32(ceil(log2(pr / 2.0))), minLevel);
    var ts = 0;
    var x0t = 0;
    var x1t = 0;
    var y0t = 0;
    var y1t = 0;
    // the texels the rectangle covers, at most two per axis: a level up where it straddles three
    loop {
        if (lod >= levels) {
            return false;
        }
        ts = 1 << u32(levels - 1 - lod);
        x0t = i32(floor(aabb.x * f32(ts)));
        x1t = i32(floor(aabb.z * f32(ts)));
        y0t = i32(floor(aabb.y * f32(ts)));
        y1t = i32(floor(aabb.w * f32(ts)));
        if (x1t - x0t <= 1 && y1t - y0t <= 1) {
            break;
        }
        lod += 1;
    }
    if (x0t < 0 || y0t < 0 || x1t >= ts || y1t >= ts) {
        return false;
    }
    // the levels from \`minLevel\` side by side: level i of size 2^(levels - 1 - i)
    var offset = 0;
    for (var i = minLevel; i < lod; i++) {
        offset += 1 << u32(levels - 1 - i);
    }
    if (uParams.uHiZBack != 0u) {
        // seen from behind: its farthest point nearer than all of the backs
        let b = vp.z - r;
        return b >= hiZDepth(x0t + offset, y0t) && b >= hiZDepth(x1t + offset, y0t) &&
            b >= hiZDepth(x0t + offset, y1t) && b >= hiZDepth(x1t + offset, y1t);
    }
    return z <= hiZDepth(x0t + offset, y0t) && z <= hiZDepth(x1t + offset, y0t) && z <= hiZDepth(x0t + offset, y1t) &&
        z <= hiZDepth(x1t + offset, y1t);
}

/** behind the pyramid: in its view, and in its second where it has one (\`uHiZSplit\` under 1, stereo's right eye) */
fn occluded(sphere: vec4<f32>) -> bool {
    if (uParams.uHiZ == 0u) {
        return false;
    }
    let split = uParams.uHiZSplit;
    if (!occludedIn(sphere, uParams.uHiZView, uParams.uHiZProjection, 0.0, split)) {
        return false;
    }
    return split >= 1.0 ||
        occludedIn(sphere, uParams.uHiZSecondView, uParams.uHiZSecondProjection, split, 1.0 - split);
}
`;

/** The tests of a sphere (a cell's, an instance's) both kernels make (`SphereTestSchema` in `cell-cull.ts`) */
const sphere_test_wgsl = /* wgsl */ `
${lod_at_wgsl}
${hiz_occlusion_wgsl}
${clip_storage_wgsl('segmentData', 'u32(uParams.uClipBase)', 'uParams.uClipObjectCount')}
/** a sphere of the object as drawn: moved by its transient transform (\`uObjectTransform\`, the identity at rest) */
fn moved(sphere: vec4<f32>) -> vec4<f32> {
    let center = uParams.uObjectTransform * vec4<f32>(sphere.xyz, 1.0);
    return vec4<f32>(center.xyz, sphere.w * uParams.uObjectScale);
}

fn outside(plane: vec4<f32>, sphere: vec4<f32>) -> bool {
    return dot(plane.xyz, sphere.xyz) + plane.w < -sphere.w;
}

/** a sphere in the frustum and the object's distance range */
fn inFrustum(sphere: vec4<f32>) -> bool {
    if (outside(uParams.uPlane0, sphere) || outside(uParams.uPlane1, sphere) || outside(uParams.uPlane2, sphere) ||
        outside(uParams.uPlane3, sphere) || outside(uParams.uPlane4, sphere) || outside(uParams.uPlane5, sphere)) {
        return false;
    }
    let d = dot(uParams.uCameraPlane.xyz, sphere.xyz) + uParams.uCameraPlane.w;
    let range = uParams.uLodRange;
    return !(range.z > 0.0 && (d + sphere.w < range.x || d - sphere.w > range.y));
}

/** a sphere in the frustum and the object's distance range, not behind the pyramid */
fn inView(sphere: vec4<f32>) -> bool {
    return inFrustum(sphere) && !occluded(sphere);
}

/** in a cell's levels: its instances go into the ghost's region too (\`uGhostRegion\`) */
const GhostBit = 0x10000u;

/** vec4s of a segment's row of \`segmentData\` (\`CullSegmentFloats\`) */
const SegmentVec4s = 4u;

/** level \`j\`'s distance range (x, y) and more (\`uLevels\`, levels from 4 \`uLevels2\`) */
fn cullLevel(j: u32) -> vec4<f32> {
    if (j < 4u) {
        return uParams.uLevels[j];
    }
    return uParams.uLevels2[min(j - 4u, 3u)];
}

/** segment \`segment\`'s scale of level \`j\` (\`tSegment\`'s) */
fn segmentScale(segment: u32, j: u32) -> f32 {
    if (j < 4u) {
        return segmentData[segment * SegmentVec4s + 2u][j];
    }
    return segmentData[segment * SegmentVec4s + 3u][min(j - 4u, 3u)];
}

/**
 * Whether a sphere is the ghost's (\`uGhostRegion\`): in the frustum, reached by the clip objects (clipped whole or cut;
 * with none classified, a clipping layer's, all, the vertex stage deciding). Not tested against the pyramid: the ghost
 * is filled in the first phase only, against the last frame's, and no second phase takes back what that culled wrongly
 */
fn ghostSphere(sphere: vec4<f32>) -> bool {
    return inFrustum(sphere) && (uParams.uClipObjectCount == 0 || clipSphereClass(sphere.xyz, sphere.w, 0) != 0u);
}

/**
 * The levels (bits) a sphere is drawn at: those whose distance range it overlaps, none outside the frustum or the
 * object's distance range, behind the pyramid, or clipped whole by the clip objects (one level without levels)
 */
fn sphereLevels(sphere: vec4<f32>) -> u32 {
    if (!inView(sphere)) {
        return 0u;
    }
    let d = dot(uParams.uCameraPlane.xyz, sphere.xyz) + uParams.uCameraPlane.w;
    // clipped whole by the clip objects (without a clipping layer: none exempt)
    if (uParams.uClipObjectCount > 0 && clipSphereClass(sphere.xyz, sphere.w, 0) == 2u) {
        return 0u;
    }
    let levels = u32(uParams.uLevelCount);
    if (levels == 0u) {
        return 1u;
    }
    var mask = 0u;
    for (var j = 0u; j < levels; j++) {
        let level = cullLevel(j);
        // over the spread of its instances' distances (\`levelSpreadAt\`: the vertex stage tells which)
        if (!((d + sphere.w) * (1.0 + 0.5 * uParams.uLevelSpread) < level.x || (d - sphere.w) * (1.0 - 0.5 * uParams.uLevelSpread) > level.y)) {
            mask |= 1u << j;
        }
    }
    return mask;
}
`;

/**
 * Per cell: its sphere tested against the frustum and the object's distance range as `cullSegment` tests cells; the
 * levels whose distance range it overlaps as bits (see `cell-cull.ts`)
 */
export const cell_cull_wgsl = /* wgsl */ `
${sphere_test_wgsl}
@compute @workgroup_size(WorkgroupSizeX)
fn main(@builtin(global_invocation_id) id: vec3<u32>, @builtin(num_workgroups) groups: vec3<u32>) {
    // rows of workgroups past the per-dimension limit (\`getDispatchSize\`)
    let cell = id.x + id.y * groups.x * WorkgroupSizeX;
    if (cell >= u32(uParams.uCellCount)) {
        return;
    }
    // an empty cell (\`scene-cells.ts\`): no instances to draw
    if (cellSpheres[cell].w < 0.0) {
        cellLevels[cell] = 0u;
        return;
    }
    let sphere = moved(cellSpheres[cell]);
    var bits = sphereLevels(sphere);
    if (uParams.uGhostRegion > 0 && ghostSphere(sphere)) {
        bits |= GhostBit;
    }
    cellLevels[cell] = bits;
}
`;

/**
 * Per group of instances (see `instance-groups.ts`): listed where its sphere is in view as a cell's, or the ghost's; the
 * first phase notes which it lists, the second lists with each whether it did
 */
export const instance_groups_wgsl = /* wgsl */ `
${sphere_test_wgsl}
@compute @workgroup_size(WorkgroupSizeX)
fn main(@builtin(global_invocation_id) id: vec3<u32>, @builtin(num_workgroups) groups: vec3<u32>) {
    // rows of workgroups past the per-dimension limit (\`getDispatchSize\`)
    let g = id.x + id.y * groups.x * WorkgroupSizeX;
    let count = u32(uParams.uGroupCount);
    if (g >= count) {
        return;
    }
    let sphere = moved(groupSpheres[g]);
    var listed = inView(sphere) &&
        !(uParams.uClipObjectCount > 0 && clipSphereClass(sphere.xyz, sphere.w, 0) == 2u);
    let seen = ${GroupWork.List}u + count + g;
    var word = g;
    if (uParams.uPhase == 0) {
        listed = listed || (uParams.uGhostRegion > 0 && ghostSphere(sphere));
        atomicStore(&groupWork[seen], select(0u, 1u, listed));
    } else if (atomicLoad(&groupWork[seen]) == 0u) {
        word |= ${GroupUnseen}u;
    }
    if (listed) {
        let k = atomicAdd(&groupWork[${GroupWork.Cursor}], 1u);
        atomicStore(&groupWork[${GroupWork.List}u + k], word);
    }
}
`;

/** The copy's workgroups, one a group listed, in rows of `uGroupRow`; the list begun anew for the next phase */
export const instance_group_args_wgsl = /* wgsl */ `
@compute @workgroup_size(WorkgroupSizeX)
fn main() {
    let n = groupWork[${GroupWork.Cursor}];
    let row = u32(uParams.uGroupRow);
    groupWork[${GroupWork.Count}] = n;
    groupWork[${GroupWork.Cursor}] = 0u;
    groupArgs[0] = min(n, row);
    groupArgs[1] = (n + row - 1u) / row;
    groupArgs[2] = 1u;
}
`;

/**
 * The segment of instance \`i\` (\`segmentData\`, \`CullSegmentFloats\`: their first instances ascending) and the
 * instance's index in the data the draws read (\`CulledData\`: its slot). The segment is the last to start at or before
 * it, between that of its workgroup's first instance and the next's (\`uWorkgroupBase\`, \`getWorkgroupSegments\`); in a
 * workgroup of one segment, as most, both of the workgroup's row alone
 */
export const instance_segment_wgsl = /* wgsl */ `
fn workgroupRow(w: u32) -> vec2<u32> {
    let v = bitcast<vec4<u32>>(segmentData[u32(uParams.uWorkgroupBase) + w / 2u]);
    return select(v.xy, v.zw, (w & 1u) != 0u);
}
fn workgroupSegment(w: u32) -> u32 {
    return workgroupRow(w).x & ~${WorkgroupSegmentAlone}u;
}
fn instanceSegment(i: u32) -> vec2<u32> {
    let w = i / WorkgroupSizeX;
    let row = workgroupRow(w);
    var lo = row.x & ~${WorkgroupSegmentAlone}u;
    if (lo != row.x) {
        return vec2<u32>(lo, i + row.y);
    }
    var hi = workgroupSegment(w + 1u);
    while (lo < hi) {
        let mid = (lo + hi + 1u) / 2u;
        if (bitcast<u32>(segmentData[mid * 4u + 1u].z) <= i) { lo = mid; } else { hi = mid - 1u; }
    }
    return vec2<u32>(lo, i + bitcast<u32>(segmentData[lo * 4u + 1u].w));
}
`;

/**
 * Per instance of a drawn cell: its own sphere tested as the cell's (finer: the instances of a cell are drawn at fewer
 * levels, or culled), its index written into a slot of its segment's region at each level of both. The
 * instances of a workgroup are consecutive, mostly of one segment: those of the workgroup's first segment take their
 * slots from a workgroup counter, reserved by one global atomic per level (100k instances on a counter per segment
 * contend otherwise); the others take theirs from the global counter
 */
export const instance_copy_wgsl = /* wgsl */ `
${sphere_test_wgsl}
${CulledData.wgsl('data')}
${instance_segment_wgsl}

var<workgroup> wgCount: atomic<u32>;
var<workgroup> wgBase: u32;
var<workgroup> wgNearest: atomic<u32>;

/**
 * the sphere of slot \`i\` (\`CulledData\`) of \`segment\`: its invariant sphere transformed, by the largest scale; as
 * drawn (\`moved\`)
 */
fn instanceSphere(i: u32, segment: u32) -> vec4<f32> {
    let s = segmentData[segment * SegmentVec4s];
    // the transform's rows (\`affine-rows.ts\`)
    let rows = culledRows(i);
    let r0 = rows[0];
    let r1 = rows[1];
    let r2 = rows[2];
    let center = vec3<f32>(dot(r0.xyz, s.xyz) + r0.w, dot(r1.xyz, s.xyz) + r1.w, dot(r2.xyz, s.xyz) + r2.w);
    let c0 = vec3<f32>(r0.x, r1.x, r2.x);
    let c1 = vec3<f32>(r0.y, r1.y, r2.y);
    let c2 = vec3<f32>(r0.z, r1.z, r2.z);
    return moved(vec4<f32>(center, s.w * sqrt(max(dot(c0, c0), max(dot(c1, c1), dot(c2, c2))))));
}

/**
 * Whether the sphere raster draws the instance with sphere \`sphere\` of \`segment\` at level \`j\` (\`uRasterRadius\` above
 * 0): in front of the near plane, its segment's largest sphere at the level's scale at most \`uRasterRadius\` pixels
 * across at its nearest point; it then goes into the level's raster region, not the impostors'
 */
fn rasterized(sphere: vec4<f32>, segment: u32, j: u32, spread: f32, anyLevel: bool) -> bool {
    if (uParams.uRasterRadius <= 0.0) {
        return false;
    }
    let s = segmentData[segment * SegmentVec4s];
    if (s.w <= 0.0) {
        return false;
    }
    let r = segmentData[segment * SegmentVec4s + 1u].y * (sphere.w / s.w) * segmentScale(segment, j);
    // its spheres' centers at least at the level's minimum distance over its factor \`spread\` (closer ones the level
    // culls, \`levelSpreadAt\`; none of \`anyLevel\`) and in the instance
    let d = max(dot(uParams.uCameraPlane.xyz, sphere.xyz) + uParams.uCameraPlane.w - sphere.w,
        select(cullLevel(j).x / spread, 0.0, anyLevel));
    // in front of the near plane by the camera's own plane (\`uRasterPlane\`: the levels' may be frozen), unclamped
    let own = dot(uParams.uRasterPlane.xyz, sphere.xyz) + uParams.uRasterPlane.w - sphere.w;
    if (own - r <= uParams.uRasterNear) {
        return false;
    }
    // the tangents from the eye, as the raster's bounds; orthographic its radius (\`isRasterSize\`)
    let extent = select(sqrt(max(d * d - r * r, 0.0)), 1.0, uParams.uRasterOrtho != 0.0);
    return r * uParams.uRasterScale <= uParams.uRasterRadius * extent;
}

/**
 * The levels (bits) an instance of sphere \`sphere\` is drawn at where they are ranges of its indices (a mesh's,
 * \`uLevelRanges\`): those whose range holds its nearest point's distance times its factor \`spread\`
 * (\`levelSpreadAt\`), as the vertex stage draws it at one and
 * drops it from the others' draws (\`cull_level_instance_wgsl\`; two over a fade's band, and within a hair of a
 * boundary, where the vertex stage tells); a band by each part's distance (\`uLevelRanges\` 2, \`dLevelBand\`) every
 * level its extent reaches, its nearest point to its farthest, as the vertex stage keeps it. By its member's own starts
 * where it has them (\`memberLodRange\`): the object's ranges are all members' together, several at one distance, an
 * instance copied to each shaded once a level and drawn by one. All of them for other levels
 */
fn nearestLevels(sphere: vec4<f32>, slot: u32, spread: f32) -> u32 {
    if (uParams.uLevelRanges == 0) {
        return 0xffffffffu;
    }
    let center = dot(uParams.uCameraPlane.xyz, sphere.xyz) + uParams.uCameraPlane.w;
    let d = max(center - sphere.w, 0.0) * spread;
    let reach = select(d, (center + sphere.w) * spread, uParams.uLevelRanges == 2);
    let hair = 0.001 * d + 0.001;
    let starts = culledSegmentLevelStarts(culledPart(slot));
    let own = starts[0] > 0.0;
    var mask = 0u;
    for (var j = 0u; j < u32(uParams.uLevelCount); j++) {
        var level = cullLevel(j).xy;
        if (own) {
            level = memberLodRange(starts, i32(j), uParams.uLodView.xy, uParams.uLodView.z);
        }
        if (reach >= level.x - hair && d < level.y + hair) {
            mask |= 1u << j;
        }
    }
    return mask;
}

/** where instances of \`segment\` at level \`j\` (from \`uRasterLevels\` on the raster's) go: their counter and their region's first slot (\`uTargetBase\`) */
fn copyTarget(j: u32, segment: u32) -> vec2<u32> {
    let k = j * u32(uParams.uSegmentCount) + segment;
    if (uParams.uTargetBase == 0) {
        let first = bitcast<u32>(segmentData[segment * SegmentVec4s + 1u].x);
        return vec2<u32>(k, j * u32(uParams.uInstanceCount) + first);
    }
    let v = bitcast<vec4<u32>>(segmentData[u32(uParams.uTargetBase) + k / 2u]);
    return select(v.xy, v.zw, (k & 1u) != 0u);
}

/** the slots of the region of counter \`k\` (\`uCapacityBase\`) */
fn regionRoom(k: u32) -> u32 {
    if (uParams.uCapacityBase == 0) {
        return 0xffffffffu;
    }
    return bitcast<vec4<u32>>(segmentData[u32(uParams.uCapacityBase) + k / 4u])[k % 4u];
}

/** the instance of slot \`i\` into place \`t\` of a region */
fn copyInstance(i: u32, t: u32) {
    indices[t] = i;
}

/**
 * Whether the near plane (the frustum's last, a little more: its caps test the camera's) or a clip object may cut an
 * instance drawn: it goes into the cut regions too (\`uCutBase\`)
 */
fn isCut(sphere: vec4<f32>) -> bool {
    return dot(uParams.uPlane5.xyz, sphere.xyz) + uParams.uPlane5.w < sphere.w * 1.001 ||
        (uParams.uClipObjectCount > 0 && clipSphereClass(sphere.xyz, sphere.w, 0) == 1u);
}

/** the instance of slot \`i\` into the cut region of counter \`k\`: past its room counted alone (\`cull_args_wgsl\`) */
fn copyCut(i: u32, k: u32) {
    let slot = atomicAdd(&counters[u32(uParams.uCutCounters) + k], 1u);
    let v = bitcast<vec4<u32>>(segmentData[u32(uParams.uCutBase) + k / 2u]);
    let region = select(v.xy, v.zw, (k & 1u) != 0u);
    if (slot < region.y) {
        copyInstance(i, region.x + slot);
    }
}

@compute @workgroup_size(WorkgroupSizeX)
fn main(
    @builtin(global_invocation_id) id: vec3<u32>,
    @builtin(local_invocation_index) local: u32,
    @builtin(workgroup_id) wid: vec3<u32>,
    @builtin(num_workgroups) groups: vec3<u32>,
) {
    // rows of workgroups past the per-dimension limit (\`getDispatchSize\`)
    let item = wid.x + wid.y * groups.x;
    var workgroup = item;
    var listed = true;
    // whether the first phase wrote what it drew of these
    var seen = true;
    if (uParams.uGroupCount != 0) {
        listed = item < groupWork[${GroupWork.Count}];
        let word = groupWork[${GroupWork.List}u + item];
        workgroup = word & ~${GroupUnseen}u;
        seen = workgroup == word;
    }
    let instance = workgroup * WorkgroupSizeX + local;
    let instanceCount = u32(uParams.uInstanceCount);
    let segmentCount = u32(uParams.uSegmentCount);
    let valid = listed && instance < instanceCount;
    var mask = 0u;
    var segment = 0u;
    // its index in the data the draws read (\`instanceSlot\`), what the regions hold
    var own = instance;
    var sphere = vec4<f32>(0.0);
    // its factor on its distance (\`levelSpreadAt\` of its rows, as the vertex stage's)
    var spread = 1.0;
    var ghost = false;
    if (valid) {
        // of its own cells by instance (its segment looked for in a drawn cell alone), of a list's by slot
        if (uParams.uSharedCells != 0) {
            let place = instanceSegment(instance);
            segment = place.x;
            own = place.y;
        }
        let at = own;
        let cell = instanceCells[at];
        let drawnBit = 1u << u32(uParams.uDrawnBit);
        let bits = cellLevels[cell & ((1u << select(31u, ${SharedCellBits}u, uParams.uSharedCells != 0)) - 1u)];
        mask = bits & ~GhostBit;
        // the ghost's in the first phase only (its own, not of the frame's depth)
        let ghostCell = (bits & GhostBit) != 0u && uParams.uPhase == 0;
        // the second phase: those the first left out
        if (uParams.uPhase != 0 && seen && (cell & drawnBit) != 0u) {
            mask = 0u;
        }
        if (mask != 0u || ghostCell) {
            if (uParams.uSharedCells == 0) {
                let place = instanceSegment(instance);
                segment = place.x;
                own = place.y;
            }
            sphere = instanceSphere(own, segment);
            let rows = culledRows(own);
            spread = levelSpreadAt(vec3<f32>(rows[0].w, rows[1].w, rows[2].w), uParams.uLevelSpread);
            mask &= sphereLevels(sphere) & nearestLevels(sphere, own, spread);
            // clipped by its center, as the vertex stage clips instances (\`clip_instance_wgsl\`)
            let centerClipped = uParams.uClipInstance != 0 && clipTest(sphere.xyz, 0);
            if (centerClipped) {
                mask = 0u;
            }
            ghost = ghostCell && ghostSphere(sphere) && (uParams.uClipInstance == 0 || centerClipped);
        }
        // written where it changed: at rest none
        if (uParams.uPhase == 0 && (mask != 0u) != ((cell & drawnBit) != 0u)) {
            instanceCells[at] = cell ^ drawnBit;
        }
    }
    // the ghost's instances into its region (by the global counters), drawn whatever their distance; those at their
    // member's far level alone (the last) into the region after it
    if (ghost) {
        var far = 0u;
        if (uParams.uGhostFar != 0 && nearestLevels(sphere, own, spread) == 1u << u32(uParams.uLevelCount - 1)) {
            far = 1u;
        }
        let k = u32(uParams.uGhostRegion) + far;
        let slot = atomicAdd(&counters[k * segmentCount + segment], 1u);
        let first = bitcast<u32>(segmentData[segment * SegmentVec4s + 1u].x);
        copyInstance(own | ${CulledRegionAnyLevel}u, u32(uParams.uGhostStart) + far * instanceCount + first + slot);
    }
    let rasterBase = u32(uParams.uRasterLevels);
    // the segment of the workgroup's first instance (a valid one, but past the list of groups: nothing copied there)
    let wgSegment = workgroupSegment(workgroup);
    var o = own;
    // a region it has no room in: into the coarsest level's, the last (\`CulledRegionAnyLevel\`)
    var full = false;
    let cut = uParams.uCutBase != 0 && mask != 0u && isCut(sphere);
    // the segment's nearest instance drawn (\`nearest\`): the workgroup's first segment's by one global atomic
    if (uParams.uNearest != 0) {
        var near = 0u;
        if (mask != 0u) {
            let d = dot(uParams.uCameraPlane.xyz, sphere.xyz) + uParams.uCameraPlane.w - sphere.w;
            near = 0xffffffffu - bitcast<u32>(abs(max(d, 0.0) * spread));
        }
        if (local == 0u) {
            atomicStore(&wgNearest, 0u);
        }
        workgroupBarrier();
        if (near != 0u) {
            if (segment == wgSegment) {
                atomicMax(&wgNearest, near);
            } else {
                atomicMax(&nearest[segment], near);
            }
        }
        workgroupBarrier();
        if (local == 0u) {
            let most = atomicLoad(&wgNearest);
            if (most != 0u) {
                atomicMax(&nearest[wgSegment], most);
            }
        }
    }
    // as many passes as the object's levels (uniform: the barriers' control flow)
    let levelPasses = max(u32(uParams.uLevelCount), 1u);
    for (var j = 0u; j < levelPasses; j++) {
        // whole at the coarsest level from where it found no room, not in part at the levels between
        // (told as in view at a level of no triangles all the same, \`nearest\`, but not listed)
        var drawn = !full && (mask & (1u << j)) != 0u && segmentScale(segment, j) != 0.0;
        if (full && j == levelPasses - 1u) {
            drawn = true;
            o = own | ${CulledRegionAnyLevel}u;
        }
        // the raster's instances into its regions after the levels' (by the global counters)
        if (drawn && rasterized(sphere, segment, j, spread, o != own)) {
            let rasterTo = copyTarget(rasterBase + j, segment);
            let slot = atomicAdd(&counters[rasterTo.x], 1u);
            if (slot < regionRoom(rasterTo.x)) {
                copyInstance(o, rasterTo.y + slot);
            } else {
                full = true;
            }
            drawn = false;
        }
        if (local == 0u) {
            atomicStore(&wgCount, 0u);
        }
        workgroupBarrier();
        // those of the first segment's counter (others of its class too) by one global atomic
        let wgTarget = copyTarget(j, wgSegment);
        var copyTo = wgTarget;
        if (drawn && segment != wgSegment) {
            copyTo = copyTarget(j, segment);
        }
        let firstTarget = copyTo.x == wgTarget.x;
        var slot = 0u;
        if (drawn && firstTarget) {
            slot = atomicAdd(&wgCount, 1u);
        }
        workgroupBarrier();
        if (local == 0u) {
            let total = atomicLoad(&wgCount);
            if (total > 0u) {
                wgBase = atomicAdd(&counters[wgTarget.x], total);
            }
        }
        workgroupBarrier();
        if (drawn) {
            if (firstTarget) {
                slot += wgBase;
            } else {
                slot = atomicAdd(&counters[copyTo.x], 1u);
            }
            if (slot < regionRoom(copyTo.x)) {
                copyInstance(o, copyTo.y + slot);
                if (cut) {
                    copyCut(o, copyTo.x);
                }
            } else {
                full = true;
            }
        }
        workgroupBarrier();
    }
}
`;

/**
 * Per (level, segment) record, and (level, class) after them, the instances drawn as its instance count. The second
 * phase (\`uPhase\`): those of the first phase's on in a record of \`second\`, the record the sum for the frame's later passes.
 * With each its record of the cut copies (\`uCutBase\`), past their region's room all of the record's
 */
export const cull_args_wgsl = /* wgsl */ `
@compute @workgroup_size(WorkgroupSizeX)
fn main(@builtin(global_invocation_id) id: vec3<u32>, @builtin(num_workgroups) groups: vec3<u32>) {
    // rows of workgroups past the per-dimension limit (\`getDispatchSize\`)
    let k = id.x + id.y * groups.x * WorkgroupSizeX;
    if (k >= u32(uParams.uRecordCount)) {
        return;
    }
    // those of the classes after the segments', of other records
    let classBase = u32(uParams.uClassBase);
    let isClass = k >= classBase;
    let words = select(u32(uParams.uRecordWords), u32(uParams.uClassWords), isClass);
    let o = select(k * words, classBase * u32(uParams.uRecordWords) + (k - classBase) * words, isClass);
    // those past the region's room are in the coarsest level's
    var count = counters[k];
    if (uParams.uCapacityBase != 0) {
        count = min(count, bitcast<vec4<u32>>(segmentData[u32(uParams.uCapacityBase) + k / 4u])[k % 4u]);
    }
    let start = args[o + words - 1u];
    let first = args[o + 1u];
    if (uParams.uPhase != 0) {
        second[o + 1u] = count - first;
        second[o + words - 1u] = start + first;
    }
    args[o + 1u] = count;

    if (uParams.uCutBase == 0) {
        return;
    }
    let v = bitcast<vec4<u32>>(segmentData[u32(uParams.uCutBase) + k / 2u]);
    let region = select(v.xy, v.zw, (k & 1u) != 0u);
    let c = o + u32(uParams.uCutWords);
    let cut = counters[u32(uParams.uRecordCount) + k];
    let isShort = cut > region.y;
    if (uParams.uPhase != 0) {
        // (one short in the first phase is in the second: the counters go on)
        let before = select(args[c + 1u], first, isShort);
        second[c + 1u] = select(cut, count, isShort) - before;
        second[c + words - 1u] = select(region.x, start, isShort) + before;
    }
    args[c + 1u] = select(cut, count, isShort);
    args[c + words - 1u] = select(region.x, start, isShort);
}
`;

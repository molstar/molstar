/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author Alexander Rose <alexander.rose@weirdbyte.de>
 */

import {
  PagedCullGroupArgs,
  PagedCullGroupsWorkgroup,
  PagedCullMaxRow,
  PagedCullOrderBuckets,
  PagedCullPageSize,
  PagedCullWorkgroupKeys,
  PagedEntryLevelShift,
  PagedEntryLevelsShift,
  PagedEntryPageMask,
  PagedRelayArgs,
  PagedRelayHeader,
  PagedRelayoutSlack,
} from '../../compute/paged-cull.js';
import { NoPageMember } from '../../compute/page-members.js';
import { PagedCopyShift, PagedSegmentMask } from '../../culled-data.js';
import { hiz_occlusion_wgsl } from './cell-cull.wgsl.js';
import { clip_storage_wgsl } from './chunks/clip.wgsl.js';
import { level_band_wgsl } from './chunks/level-dither.wgsl.js';
import { level_spread_wgsl } from './chunks/lod.wgsl.js';
import { spacing_wgsl } from '../../lod-pixels.js';
import {
  paged_stages_wgsl,
  StageFadeMask,
  StageLargest,
  StageNear,
  StageObject,
  StageReach,
  StoreClasses,
} from '../../compute/paged-stages.js';

/** What the passes share: the store's constants */
const common_wgsl = /* wgsl */ `
const PageSize = ${PagedCullPageSize}u;
const WgKeys = ${PagedCullWorkgroupKeys}u;
const NoIndex = 0xffffffffu;

/** a page's place (\`uPlacesBase\`): its first pose slot, its particles' and its members' first word in \`values\` */
fn placeOf(page: u32) -> vec4<u32> {
    return tables[u32(uParams.uPlacesBase) + page];
}

/** a particle's member (NoIndex: left out), its scale, its run's word in \`values\` (NoIndex: a member a particle) */
struct Membership {
    member: u32,
    scale: f32,
    run: u32,
};

/** particle j of a page of record info \`info\`, its members from \`at\` (\`PageMembers\`): its run by a binary search */
fn membershipOf(info: vec4<u32>, at: u32, j: u32) -> Membership {
    var m: Membership;
    m.run = NoIndex;
    m.scale = 1.0;
    var scaleAt = j;
    if (info.y == 0u) {
        m.member = (values[at + j / 2u] >> (16u * (j % 2u))) & 0xffffu;
    } else {
        // the last run whose first is at most j
        var lo = at;
        var hi = at + info.y - 1u;
        while (lo < hi) {
            let mid = (lo + hi + 1u) / 2u;
            if ((values[mid] >> 16u) <= j) { lo = mid; } else { hi = mid - 1u; }
        }
        m.run = lo;
        m.member = runMember(lo);
        scaleAt = lo - at;
    }
    if (m.member == ${NoPageMember}u) {
        m.member = NoIndex;
    }
    if (info.x > 0u) {
        m.scale = bitcast<f32>(values[at + info.x + scaleAt]);
    }
    return m;
}
fn runMember(run: u32) -> u32 {
    return values[run] & 0xffffu;
}

/**
 * a particle's words of position (a grid's two, float32's three) and of rotation (none, float32's four, snorm16's
 * two)
 */
fn positionWords() -> u32 {
    return select(3u, 2u, uParams.uPositions == 0);
}
fn rotationWords() -> u32 {
    return select(select(0u, 4u, uParams.uRotations == 1), 2u, uParams.uRotations == 2);
}

/** the position of particle j of a page, its values from \`at\` and its grid \`grid\`, as stored */
fn positionOf(at: u32, j: u32, grid: vec4<f32>) -> vec3<f32> {
    if (uParams.uPositions == 0) {
        // on a grid (\`GridPositions\`): 21 bits an axis in two words
        let o = at + j * 2u;
        let w0 = values[o];
        let w1 = values[o + 1u];
        let steps = vec3<u32>(w0 & 0x1fffffu, (w0 >> 21u) | ((w1 & 0x3ffu) << 11u), (w1 >> 10u) & 0x1fffffu);
        return grid.xyz + grid.w * vec3<f32>(steps);
    }
    let o = at + j * 3u;
    return bitcast<vec3<f32>>(vec3<u32>(values[o], values[o + 1u], values[o + 2u]));
}

/** the unit rotation of store index \`index\`, as stored (the identity where none) */
fn rotationOf(index: u32) -> vec4<f32> {
    let page = index / PageSize;
    // (a page its particles' positions, then their rotations)
    let count = tables[page * 4u + 1u].z;
    let o = placeOf(page).y + count * positionWords() + (index % PageSize) * rotationWords();
    var q = vec4<f32>(0.0, 0.0, 0.0, 1.0);
    if (uParams.uRotations == 1) {
        q = bitcast<vec4<f32>>(vec4<u32>(values[o], values[o + 1u], values[o + 2u], values[o + 3u]));
    } else if (uParams.uRotations == 2) {
        q = vec4<f32>(unpack2x16snorm(values[o]), unpack2x16snorm(values[o + 1u]));
    }
    let n = length(q);
    return select(vec4<f32>(0.0, 0.0, 0.0, 1.0), q / n, n > 0.0);
}
`;

/**
 * A page store's particle composed (see `paged-cull.ts`), when its page is written: its member
 * (`membershipOf`), its position and rotation as stored (`composePages`; one without pose slots a template's page, its
 * copies' poses composed by the cull from its values),
 * its pose (`t = p - s R c`, the unit quaternion) at its slot: `t` and the scale, the quaternion snorm16, its store
 * index, its member (a target the placement left out: none of its own, its slot not written); a workgroup a
 * group of a page's particles (`WorkgroupSizeX`, the cull's), its instances' centers' box into `groupBoxes` (two vec4s
 * a group; none: min above max), a page's with pose slots or not
 */
export const paged_cull_compose_wgsl = /* wgsl */ `
${common_wgsl}
/**
 * the particle of thread g composed (its pose written where it has a slot), its center and its scale where it has an
 * instance, else 0
 */
fn compose(g: u32) -> vec4<f32> {
    let b = g / PageSize;
    if (b >= u32(uParams.uComposeCount)) {
        return vec4<f32>(0.0);
    }
    let page = composePages[b];
    let place = placeOf(page);
    let poseFirst = place.x;
    let j = g % PageSize;
    let info = tables[page * 4u + 1u];
    if (j >= info.z) {
        return vec4<f32>(0.0);
    }
    let posed = poseFirst != NoIndex && poseFirst + j < u32(uParams.uPoseRoom);
    let o = u32(uParams.uPoseBase) + (poseFirst + j) * 2u;
    let index = page * PageSize + j;
    let grid = bitcast<vec4<f32>>(tables[page * 4u]);
    let m = membershipOf(info, place.z, j);
    let member = m.member;
    let scale = m.scale;
    // no instance of its own: its slot not written (another culler of the poses may draw it)
    if (member == NoIndex) {
        return vec4<f32>(0.0);
    }
    let p = positionOf(place.y, j, grid);
    if (!posed) {
        return vec4<f32>(p, scale);
    }
    let q = rotationOf(index);
    // R c: c + 2 w (q × c) + 2 q × (q × c)
    let c = bitcast<vec4<f32>>(tables[u32(uParams.uMembersBase) + member]).xyz;
    let tc = 2.0 * cross(q.xyz, c);
    let rc = c + q.w * tc + cross(q.xyz, tc);
    let t = p - scale * rc;
    poses[o] = vec4<u32>(bitcast<vec3<u32>>(t), bitcast<u32>(scale));
    poses[o + 1u] = vec4<u32>(pack2x16snorm(q.xy), pack2x16snorm(q.zw), index, member);
    return vec4<f32>(p, scale);
}

var<workgroup> wgLo: array<vec3<f32>, WorkgroupSizeX>;
var<workgroup> wgHi: array<vec3<f32>, WorkgroupSizeX>;
var<workgroup> wgScale: array<f32, WorkgroupSizeX>;

@compute @workgroup_size(WorkgroupSizeX)
fn main(@builtin(global_invocation_id) gid: vec3<u32>, @builtin(local_invocation_index) lid: u32) {
    let g = gid.x + gid.y * u32(uParams.uRowThreads);
    let c = compose(g);
    // the group's box (a workgroup's particles, those of an instance): min and max by halves
    wgLo[lid] = select(vec3<f32>(3.4e38), c.xyz, c.w > 0.0);
    wgHi[lid] = select(vec3<f32>(-3.4e38), c.xyz, c.w > 0.0);
    wgScale[lid] = max(c.w, 0.0);
    for (var k = WorkgroupSizeX / 2u; k > 0u; k = k / 2u) {
        workgroupBarrier();
        if (lid < k) {
            wgLo[lid] = min(wgLo[lid], wgLo[lid + k]);
            wgHi[lid] = max(wgHi[lid], wgHi[lid + k]);
            wgScale[lid] = max(wgScale[lid], wgScale[lid + k]);
        }
    }
    let b = g / PageSize;
    if (lid == 0u && b < u32(uParams.uComposeCount)) {
        let group = composePages[b] * (PageSize / WorkgroupSizeX) + (g % PageSize) / WorkgroupSizeX;
        // its largest scale in w: its sphere padded by the largest reach times it (\`groupState\`)
        groupBoxes[group * 2u] = vec4<f32>(wgLo[0], wgScale[0]);
        groupBoxes[group * 2u + 1u] = vec4<f32>(wgHi[0], 0.0);
    }
}
`;

/**
 * The active entries and the copies (the select's and the cull's): an entry's page word and copy, a copy's pose,
 * sphere and level, the selected entries (\`uSelectedBase\`: a header vec4, their count in x, then an entry a vec4: its x)
 */
const entries_wgsl = /* wgsl */ `
${level_spread_wgsl}
${level_band_wgsl}
${spacing_wgsl}
/** active entry a's page word (two words an entry: its page and its levels, its copy) */
fn activeWord(a: u32) -> u32 {
    return tables[u32(uParams.uActiveBase) + a / 2u][(a % 2u) * 2u];
}

/** active entry a's page */
fn activePage(a: u32) -> u32 {
    return activeWord(a) & ${PagedEntryPageMask}u;
}

/** active entry a's copy: NoIndex a page drawn as it is, else a template's page placed by copy \`activeCopy(a)\` */
fn activeCopy(a: u32) -> u32 {
    return tables[u32(uParams.uActiveBase) + a / 2u][(a % 2u) * 2u + 1u];
}

/** copy c's pose: \`t\` (its scale 1 in w), its unit quaternion (f32 bits); its center and its template's spacing */
fn copyT(c: u32) -> vec3<f32> {
    return bitcast<vec4<f32>>(tables[u32(uParams.uCopiesBase) + 4u * c]).xyz;
}
fn copyQ(c: u32) -> vec4<f32> {
    return bitcast<vec4<f32>>(tables[u32(uParams.uCopiesBase) + 4u * c + 1u]);
}
fn copySphere(c: u32) -> vec4<f32> {
    return bitcast<vec4<f32>>(tables[u32(uParams.uCopiesBase) + 4u * c + 2u]);
}
/** copy c's template's radius about its center and its block's largest scale */
fn copyBounds(c: u32) -> vec2<f32> {
    return bitcast<vec4<f32>>(tables[u32(uParams.uCopiesBase) + 4u * c + 3u]).xy;
}

/** copy c's finest level drawn (its template's leaf pages not resident: 1, else 0) */
fn copyLeastLevel(c: u32) -> u32 {
    return u32(bitcast<vec4<f32>>(tables[u32(uParams.uCopiesBase) + 4u * c + 3u]).z);
}

/**
 * copy c's group: its template's copy of the same top particle in every block (its leaf block's and its levels'),
 * what a copy lacking leaf pages holds coarse or splits in all of them (\`lacking\`, \`paged-cull-wants\`)
 */
fn copyGroup(c: u32) -> u32 {
    return u32(bitcast<vec4<f32>>(tables[u32(uParams.uCopiesBase) + 4u * c + 3u]).w);
}

/** whether page p's values are written (a leaf page's: resident) */
fn isPageWritten(p: u32) -> bool {
    return tables[u32(uParams.uPlacesBase) + p].y != NoIndex;
}

/** v turned by the unit quaternion q: v + 2 w (q × v) + 2 q × (q × v) */
fn turnByQuat(q: vec4<f32>, v: vec3<f32>) -> vec3<f32> {
    let t = 2.0 * cross(q.xyz, v);
    return v + q.w * t + cross(q.xyz, t);
}

/** the point v of a template's frame where copy c places it */
fn copyPoint(c: u32, v: vec3<f32>) -> vec3<f32> {
    return copyT(c) + turnByQuat(copyQ(c), v);
}

fn inFrustum(s: vec4<f32>) -> bool {
    return !(outside(uParams.uPlane0, s.xyz, s.w) || outside(uParams.uPlane1, s.xyz, s.w) ||
        outside(uParams.uPlane2, s.xyz, s.w) || outside(uParams.uPlane3, s.xyz, s.w) ||
        outside(uParams.uPlane4, s.xyz, s.w) || outside(uParams.uPlane5, s.xyz, s.w));
}

/**
 * the largest error a template's coarse level may make at distance \`d\` (its own, the view's for orthographic) spread
 * by \`spread\`: \`uCoarsePixels\` pixels of the Å a pixel covers there, none under \`uCoarseBase\` (an atom the
 * pixel size across: a copy whole) (\`spacingAllowance\`)
 */
fn copyAllowance(d: f32, spread: f32) -> f32 {
    let depth = select(max(d, 1e-3), 1.0, uParams.uCoarseOrtho != 0) * spread;
    return spacingAllowance(depth / uParams.uCoarseScale, uParams.uCoarsePixels, uParams.uCoarseBase);
}

/**
 * the coarse level copy c draws its template at (of \`levels\`, 0 the template whole): level l, of its sample's spacing
 * its template's times 2^l (\`uCoarseScale\` pixels a unit), from its own distance, where that spacing is
 * \`uCoarsePixels\` pixels (\`spacingHalvings\`), at its center's distance spread by its placement, \`uCoarseBias\`
 * levels coarser from level 1 (a copy at level 0 whole under any bias); not finer than its least (\`copyLeastLevel\`: a copy whose leaf pages are not resident drawn at its first coarse level meanwhile)
 */
fn copyLevel(c: u32, levels: u32) -> u32 {
    if (levels == 0u) {
        return 0u;
    }
    let least = min(levels, copyLeastLevel(c));
    if (uParams.uCoarsePixels <= 0.0) {
        return least;
    }
    let s = copySphere(c);
    let center = moved(vec4<f32>(s.xyz, s.w));
    // spread by the copy's placement (\`levelSpreadAt\`): the copies at one distance change level over a range of
    // distances
    let allowance = copyAllowance(dot(uParams.uCameraPlane.xyz, center.xyz) + uParams.uCameraPlane.w,
        levelSpreadAt(copyT(c), uParams.uLevelSpread));
    // a budget's bias (\`uCoarseBias\`): a copy at level 1 or coarser a level coarser a step, its coarsest at most; one
    // at level 0 whole, split and wanting its leaves under any. Why: a copy filling the view drawn coarse is the error a
    // budget must not make; the far copies hold most of the primitives
    let l = spacingHalvings(center.w, allowance, levels);
    return max(least, min(levels, select(l, l + u32(uParams.uCoarseBias), l > 0u)));
}

/**
 * whether point \`p\` of copy c (as drawn) is on level 0's side of a split copy (\`paged-cull-select\`): its first
 * coarse level's spacing, its template's twice, more than its own distance allows (\`copyAllowance\`, as
 * \`copyLevel\` decides at the copy's center); its distance spread by the copy's factor (\`levelSpreadAt\` of \`copyT\`,
 * as \`copyLevel\`'s), never a particle's: the leaves and the sample are other particles, each by its own factor a far
 * leaf could be drawn by neither entry
 */
fn isNear(c: u32, p: vec3<f32>) -> bool {
    let spacing = copySphere(c).w * uParams.uObjectScale;
    let allowance = copyAllowance(dot(uParams.uCameraPlane.xyz, p) + uParams.uCameraPlane.w, levelSpreadAt(copyT(c), uParams.uLevelSpread));
    return !(2.0 * spacing <= allowance);
}

fn outside(plane: vec4<f32>, p: vec3<f32>, r: f32) -> bool {
    return dot(plane.xyz, p) + plane.w < -r;
}

/** a sphere of the object as drawn: moved by its transient transform (\`uObjectTransform\`, the identity at rest) */
fn moved(sphere: vec4<f32>) -> vec4<f32> {
    let center = uParams.uObjectTransform * vec4<f32>(sphere.xyz, 1.0);
    return vec4<f32>(center.xyz, sphere.w * uParams.uObjectScale);
}

/**
 * the selected entries the first phase's select chose (the header's y): those after it the second phase's select
 * appended (copies the first left out, occluded whole by the last frame's pyramid, shown by the frame's)
 */
fn firstSelected() -> u32 {
    return tables[u32(uParams.uSelectedBase)].y;
}

/** the k-th selected entry (an active entry's index), 0xffffffff past their count */
fn selectedEntry(k: u32) -> u32 {
    let base = u32(uParams.uSelectedBase);
    if (k >= tables[base].x) {
        return 0xffffffffu;
    }
    return tables[base + 1u + k].x;
}

/** whether the k-th selected entry is of a split copy (\`paged-cull-select\`: each level drawn on its side, \`isNear\`) */
fn selectedSplit(k: u32) -> bool {
    return tables[u32(uParams.uSelectedBase) + 1u + k].y != 0u;
}
`;

/**
 * the order bucket of an entry of copy c (\`uOrderNear\`, \`uOrderScale\`: the copies' depth range in the view over the
 * buckets, near first); a page drawn as it is the first's
 */
const order_wgsl = /* wgsl */ `
const OrderBuckets = ${PagedCullOrderBuckets}u;
fn bucketOf(c: u32) -> u32 {
    if (c == NoIndex) {
        return 0u;
    }
    let s = moved(vec4<f32>(copySphere(c).xyz, 0.0));
    let d = dot(uParams.uCameraPlane.xyz, s.xyz) + uParams.uCameraPlane.w;
    return u32(clamp((d - uParams.uOrderNear) * uParams.uOrderScale, 0.0, f32(OrderBuckets - 1u)));
}
`;

/** the phases proper (not the fallback's pass, \`uFallback\`: it marks nothing, has no ghost, tests every particle) */
const phases_wgsl = /* wgsl */ `
fn firstPhase() -> bool {
    return uParams.uPhase == 0 && uParams.uFallback == 0;
}
fn secondPhase() -> bool {
    return uParams.uPhase == 1 && uParams.uFallback == 0;
}
`;

/**
 * Group \`local\` of selected entry \`k\` (a page's group of \`WgKeys\` particles, its centers' box \`groupBoxes\`, the
 * compose's) tested whole, its sphere padded by the largest particle sphere (\`uMaxReach\`): outside the frustum or the
 * object's distance range none of its particles tested (1); against the pyramid in the first phase occluded none (1), the group marked (a bit a
 * group after the particles'); in the second a marked group occluded again none (1), else all its particles tested (2:
 * none of them marked in the first), one not occluded whole none where none of its particles is marked (1). Not with
 * the ghost (what the clip objects remove drawn whatever the frustum). A group's box, not its page's: a page a tile's
 * particles by target, its box the tile's (the yeast drawn whole a frame's GPU 8.0 -> 7.4 ms)
 */
const group_state_wgsl = /* wgsl */ `
fn groupState(k: u32, local: u32) -> u32 {
    var state = 0u;
    // the group's selected entry (its copy at its page's level: \`paged-cull-select\`)
    let a = selectedEntry(k);
    if (uParams.uGhost == 0 && a != NoIndex) {
        let page = activePage(a);
        let copy = activeCopy(a);
        // the group of the page (its particles' centers' box in groupBoxes: a template's in its frame, its sphere
        // placed by the copy), its bit by its entry's (a template's page drawn once a copy)
        let group = page * (PageSize / WgKeys) + local;
        let lo4 = groupBoxes[group * 2u];
        let lo = lo4.xyz;
        let hi = groupBoxes[group * 2u + 1u].xyz;
        var center = (lo + hi) * 0.5;
        if (copy != NoIndex) {
            center = copyPoint(copy, center);
        }
        // padded by its particles' largest sphere: the largest reach times the group's largest scale
        let sphere = moved(vec4<f32>(center, length(hi - lo) * 0.5 + uParams.uMaxReach * lo4.w));
        // an entry past the bits' room (\`uBitsRoom\`) not tested against the pyramid: drawn in the first phase
        let tested = k < u32(uParams.uBitsRoom);
        let entryGroup = k * (PageSize / WgKeys) + local;
        let word = u32(uParams.uPageBitsBase) + entryGroup / 32u;
        let bit = 1u << (entryGroup % 32u);
        // its distances from the camera's plane, against the object's range (\`uBand\`)
        let d = dot(uParams.uCameraPlane.xyz, sphere.xyz) + uParams.uCameraPlane.w;
        var marked = false;
        if (tested) {
            marked = (atomicLoad(&occludedBits[word]) & bit) != 0u;
        }
        if (all(lo <= hi) && (outside(uParams.uPlane0, sphere.xyz, sphere.w) ||
            outside(uParams.uPlane1, sphere.xyz, sphere.w) || outside(uParams.uPlane2, sphere.xyz, sphere.w) ||
            outside(uParams.uPlane3, sphere.xyz, sphere.w) || outside(uParams.uPlane4, sphere.xyz, sphere.w) ||
            outside(uParams.uPlane5, sphere.xyz, sphere.w) ||
            d + sphere.w < uParams.uBand.x || d - sphere.w > uParams.uBand.y)) {
            // outside the frustum or the range whole: a layer whose range nothing in view reaches tests no particle
            state = 1u;
        } else if (secondPhase() && k >= firstSelected()) {
            // a copy the first phase left out (occluded whole), shown by the frame's pyramid: its groups tested
            // whole against it, the rest all their particles (none marked: the first culled none of them)
            if (uParams.uHiZ != 0u && all(lo <= hi) && occluded(sphere)) {
                state = 1u;
            } else {
                state = 2u;
            }
        } else if (!tested) {
            if (secondPhase()) {
                state = 1u;
            }
        } else if (uParams.uHiZ != 0u && (!secondPhase() || marked)) {
            if (all(lo <= hi) && occluded(sphere)) {
                state = 1u;
                if (firstPhase()) {
                    atomicOr(&occludedBits[word], bit);
                }
            } else if (secondPhase()) {
                state = 2u;
            }
        } else if (secondPhase()) {
            // the group not occluded whole: none of its particles marked none tested again (their words, before a
            // particle's values are read: the second phase a pass of the first's cost else)
            state = 1u;
            let first = (k * PageSize + local * WgKeys) / 32u;
            for (var w = 0u; w < WgKeys / 32u; w++) {
                if (atomicLoad(&occludedBits[first + w]) != 0u) {
                    state = 0u;
                    break;
                }
            }
        }
    }
    return state;
}
`;

/**
 * A page store's particle culled (see `paged-cull.ts`): its page from the active pages, its run (its member and
 * scale) and its position as stored (8 B a particle on a grid, not its pose's 32: a pass of the store's particles a
 * little faster), its level by its distance from the camera's plane, culled by the frustum at its stage's corrected
 * reach times its scale
 */
const instance_wgsl = /* wgsl */ `
${hiz_occlusion_wgsl}
${clip_storage_wgsl((i) => `bitcast<vec4<f32>>(tables[${i}])`, 'u32(uParams.uClipBase)', 'uParams.uClipObjectCount')}
${common_wgsl}
${entries_wgsl}
${phases_wgsl}
${paged_stages_wgsl}

struct Instance {
    /** its run's word in \`values\` (the workgroup's keys), NoIndex where its members are a particle */
    run: u32,
    /** at its level (\`level\`) */
    visible: bool,
    /** the ghost's too (its member's regions after the levels', \`uGhostBase\`) */
    ghost: bool,
    /** the ghost's second region: at its member's last stage (\`getGhostLevels\`) */
    ghostFar: bool,
    /** drawn by the sphere raster: its stage row's raster region (\`uRasterBase\` plus the row), not the stage's */
    raster: bool,
    member: u32,
    level: u32,
    /**
     * drawn at a second stage too (a band, \`Picked\`: NoIndex none), the raster's or not; each side's fade by its
     * object's mode (\`levelFadeValue\`)
     */
    band: u32,
    bandRaster: bool,
    fade: f32,
    bandFade: f32,
    /** the near plane or a clip object may cut it (its regions from \`uCutBase\` too) */
    cut: bool,
    /** its store index (its page's first and its index): its bit in \`occludedBits\` */
    index: u32,
    /** its pose's slot: what its regions hold (a copy's: its frame slot, its pose composed there by \`composeCopy\`) */
    slot: u32,
    /** its entry's copy (\`activeCopy\`), NoIndex a page's drawn as it is */
    copy: u32,
    /** a copy's: its template particle's position (in its template's frame) and its scale */
    local: vec3<f32>,
    scale: f32,
};

fn levelCount() -> u32 {
    return max(1u, u32(uParams.uLevelCount));
}

/** a member's stage at a distance (\`pickStage\`): its index (NoIndex none), its row, where its level begins (unspread) */
struct Picked {
    stage: u32,
    row: u32,
    near: f32,
    /**
     * within the next stage's band (\`stageFade\`) where that is drawn by another stage than this one: the stage drawn
     * there too (NoIndex none), its row, the band's start and the next stage's share of it (0 to 1)
     */
    band: u32,
    bandRow: u32,
    bandNear: f32,
    fade: f32,
    /**
     * a band taken by each part's distance (\`stageBy\` not 0): the draws' (\`levelBandFade\`), its end unspread (the
     * next stage's near end over the spread) and its share's 8 bits; \`fade\` not used
     */
    by: u32,
    bandEnd: f32,
    bandShare: u32,
};

/** the stage after stage \`s\` (not the last), none that ends where it starts */
fn stageAfter(r: MemberRow, s: u32) -> u32 {
    var n = s + 1u;
    while (n + 1u < r.count && stageFloat(r.first + n + 1u, ${StageNear}u) <= stageFloat(r.first + n, ${StageNear}u)) {
        n++;
    }
    return n;
}

/** the stage before stage \`s\` (not the first) of the rows from \`first\`, none that ends where it starts */
fn stageBefore(first: u32, s: u32) -> u32 {
    let near = stageFloat(first + s, ${StageNear}u);
    var b = s - 1u;
    while (b > 0u && stageFloat(first + b, ${StageNear}u) >= near) {
        b--;
    }
    return b;
}

/**
 * the sphere an instance's level is picked by (\`pickStage\`), as drawn: its bounding sphere where its particle turns it
 * (\`MemberOffset\`), whatever point of it the particle places; \`s\`, about its particle, where the two are one. \`stored\` its particle before the transient transform
 */
fn levelSphere(member: u32, index: u32, copy: u32, stored: vec3<f32>, reach: f32, s: vec4<f32>) -> vec4<f32> {
    let r = memberRow(member);
    if (r.count < 2u || all(r.offset == vec3<f32>(0.0))) {
        return s;
    }
    var o = turnByQuat(rotationOf(index), r.offset);
    if (copy != NoIndex) {
        o = turnByQuat(copyQ(copy), o);
    }
    return moved(vec4<f32>(stored + reach * o, reach * max(1.0 - length(r.offset), 0.0)));
}

/**
 * member \`member\`'s stage at view depth \`depth\` of an instance of reach \`radius\` spread by \`spread\` (\`paged-stages.ts\`):
 * by its nearest point where its row says (its levels draws of their own); the last stage whose near end it is past (a
 * stage to the next's), none before the first's; a stage not made drawn by another (\`drawnStage\`)
 */
fn pickStage(member: u32, depth: f32, radius: f32, spread: f32) -> Picked {
    var p: Picked;
    p.stage = 0u;
    p.near = 0.0;
    p.band = NoIndex;
    p.bandRow = 0u;
    p.bandNear = 0.0;
    p.fade = 0.0;
    p.by = 0u;
    p.bandEnd = 0.0;
    p.bandShare = 0u;
    let r = memberRow(member);
    p.row = r.first;
    if (r.count == 0u) {
        return p;
    }
    var d = depth;
    if ((r.flags & MemberNearest) != 0u) {
        d = max(d - radius, 0.0);
    }
    d *= spread;
    var s = NoIndex;
    for (var i = 0u; i < r.count; i++) {
        let near = stageFloat(r.first + i, ${StageNear}u);
        if (!(d >= near)) {
            break;
        }
        s = i;
        p.near = near;
    }
    if (s == NoIndex) {
        p.stage = NoIndex;
        return p;
    }
    // a band taken by each part's distance (\`stageBy\`): by the copy's extent, its nearest point to its farthest (one
    // copy across two bands drawn at the two of the nearer)
    let dNear = max(depth - radius, 0.0) * spread;
    let dFar = (depth + radius) * spread;
    // its own stage's band, by part: its nearest point before the boundary (picked by its center past it) drawn at the
    // stage before too
    if (s > 0u && stageBy(r.first + s) != 0u) {
        let own = r.first + s;
        let share = stageFade(own);
        let end = stageFloat(own, ${StageNear}u);
        if (share > 0.0 && dNear < end) {
            let before = stageBefore(r.first, s);
            let finer = drawnStage(r, before);
            let coarser = drawnStage(r, s);
            if (coarser > finer && coarser < r.count) {
                p.stage = finer;
                p.row = r.first + finer;
                p.near = stageFloat(r.first + before, ${StageNear}u);
                setBand(&p, r.first, coarser, end, share, spread);
                return p;
            }
        }
    }
    p.stage = drawnStage(r, s);
    p.row = r.first + p.stage;
    // the next stage's band before its near end: a copy there drawn by both, each fragment by one (by part: its
    // farthest point within it)
    if (s + 1u < r.count) {
        let n = stageAfter(r, s);
        let next = r.first + n;
        let share = stageFade(next);
        let end = stageFloat(next, ${StageNear}u);
        let start = end * (1.0 - share);
        let by = stageBy(next) != 0u;
        if (share > 0.0 && select(d, dFar, by) >= start && end > start) {
            let b = drawnStage(r, n);
            if (b > p.stage && b < r.count) {
                if (by) {
                    setBand(&p, r.first, b, end, share, spread);
                } else {
                    p.band = b;
                    p.bandRow = r.first + b;
                    p.bandNear = start;
                    // in the 14 bits the sphere raster carries it in (\`levelFadeCode\`): both sides' fade the same float
                    p.fade = f32(u32(round(clamp((d - start) / (end - start), 0.0, 1.0) * 16383.0))) / 16383.0;
                }
            }
        }
    }
    return p;
}

/** a band taken by each part's distance (\`Picked.by\`): at stage \`b\`, of near end \`end\` and share \`share\` */
fn setBand(p: ptr<function, Picked>, first: u32, b: u32, end: f32, share: f32, spread: f32) {
    (*p).band = b;
    (*p).bandRow = first + b;
    (*p).bandNear = end * (1.0 - share);
    (*p).by = 1u;
    (*p).bandEnd = end / spread;
    (*p).bandShare = u32(round(share * ${StageFadeMask}.0));
}


/**
 * Whether the sphere raster draws an instance at \`p\` of reach \`radius\` (its scale \`scale\`) at its stage (\`picked\`,
 * uRasterRadius above 0, as the merged culler's \`rasterized\`): in front of the near plane, its stage's largest sphere at
 * its scale and the object's (its row's) at most uRasterRadius pixels across at its nearest point. As the records'
 * prediction (\`predictStoreRecords\`), which leaves out the impostors of a member all the raster's
 */
fn rasterized(p: vec3<f32>, radius: f32, scale: f32, picked: Picked, spread: f32) -> bool {
    if (uParams.uRasterRadius <= 0.0) {
        return false;
    }
    let r = scale * uParams.uObjectScale * stageFloat(picked.row, ${StageLargest}u);
    if (!(r > 0.0)) {
        return false;
    }
    // its spheres' centers at least at its level's least distance over its factor \`spread\` (closer ones another
    // level) and in the instance
    let d = max(dot(uParams.uCameraPlane.xyz, p) + uParams.uCameraPlane.w - radius, picked.near / spread);
    // in front of the near plane by the camera's own plane (\`uRasterPlane\`: the levels' may be frozen), unclamped
    let own = dot(uParams.uRasterPlane.xyz, p) + uParams.uRasterPlane.w - radius;
    if (own - r <= uParams.uRasterNear) {
        return false;
    }
    // the tangents from the eye, as the raster's bounds; orthographic its radius (\`isRasterSize\`)
    let extent = select(sqrt(max(d * d - r * r, 0.0)), 1.0, uParams.uRasterOrtho != 0.0);
    return r * uParams.uRasterScale <= uParams.uRasterRadius * extent;
}

/**
 * the class region of stage \`level\` of \`member\` (\`stageClass\`: its object's, of its level and class, from
 * \`uClassBase\`), NoIndex none
 */
fn classRegionOf(member: u32, level: u32) -> u32 {
    let m = memberRow(member);
    if (level >= max(1u, m.count)) {
        return NoIndex;
    }
    let row = m.first + level;
    let c = stageClass(row);
    if (c == 0u) {
        return NoIndex;
    }
    let object = stageWord(row, ${StageObject}u);
    let region = u32(uParams.uClassBase) + (object * levelCount() + level) * ${StoreClasses}u + c - 1u;
    // past the regions (rows of classes the cull has none for): its own row's
    return select(NoIndex, region, region < u32(uParams.uCutBase));
}

/**
 * the region of a visible instance: its stage row's (\`member * levels + stage\`), its class's where its stage is drawn
 * by class (\`classRegionOf\`), or that row's raster region
 */
fn regionOf(raster: bool, member: u32, level: u32) -> u32 {
    let row = member * levelCount() + level;
    if (raster) {
        return u32(uParams.uRasterBase) + row;
    }
    let c = classRegionOf(member, level);
    return select(row, c, c != NoIndex);
}

/** the cut region of an instance at a stage: its stage row's, or its class's where that is drawn by class */
fn cutRegionOf(member: u32, level: u32) -> u32 {
    let region = regionOf(false, member, level);
    let classBase = u32(uParams.uClassBase);
    let rows = u32(uParams.uMemberCount) * levelCount();
    return u32(uParams.uCutBase) + select(region, rows + region - classBase, region >= classBase);
}

// in the first phase an instance the pyramid occludes marked (occludedBits, its store index's bit) for the second,
// which tests the marked alone (uPhase 1, the pyramid of the frame's depth so far); \`pageOf\` its group's state
// (\`groupState\`, 0 or 2: a group culled whole none of its workgroup)
fn instance(g: u32, pageOf: u32) -> Instance {
    var r: Instance;
    r.run = NoIndex;
    r.visible = false;
    r.ghost = false;
    r.ghostFar = false;
    r.raster = false;
    r.band = NoIndex;
    r.bandRaster = false;
    r.fade = 0.0;
    r.bandFade = 0.0;
    r.cut = false;
    r.copy = NoIndex;
    let k = g / PageSize;
    let a = selectedEntry(k);
    if (a == NoIndex || pageOf == 1u) {
        return r;
    }
    let page = activePage(a);
    let copy = activeCopy(a);
    let j = g % PageSize;
    let info = tables[page * 4u + 1u];
    let place = placeOf(page);
    let first = place.x;
    // a page drawn as it is by its pose slots; a template's (a copy's) none: composed from its values (\`composeCopy\`)
    if (j >= info.z || (copy == NoIndex && (first == NoIndex || first + j >= u32(uParams.uPoseRoom)))) {
        return r;
    }
    let m = membershipOf(info, place.z, j);
    r.run = m.run;
    let member = m.member;
    if (member == NoIndex) {
        return r;
    }
    let scale = m.scale;
    let index = page * PageSize + j;
    let slot = first + j;
    let md = bitcast<vec4<f32>>(tables[u32(uParams.uMembersBase) + member]);
    // a member of another object of its store (its reach below 0): none of its instances this cull's
    if (md.w < 0.0) {
        return r;
    }
    // a template's particle where its copy places it
    var stored = positionOf(place.y, j, bitcast<vec4<f32>>(tables[page * 4u]));
    r.local = stored;
    r.scale = scale;
    if (copy != NoIndex) {
        stored = copyPoint(copy, stored);
    }
    // as drawn (the vertex stage moves the poses by the transient transform): the tests of the moved sphere
    let s = moved(vec4<f32>(stored, md.w * scale));
    let p = s.xyz;
    let radius = s.w;
    // its stage (\`pickStage\`: its member's ranges; none: drawn at none), by its distance spread by its own
    // placement (\`levelSpreadAt\`; a copy's particle where its copy places it, without the transient transform): the
    // particles of a copy at one distance (a membrane's lipids) change level over a range of distances too. By its
    // bounding sphere (\`levelSphere\`); the frustum, the clips, the pyramid and the raster's size test by the stage's
    // corrected reach (its larger spheres, \`getStageReach\`), the member's where the rows have none
    let spread = levelSpreadAt(stored, uParams.uLevelSpread);
    let ls = levelSphere(member, index, copy, stored, md.w * scale, s);
    let picked = pickStage(member, dot(uParams.uCameraPlane.xyz, ls.xyz) + uParams.uCameraPlane.w, ls.w, spread);
    var reach = radius;
    if (picked.stage < levelCount()) {
        reach = max(radius, stageFloat(picked.row, ${StageReach}u) * scale * uParams.uObjectScale);
    }
    let banded = picked.band < levelCount();
    if (banded) {
        reach = max(reach, stageFloat(picked.bandRow, ${StageReach}u) * scale * uParams.uObjectScale);
    }

    if (outside(uParams.uPlane0, p, reach) || outside(uParams.uPlane1, p, reach) ||
        outside(uParams.uPlane2, p, reach) || outside(uParams.uPlane3, p, reach) ||
        outside(uParams.uPlane4, p, reach) || outside(uParams.uPlane5, p, reach)) {
        return r;
    }
    // wholly before or past the object's distance range (\`uBand\`): its draws drop every fragment there
    let d = dot(uParams.uCameraPlane.xyz, p) + uParams.uCameraPlane.w;
    if (d + reach < uParams.uBand.x || d - reach > uParams.uBand.y) {
        return r;
    }
    // a split copy's (\`paged-cull-select\`): its leaves near, its first coarse level's sample beyond
    if (copy != NoIndex && selectedSplit(k) &&
        ((activeWord(a) >> ${PagedEntryLevelShift}u) == 0u) != isNear(copy, p)) {
        return r;
    }
    // the clip objects: a sphere they clip whole not drawn, with instance clipping one clipped by its center (as the
    // vertex stage clips instances)
    var clipClass = 0u;
    if (uParams.uClipObjectCount > 0) {
        clipClass = clipSphereClass(p, reach, 0);
    }
    let centerClipped = uParams.uClipInstance != 0 && clipTest(p, 0);
    // the ghost's (uGhost): reached by the clip objects (with none classified all), at a level of its own, not by the
    // pyramid; in the first phase alone
    r.ghost = uParams.uGhost != 0 && firstPhase() && (uParams.uClipObjectCount == 0 || clipClass != 0u) &&
        (uParams.uClipInstance == 0 || centerClipped);
    r.ghostFar = r.ghost && !banded && picked.stage + 1u == memberRow(member).count;
    let unclipped = clipClass != 2u && !centerClipped;
    var visible = unclipped && picked.stage < levelCount();
    // clipped: level 0, as an instance not tested (the ghost's)
    let level = select(0u, picked.stage, unclipped);
    // occluded: in the first phase by the last frame's pyramid (marked for the second), in the second the marked alone
    // by the pyramid of the frame's depth so far; its bit its entry's particle's (a template's drawn once a copy). By
    // its stage's corrected reach (\`levels-of-detail.md\` §8): a coarse stage's larger spheres poke out from behind
    // an occluder its member's reach is hidden by
    let b = k * PageSize + j;
    let bit = 1u << (b % 32u);
    if (visible && secondPhase() && pageOf != 2u) {
        visible = k < u32(uParams.uBitsRoom) && (atomicLoad(&occludedBits[b / 32u]) & bit) != 0u;
    }
    if (visible && uParams.uHiZ != 0u && k < u32(uParams.uBitsRoom) && occluded(vec4<f32>(p, reach))) {
        if (firstPhase()) {
            atomicOr(&occludedBits[b / 32u], bit);
        }
        visible = false;
    }
    if (!visible && !r.ghost) {
        return r;
    }
    r.visible = visible;
    // cut by the near plane (the frustum's last, a little more: its caps test the camera's), or by a clip object
    let near = dot(uParams.uPlane5.xyz, p) + uParams.uPlane5.w;
    r.cut = visible && uParams.uCutBase < uParams.uRegionCount && (near < reach * 1.001 || clipClass == 1u);
    r.raster = visible && rasterized(p, reach, scale, picked, spread);
    if (visible && banded && unclipped) {
        var other = picked;
        other.row = picked.bandRow;
        other.near = picked.bandNear;
        r.band = picked.band;
        r.bandRaster = rasterized(p, reach, scale, other, spread);
        r.fade = levelSideFade(stageMode(picked.row), picked, false);
        r.bandFade = levelSideFade(stageMode(picked.bandRow), picked, true);
    }
    r.member = member;
    r.level = level;
    r.index = index;
    r.slot = slot;
    r.copy = copy;
    return r;
}

/**
 * a workgroup's key of an instance: its run's index from the first thread's times the levels and its level, twice
 * (the raster's odd), its particles consecutive in one page (a few runs); none (WgKeys) where its members are a
 * particle or past the keys
 */
fn workgroupKey(r: Instance, first: u32) -> u32 {
    if (!r.visible || r.run == NoIndex || first == NoIndex || r.run < first) {
        return WgKeys;
    }
    let key = ((r.run - first) * levelCount() + r.level) * 2u + select(0u, 1u, r.raster);
    return select(WgKeys, key, key < WgKeys);
}

/** the stage row's region of a workgroup's key (\`member * levels + level\`): its run's member and its level */
fn keyRow(first: u32, key: u32) -> u32 {
    let k = key / 2u;
    return runMember(first + k / levelCount()) * levelCount() + k % levelCount();
}

/** the region of a workgroup's key: its run's member and its level, the raster's or not */
fn keyRegion(first: u32, key: u32) -> u32 {
    let k = key / 2u;
    return regionOf(key % 2u == 1u, runMember(first + k / levelCount()), k % levelCount());
}
`;

/**
 * Per particle, the visible ones' pose slots written into their regions (a member and level,
 * \`member * levels + level\`; the raster's, the ghost's), a workgroup's by key first (its runs' and levels': one global
 * atomic a key). A region's slots its room (\`regions\`: the firsts from \`uFirstsBase\`, the rooms from
 * \`uRoomsBase\`, laid out on the CPU by what culls needed; a slot past it not written, its count still taken: the
 * regions laid out again by the counts and the cull run once more, \`paged-cull-relayout\`, then read back, the room
 * grown), a level's from its first up, a raster region's from its end (its first) down; in the second phase after the
 * first's (\`regions\` from \`uRegionCount\`: the first phase's counts, copied there)
 */
export const paged_cull_wgsl = /* wgsl */ `
${instance_wgsl}
const GroupsPerPage = PageSize / WgKeys;
var<workgroup> wgFirst: u32;
var<workgroup> wgCounts: array<atomic<u32>, WgKeys>;
var<workgroup> wgSlots: array<u32, WgKeys>;
var<workgroup> wgRegions: array<u32, WgKeys>;
var<workgroup> wgFrameCount: atomic<u32>;
var<workgroup> wgFrameBase: u32;

/**
 * The pose of a copy's instance \`r\` at frame slot \`frame\`: its template particle's composed from its values as
 * stored (\`t_x = p - s_x R_x c\`, its member's center \`c\`, as the compose kernel's), placed by its copy (\`t_c + R_c
 * t_x\`, the scale \`s_x\`, \`q_c q_x\`; its store index and member the template particle's). Why from its values: a
 * template's particles' poses kept a slot each grew the poses' buffer by its size as it was made resident (the yeast
 * cell's 31.5 M: 1 GB, a second or more a frame of a zoom)
 */
fn composeCopy(r: Instance, frame: u32) {
    let qx = rotationOf(r.index);
    let c = bitcast<vec4<f32>>(tables[u32(uParams.uMembersBase) + r.member]).xyz;
    let tx = r.local - r.scale * turnByQuat(qx, c);
    let copy = r.copy;
    let qc = copyQ(copy);
    let t = copyT(copy) + turnByQuat(qc, tx);
    let q = vec4<f32>(qc.w * qx.xyz + qx.w * qc.xyz + cross(qc.xyz, qx.xyz), qc.w * qx.w - dot(qc.xyz, qx.xyz));
    let f = u32(uParams.uPoseBase) + (u32(uParams.uFrameBase) + frame) * 2u;
    poses[f] = vec4<u32>(bitcast<vec3<u32>>(t), bitcast<u32>(r.scale));
    // the template particle's store index and member, the copy plus one above the member (\`PagedCopyShift\`: a pick's
    // copy; none past 2^16 - 2 copies)
    let tag = select(0u, (copy + 1u) << ${PagedCopyShift}u, copy + 1u <= ${PagedSegmentMask}u);
    let word = (r.member & ${PagedSegmentMask}u) | tag;
    poses[f + 1u] = vec4<u32>(pack2x16snorm(q.xy), pack2x16snorm(q.zw), r.index, word);
}

fn isRaster(region: u32) -> bool {
    return region >= u32(uParams.uRasterBase) && region < u32(uParams.uGhostBase);
}

/**
 * a stage row's instances drawn by class (\`region\` its class's): counted on its own region too, of one slot and none
 * written, what its record tells the wants (\`paged-cull-args\`: a member's finest level drawn)
 */
fn countClassed(region: u32, row: u32, c: u32) {
    if (region >= u32(uParams.uClassBase) && region != row) {
        atomicAdd(&counts[row], c);
    }
}

/**
 * the first of \`c\` slots of \`region\` taken at its cursor \`at\`: a raster region's down from its end, the others' up;
 * in the second phase past the first's (\`regions\` from \`uRegionCount\`)
 */
fn regionSlot(region: u32, at: u32, c: u32) -> u32 {
    let past = select(0u, regions[u32(uParams.uRegionCount) + region], uParams.uPhase == 1) + at;
    let first = regions[u32(uParams.uFirstsBase) + region];
    if (isRaster(region)) {
        return first - past - c;
    }
    return first + past;
}

/** a band side's fade (\`levelFadeValue\`), by each part's distance where the band is (\`levelBandFade\`) */
fn levelSideFade(mode: u32, picked: Picked, coarser: bool) -> f32 {
    if (picked.by == 0u || mode == 1u) {
        return levelFadeValue(mode, picked.fade, coarser);
    }
    return levelBandFade(picked.bandEnd, picked.bandShare, mode == 2u, coarser);
}

/**
 * pose slot v at index slot k of \`region\`: none past its room (\`regions\` from \`uRoomsBase\`: a raster region's below
 * its end) nor past the indices' (the device's buffer limit). Its first may be below 0 (wrapped: a second phase's laid
 * out again, its first less the first phase's count, \`paged-cull-relayout\`): the difference alone compared
 */
fn writeIndex(region: u32, k: u32, v: u32, fade: f32) {
    let room = regions[u32(uParams.uRoomsBase) + region];
    let first = regions[u32(uParams.uFirstsBase) + region];
    let lo = select(first, first - room, isRaster(region));
    if (k - lo < room && k < u32(uParams.uIndexRoom)) {
        indices[k] = v;
        // its fade after the room's slots (\`vLevelFade\`: 0 the whole instance, 1 + t the coarser stage's of a band,
        // -1 - t the finer's)
        indices[u32(uParams.uIndexRoom) + k] = bitcast<u32>(fade);
    }
}

@compute @workgroup_size(WorkgroupSizeX)
fn main(@builtin(workgroup_id) wid: vec3<u32>, @builtin(local_invocation_index) lid: u32) {
    // a workgroup a group the group pass kept (\`paged-cull-groups\`: its entry and group, all its particles tested in
    // the bit above; their count the selected header's z), not a workgroup a group of every selected page. Why: a
    // dense view's groups mostly culled whole, their workgroups' warps stalled at the barriers below (the isg 16x16x16
    // near: a third of the issue stalls, 87 % of warp slots compute)
    let w = wid.x + wid.y * ${PagedCullMaxRow}u;
    if (w >= tables[u32(uParams.uSelectedBase)].z) {
        return;
    }
    let item = regions[u32(uParams.uSurvivorsBase) + 1u + ${PagedCullOrderBuckets}u + w];
    let group = item & 0x7fffffffu;
    let pageOf = select(0u, 2u, (item >> 31u) != 0u);
    let g = (group / GroupsPerPage) * PageSize + (group % GroupsPerPage) * WgKeys + lid;
    var r = instance(g, pageOf);
    // a copy's visible instance (and its ghost) a frame slot, its pose composed there: the workgroup's taken at once
    // (one global atomic a workgroup: its particles one entry's), those past the frame's room not drawn, their copy's
    // group dropped (\`uDroppedBase\`: the fallback's, drawn a level coarser into its slots after the phases')
    let fallback = uParams.uFallback != 0;
    let frameRoom = u32(select(uParams.uFrameRoom, uParams.uFallbackRoom, fallback));
    if (lid == 0u) {
        atomicStore(&wgFrameCount, 0u);
    }
    workgroupBarrier();
    let framed = r.copy != NoIndex && (r.visible || r.ghost);
    var frameLocal = 0u;
    if (framed) {
        frameLocal = atomicAdd(&wgFrameCount, 1u);
    }
    workgroupBarrier();
    if (lid == 0u) {
        let n = atomicLoad(&wgFrameCount);
        let cursor = u32(uParams.uFrameCursor) + select(0u, 1u, fallback);
        wgFrameBase = select(0u, atomicAdd(&counts[cursor], n), n > 0u);
        if (!fallback && n > 0u && wgFrameBase + n > frameRoom) {
            atomicStore(&occludedBits[u32(uParams.uDroppedBase) + copyGroup(activeCopy(selectedEntry(g / PageSize)))], 1u);
        }
    }
    let frameBase = workgroupUniformLoad(&wgFrameBase);
    if (framed) {
        let frame = frameBase + frameLocal;
        if (frame < frameRoom) {
            let at = frame + select(0u, u32(uParams.uFrameRoom), fallback);
            composeCopy(r, at);
            r.slot = u32(uParams.uFrameBase) + at;
        } else {
            r.visible = false;
            r.ghost = false;
            r.raster = false;
        }
    }
    atomicStore(&wgCounts[lid], 0u);
    if (lid == 0u) {
        wgFirst = r.run;
    }
    workgroupBarrier();
    let first = workgroupUniformLoad(&wgFirst);
    let key = workgroupKey(r, first);
    var local = 0u;
    if (r.visible && key < WgKeys) {
        local = atomicAdd(&wgCounts[key], 1u);
    }
    workgroupBarrier();
    let c = atomicLoad(&wgCounts[lid]);
    if (c > 0u) {
        let region = keyRegion(first, lid);
        wgSlots[lid] = regionSlot(region, atomicAdd(&counts[region], c), c);
        wgRegions[lid] = region;
        countClassed(region, keyRow(first, lid), c);
    }
    workgroupBarrier();
    if (r.ghost) {
        let region = u32(uParams.uGhostBase) + 2u * r.member + select(0u, 1u, r.ghostFar);
        writeIndex(region, regionSlot(region, atomicAdd(&counts[region], 1u), 1u), r.slot, 0.0);
    }
    if (!r.visible) {
        return;
    }
    let banded = r.band != NoIndex;
    let fade = r.fade;
    if (key < WgKeys) {
        writeIndex(wgRegions[key], wgSlots[key] + local, r.slot, fade);
    } else {
        let region = regionOf(r.raster, r.member, r.level);
        writeIndex(region, regionSlot(region, atomicAdd(&counts[region], 1u), 1u), r.slot, fade);
        countClassed(region, r.member * levelCount() + r.level, 1u);
    }
    // a band's: the coarser stage's region too, its fragments the complement of the finer's
    if (banded) {
        let region = regionOf(r.bandRaster, r.member, r.band);
        writeIndex(region, regionSlot(region, atomicAdd(&counts[region], 1u), 1u), r.slot, r.bandFade);
        countClassed(region, r.member * levelCount() + r.band, 1u);
    }
    // a cut one's once more, at each of its stages: what the caps draw
    if (r.cut) {
        let region = cutRegionOf(r.member, r.level);
        writeIndex(region, regionSlot(region, atomicAdd(&counts[region], 1u), 1u), r.slot, fade);
        if (banded) {
            let coarser = cutRegionOf(r.member, r.band);
            writeIndex(coarser, regionSlot(coarser, atomicAdd(&counts[coarser], 1u), 1u), r.slot, r.bandFade);
        }
    }
}
`;

/**
 * The entries the cull runs over (\`paged-cull-select\`, a thread an active entry, see \`paged-cull.ts\`): a page drawn
 * as it is; a template's page at its copy's level, the copy's sphere (its template's about its center, padded by the
 * largest reach) in the frustum (not with the ghost: what clip objects remove drawn whatever the frustum)
 */
export const paged_cull_select_wgsl = /* wgsl */ `
const NoIndex = 0xffffffffu;
${hiz_occlusion_wgsl}
${entries_wgsl}
${order_wgsl}

@compute @workgroup_size(WorkgroupSizeX)
fn main(@builtin(global_invocation_id) gid: vec3<u32>) {
    let a = gid.x + gid.y * u32(uParams.uRowThreads);
    if (a >= u32(uParams.uActiveCount)) {
        return;
    }
    let c = activeCopy(a);
    // the fallback's and the second phase's: copies alone
    if (c == NoIndex && (uParams.uFallback != 0 || uParams.uSelectAppend != 0)) {
        return;
    }
    var split = false;
    if (c != NoIndex) {
        let w = activeWord(a);
        // a leaf page not written: not drawn (its copy split or held coarse where it lacks it in view, below)
        if (!isPageWritten(w & ${PagedEntryPageMask}u)) {
            return;
        }
        let levels = (w >> ${PagedEntryLevelsShift}u) & 7u;
        var level = copyLevel(c, levels);
        // its group lacking a leaf page in view (\`paged-cull-wants\`): at level 0 split (both levels selected, its
        // written leaves drawn near, the sample beyond: \`isNear\`; a missing page's near particles none till written),
        // else held at its first coarse level. Why: held coarse whole, its near particles were a sample's, each
        // larger about its center (a focused molecule as if zoomed into, for the frames its pages took: released
        // pages coming back into view as it turned); near, a hole a few frames shows less. Not where wanted pages find
        // no room (\`uSplitNear\` 0: they may never come, the holes would stay)
        if (levels > 0u && lacking[copyGroup(c)] != 0u) {
            if (level == 0u && uParams.uSplitNear != 0 && uParams.uCoarsePixels > 0.0 && uParams.uFallback == 0) {
                split = true;
            } else {
                level = max(level, 1u);
            }
        }
        // the fallback's: a dropped copy group's entries a level coarser, its coarsest at that again (what of it the
        // phases drew drawn twice); none without coarse levels
        if (uParams.uFallback != 0) {
            if (levels == 0u || atomicLoad(&marks[u32(uParams.uDroppedBase) + copyGroup(c)]) == 0u) {
                return;
            }
            level = min(levels, level + 1u);
        }
        let entryLevel = w >> ${PagedEntryLevelShift}u;
        if (select(entryLevel != level, entryLevel > 1u, split)) {
            return;
        }
        let b = copyBounds(c);
        let known = uParams.uGhost == 0 && b.x >= 0.0;
        if (uParams.uSelectAppend != 0 && !known) {
            return;
        }
        if (known) {
            let s = moved(vec4<f32>(copySphere(c).xyz, b.x + uParams.uMaxReach * b.y));
            if (outside(uParams.uPlane0, s.xyz, s.w) || outside(uParams.uPlane1, s.xyz, s.w) ||
                outside(uParams.uPlane2, s.xyz, s.w) || outside(uParams.uPlane3, s.xyz, s.w) ||
                outside(uParams.uPlane4, s.xyz, s.w) || outside(uParams.uPlane5, s.xyz, s.w)) {
                return;
            }
            // wholly before or past the object's distance range (\`uBand\`): its draws drop every fragment there
            let d = dot(uParams.uCameraPlane.xyz, s.xyz) + uParams.uCameraPlane.w;
            if (d + s.w < uParams.uBand.x || d - s.w > uParams.uBand.y) {
                return;
            }
            // a copy the pyramid hides whole: the first phase's left out, marked (\`uCopyMarksBase\`); the second
            // phase's those marked the frame's pyramid shows, appended to the first's
            if (uParams.uFallback == 0 && uParams.uHiZ != 0u) {
                let mark = u32(uParams.uCopyMarksBase) + c;
                if (uParams.uSelectAppend != 0) {
                    if (atomicLoad(&marks[mark]) == 0u || occluded(s)) {
                        return;
                    }
                } else if (occluded(s)) {
                    atomicStore(&marks[mark], 1u);
                    return;
                }
            }
        }
    }
    // its bucket's count (the first pass), else its place from its bucket's cursor (the second: the counts made the
    // buckets' firsts by \`paged-cull-select-args\`)
    let bucket = 4u + bucketOf(c);
    if (uParams.uSelectPass == 0) {
        atomicAdd(&selectArgs[bucket], 1u);
        return;
    }
    // an entry a vec4 of its own: a store to a vector's component may write the whole vector (WGSL; Metal does), four
    // threads' entries in one vec4 lost but one
    let k = atomicAdd(&selectArgs[bucket], 1u);
    tables[u32(uParams.uSelectedBase) + 1u + k] = vec4<u32>(a, select(0u, 1u, split), 0u, 0u);
}
`;

/**
 * The leaf pages the view wants (\`paged-cull-wants\`, a thread an active entry, before the select): a leaf entry
 * (its template's with coarse levels, level 0) of a copy at level 0 whose page is not written, its record's box (in
 * the template's frame) placed by the copy, padded by the largest reach times the block's largest scale: in the frustum
 * its page wanted (\`wanted\`, a bit a page) and its copy's group lacking it (\`lacking\`: split near and far at level 0,
 * else held at its first coarse level, \`paged-cull-select\`); grown by \`uWantPadding\` of its radius its page wanted
 * alone (written before it comes into view). Read back, the CPU writes the wanted pages (see \`paged-cull.ts\`). Not by the pyramid: a page's sphere hid
 * little (the yeast 2x2's a quarter 539 MB either way), and a copy held coarse drew a pyramid of a sample's gaps,
 * wanting more pages (a feedback)
 */
export const paged_cull_wants_wgsl = /* wgsl */ `
const NoIndex = 0xffffffffu;
${entries_wgsl}

@compute @workgroup_size(WorkgroupSizeX)
fn main(@builtin(global_invocation_id) gid: vec3<u32>) {
    let a = gid.x + gid.y * u32(uParams.uRowThreads);
    if (a >= u32(uParams.uActiveCount)) {
        return;
    }
    let c = activeCopy(a);
    if (c == NoIndex) {
        return;
    }
    let w = activeWord(a);
    let levels = (w >> ${PagedEntryLevelsShift}u) & 7u;
    if (levels == 0u || (w >> ${PagedEntryLevelShift}u) != 0u || copyLevel(c, levels) != 0u) {
        return;
    }
    let page = w & ${PagedEntryPageMask}u;
    // a page written wanted too (kept: \`PagedLeafReleaseMs\`), its copy lacking none
    let written = isPageWritten(page);
    let lo = bitcast<vec4<f32>>(tables[page * 4u + 2u]).xyz;
    let hi = bitcast<vec4<f32>>(tables[page * 4u + 3u]).xyz;
    if (!all(lo <= hi)) {
        return;
    }
    let scale = copyBounds(c).y;
    let pad = uParams.uMaxReach * max(scale, 1.0);
    let s = moved(vec4<f32>(copyPoint(c, (lo + hi) * 0.5), length(hi - lo) * 0.5 + pad));
    let bit = 1u << (page % 32u);
    if (inFrustum(s)) {
        atomicOr(&wanted[page / 32u], bit);
        if (!written) {
            atomicStore(&lacking[copyGroup(c)], 1u);
        }
    } else if (inFrustum(vec4<f32>(s.xyz, s.w * (1.0 + uParams.uWantPadding)))) {
        atomicOr(&wanted[page / 32u], bit);
    }
}
`;

/**
 * The groups the cull runs over (\`paged-cull-groups\`, a thread a selected entry's group, see \`paged-cull.ts\`):
 * tested whole (\`groupState\`), those not culled whole appended to the survivors (\`uSurvivorsBase\` in \`bases\`: their
 * count, then an entry's group \`k * GroupsPerPage + local\` each, the top bit where all its particles are tested)
 */
export const paged_cull_groups_wgsl = /* wgsl */ `
const NoIndex = 0xffffffffu;
const PageSize = ${PagedCullPageSize}u;
const WgKeys = ${PagedCullWorkgroupKeys}u;
const GroupsPerPage = PageSize / WgKeys;
${hiz_occlusion_wgsl}
${entries_wgsl}
${order_wgsl}
${phases_wgsl}
${group_state_wgsl}

@compute @workgroup_size(WorkgroupSizeX)
fn main(@builtin(global_invocation_id) gid: vec3<u32>) {
    let t = gid.x + gid.y * ${PagedCullMaxRow * PagedCullGroupsWorkgroup}u;
    let k = t / GroupsPerPage;
    if (k >= tables[u32(uParams.uSelectedBase)].x) {
        return;
    }
    let local = t % GroupsPerPage;
    let state = groupState(k, local);
    if (state == 1u) {
        return;
    }
    // by its entry's bucket (the select's order: a pass counting, the args their firsts, a pass placing), the counts
    // and cursors the region's first words (not \`selectArgs\`: this pass's indirect dispatch). Why: appended at one
    // cursor the survivors came in the order the workgroups ran, the near copies first no more (the isg 16x16x16's
    // first frames of a pyramid 17 M frame slots, not 9 M: the rooms grown by them)
    let base = u32(uParams.uSurvivorsBase);
    let bucket = base + 1u + bucketOf(activeCopy(selectedEntry(k)));
    if (uParams.uGroupsPass == 0) {
        atomicAdd(&survivors[bucket], 1u);
        return;
    }
    let i = atomicAdd(&survivors[bucket], 1u);
    // past the room (more entries selected than it holds, read back and grown: \`readSelected\`) none
    if (i < u32(uParams.uSurvivorsRoom)) {
        let item = (k * GroupsPerPage + local) | select(0u, 0x80000000u, state == 2u);
        atomicStore(&survivors[base + 1u + OrderBuckets + i], item);
    }
}
`;

/**
 * The selected entries' count into the tables' header and the cull's indirect dispatch (\`selectArgs\` from its second
 * word): a workgroup a group of a selected entry's page, rows of \`PagedCullMaxRow\`
 */
export const paged_cull_select_args_wgsl = /* wgsl */ `
const row = ${PagedCullMaxRow}u;
@compute @workgroup_size(WorkgroupSizeX)
fn main() {
    if (uParams.uArgsMode != 0) {
        cullArgs();
        return;
    }
    // the buckets' counts their firsts (the select's second pass places an entry at its bucket's), their sum the count;
    // a second phase's after the first's (\`uSelectAppend\`: the header's y the first's count)
    let base = u32(uParams.uSelectedBase);
    let first = select(0u, tables[base].x, uParams.uSelectAppend != 0);
    var count = first;
    for (var b = 0u; b < ${PagedCullOrderBuckets}u; b++) {
        let n = atomicLoad(&selectArgs[4u + b]);
        atomicStore(&selectArgs[4u + b], count);
        count += n;
    }
    atomicStore(&selectArgs[0], count);
    tables[base] = vec4<u32>(count, select(count, first, uParams.uSelectAppend != 0), 0u, 0u);
    // the group pass's: a thread a selected entry's group
    let threads = count * ${PagedCullPageSize / PagedCullWorkgroupKeys}u;
    let workgroups = (threads + ${PagedCullGroupsWorkgroup - 1}u) / ${PagedCullGroupsWorkgroup}u;
    atomicStore(&selectArgs[1], min(workgroups, row));
    atomicStore(&selectArgs[2], max(1u, (workgroups + row - 1u) / row));
    atomicStore(&selectArgs[3], 1u);
}

/**
 * the cull's dispatch (\`uArgsMode\` 1, between the group pass's counting and placing): the buckets' counts their firsts,
 * their sum the survivors' count (the header's z), a workgroup a survivor
 */
fn cullArgs() {
    let sb = u32(uParams.uSurvivorsBase);
    var total = 0u;
    for (var b = 0u; b < ${PagedCullOrderBuckets}u; b++) {
        let c = survivors[sb + 1u + b];
        survivors[sb + 1u + b] = total;
        total += c;
    }
    survivors[sb] = total;
    let n = min(total, u32(uParams.uSurvivorsRoom));
    let base = u32(uParams.uSelectedBase);
    let h = tables[base];
    tables[base] = vec4<u32>(h.x, h.y, n, 0u);
    atomicStore(&selectArgs[${PagedCullGroupArgs + 1}u], min(n, row));
    atomicStore(&selectArgs[${PagedCullGroupArgs + 2}u], max(1u, (n + row - 1u) / row));
    atomicStore(&selectArgs[${PagedCullGroupArgs + 3}u], 1u);
}
`;

/**
 * The regions laid out again in the frame (`paged-cull-relayout`, after a phase's cull; `uStep`): a region past its
 * room, its instances not written, would be left out until its count is read back. 0: a thread a region, a
 * block's counts and those written summed; 1: one thread, where more fit than were written (the blocks' firsts, the
 * dispatches of 2 and of the cull once more, else none); 2: each region by its count, one after another (the firsts
 * and rooms from `uFirstsBase` and `uRoomsBase`), the phase's cursors set back. 3: a second phase's own layout, the
 * first's copied (the first's records read theirs still). The first phase's over all of the indices; the second's
 * without room alone, past the first's (`relay[RelayEnd]`), whose slots its draws read still. Each region a share more than its
 * count (the second phase's, the fallback's), all less by one share where the indices are too few
 */
export const paged_cull_relayout_wgsl = /* wgsl */ `
const RelayEnd = 0u;
const RelayTotal = 1u;
const RelaySpace = 2u;
const RelayBase = 3u;
const RelayCursors = 4u;
const RelayArgs = ${PagedRelayArgs}u;
const RelayBlocks = ${PagedRelayHeader}u;
var<workgroup> wgNeed: atomic<u32>;
var<workgroup> wgWritten: atomic<u32>;
var<workgroup> wgNeeds: array<u32, WorkgroupSizeX>;

/** the first phase's instances of a region, before this one's */
fn pastOf(r: u32) -> u32 {
    return select(0u, regions[u32(uParams.uRegionCount) + r], uParams.uSecond != 0);
}
fn isRaster(r: u32) -> bool {
    return r >= u32(uParams.uRasterBase) && r < u32(uParams.uRasterEnd);
}
/** a stage row's drawn by class: one slot, its count its wants' alone (\`countClassed\`) */
fn classed(r: u32) -> bool {
    return layouts[2u * u32(uParams.uRegionCount) + r] != 0u;
}
/** its instances written where it is laid out (as \`paged-cull-args\` cuts its count) */
fn writtenOf(r: u32) -> u32 {
    if (classed(r)) {
        return 1u;
    }
    let past = pastOf(r);
    let room = regions[u32(uParams.uRoomsBase) + r];
    let count = min(counts[r], room - min(room, past));
    let base = regions[u32(uParams.uFirstsBase) + r];
    let first = select(base + past, base - past - count, isRaster(r));
    let indexRoom = u32(uParams.uIndexRoom);
    return min(count, indexRoom - min(indexRoom, first));
}
/**
 * whether laid out again: in the first phase all (over the slots of all), in the second those without room alone (the
 * free slots few, the others' instances where they were)
 */
fn moves(r: u32) -> bool {
    return uParams.uSecond == 0 || (!classed(r) && writtenOf(r) < counts[r]);
}
/** where the slots of the \`n\` instances before are laid out to: never fewer than \`n\` where all fit */
fn placed(n: u32, total: u32, space: u32) -> u32 {
    if (total > space) {
        return min(space, u32(f32(n) * (f32(space) / f32(total)) * 0.9999));
    }
    // a quarter more (the culler's free slots count with it, \`PagedRelayoutSlack\`), at most half of what is free (the
    // rest a second phase's)
    let share = min(${PagedRelayoutSlack}, 0.49 * f32(space - total) / f32(max(1u, total)));
    return n + u32(f32(n) * share);
}

@compute @workgroup_size(WorkgroupSizeX)
fn main(@builtin(workgroup_id) wid: vec3<u32>, @builtin(local_invocation_index) lid: u32) {
    let n = u32(uParams.uRegionCount);
    let r = wid.x * WorkgroupSizeX + lid;
    let block = RelayBlocks + 2u * wid.x;
    if (uParams.uStep == 3) {
        if (r < n) {
            regions[u32(uParams.uFirstsBase) + r] = regions[r];
            regions[u32(uParams.uRoomsBase) + r] = regions[2u * n + r];
        }
        return;
    }
    if (uParams.uStep == 1) {
        if (lid == 0u) {
            decide(n);
        }
        return;
    }
    let moved = r < n && moves(r);
    var need = 0u;
    if (moved) {
        need = select(counts[r], 1u, classed(r));
    }
    if (uParams.uStep == 0) {
        if (lid == 0u) {
            atomicStore(&wgNeed, 0u);
            atomicStore(&wgWritten, 0u);
        }
        workgroupBarrier();
        if (moved) {
            atomicAdd(&wgNeed, need);
            atomicAdd(&wgWritten, writtenOf(r));
        }
        workgroupBarrier();
        if (lid == 0u) {
            relay[block] = atomicLoad(&wgNeed);
            relay[block + 1u] = atomicLoad(&wgWritten);
        }
        return;
    }
    wgNeeds[lid] = need;
    workgroupBarrier();
    if (r >= n) {
        return;
    }
    var before = relay[block];
    for (var i = 0u; i < lid; i++) {
        before += wgNeeds[i];
    }
    counts[r] = 0u;
    if (r == 0u) {
        counts[n] = relay[RelayCursors];
        counts[n + 1u] = relay[RelayCursors + 1u];
    }
    if (!moved) {
        return;
    }
    let total = relay[RelayTotal];
    let space = relay[RelaySpace];
    let start = relay[RelayBase] + placed(before, total, space);
    let end = relay[RelayBase] + placed(before + need, total, space);
    let past = pastOf(r);
    regions[u32(uParams.uFirstsBase) + r] = select(start - past, end + past, isRaster(r));
    // a classed row's one whatever the space: its record tells the wants it is drawn
    regions[u32(uParams.uRoomsBase) + r] = past + max(end - start, select(0u, 1u, classed(r)));
}

fn decide(n: u32) {
    let blocks = (n + WorkgroupSizeX - 1u) / WorkgroupSizeX;
    var total = 0u;
    var written = 0u;
    for (var b = 0u; b < blocks; b++) {
        let need = relay[RelayBlocks + 2u * b];
        relay[RelayBlocks + 2u * b] = total;
        total += need;
        written += relay[RelayBlocks + 2u * b + 1u];
    }
    let base = select(0u, relay[RelayEnd], uParams.uSecond != 0);
    let indexRoom = u32(uParams.uIndexRoom);
    let space = indexRoom - min(indexRoom, base);
    let again = min(total, space) > written;
    relay[RelayTotal] = total;
    relay[RelaySpace] = space;
    relay[RelayBase] = base;
    if (uParams.uSecond == 0) {
        relay[RelayEnd] = select(u32(uParams.uIndexTotal), placed(total, total, space), again);
    }
    relay[RelayArgs + 0u] = select(0u, blocks, again);
    relay[RelayArgs + 1u] = 1u;
    relay[RelayArgs + 2u] = 1u;
    // the cull's own dispatch
    relay[RelayArgs + 3u] = select(0u, selectArgs[${PagedCullGroupArgs + 1}u], again);
    relay[RelayArgs + 4u] = selectArgs[${PagedCullGroupArgs + 2}u];
    relay[RelayArgs + 5u] = 1u;
}
`;

/**
 * Per draw record (a level's, a member's: level-major, `j * segmentCount + s`), its instance count and first instance
 * from its region's count and first (`counts[s * levels + j]`, `bases`: a raster region's its end, its slots down from
 * it; the second phase's past the first's, `prior`; cut at its room, `bases` from `uRoomsBase`), the first its last
 * word; a member past the regions none. The
 * raster's records after the levels' (`uRasterLevels` blocks, their regions by stage row after the levels'; a member
 * past the regions' first past all, as the raster finds a slot's record by the first), the ghost's after them, then
 * the cut copies' (\`uCutBlock\`: the levels' again, their regions from \`uCutBase\`)
 */
export const paged_cull_args_wgsl = /* wgsl */ `
const NoIndex = 0xffffffffu;
/** a region's count cut at its room and the indices' (none written past them) and its first, of a level's region */
fn regionRange(region: u32) -> vec2<u32> {
    let past = select(0u, prior[region], uParams.uSecond != 0);
    let roomOf = bases[u32(uParams.uRoomsBase) + region];
    let first = bases[u32(uParams.uFirstsBase) + region] + past;
    let room = u32(uParams.uIndexRoom);
    let count = min(min(counts[region], roomOf - min(roomOf, past)), room - min(room, first));
    return vec2<u32>(count, first);
}

@compute @workgroup_size(WorkgroupSizeX)
fn main(@builtin(global_invocation_id) gid: vec3<u32>) {
    let r = gid.x;
    if (r >= u32(uParams.uRecordCount)) {
        // a class record (\`drawIndirect\`, 4 words, or \`drawIndexedIndirect\`, 5: its count, first index or vertex and
        // base vertex the CPU's; its first instance the last word): a level's class region
        let k = r - u32(uParams.uRecordCount);
        let classes = u32(uParams.uClassRecords);
        if (k < select(classes, 2u * classes, uParams.uCutBlock >= 0)) {
            let stride = u32(uParams.uClassStride);
            let o = u32(uParams.uClassWords) + k * stride;
            // the cut copies' after the others
            let cut = k >= classes;
            let base = select(uParams.uClassRegion, uParams.uCutClassRegion, cut);
            // none culled into class regions: none drawn (not a cull before's)
            if (base < 0) {
                args[o + 1u] = 0u;
                return;
            }
            let range = regionRange(u32(base) + select(k, k - classes, cut));
            args[o + 1u] = range.x;
            args[o + stride - 1u] = range.y;
        }
        return;
    }
    let segments = u32(uParams.uSegmentCount);
    let levels = u32(uParams.uLevels);
    let s = r % segments;
    let j = r / segments;
    let words = u32(uParams.uRecordWords);
    let members = u32(uParams.uMemberCount);
    let rasterLevels = u32(uParams.uRasterLevels);
    let raster = j >= levels && j < levels + rasterLevels;
    var count = 0u;
    var first = select(0u, NoIndex, raster);
    if (s < members) {
        var region = s * levels + j;
        if (raster) {
            region = members * levels + s * levels + (j - levels);
        } else if (uParams.uCutBlock >= 0 && j >= u32(uParams.uCutBlock)) {
            region = u32(uParams.uCutBase) + s * levels + (j - u32(uParams.uCutBlock));
        } else if (j >= levels) {
            // two a member, a block each
            region = members * (levels + rasterLevels) + 2u * s + (j - levels - rasterLevels);
        }
        let past = select(0u, prior[region], uParams.uSecond != 0);
        // cut at the region's room (\`bases\` from \`uRoomsBase\`): none written past it
        let roomOf = bases[u32(uParams.uRoomsBase) + region];
        count = min(counts[region], roomOf - min(roomOf, past));
        let base = bases[u32(uParams.uFirstsBase) + region];
        if (raster) {
            first = base - min(past, roomOf) - count;
        } else {
            first = base + past;
        }
        // cut at the indices' room: none written past it
        let room = u32(uParams.uIndexRoom);
        count = min(count, room - min(room, first));
    }
    args[r * words + 1u] = count;
    args[r * words + words - 1u] = first;
}
`;

/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author Alexander Rose <alexander.rose@weirdbyte.de>
 */

/** The largest spherical-harmonics degree of the GPU's fits: their normal equations within a workgroup's memory */
export const BlobShFitMaxDegree = 6;
/** Invocations of a spherical-harmonics fit's workgroup (`blob-fit-sh`) */
export const BlobShFitWorkgroupSize = 256;
/** Rows of samples whose terms a fit's workgroup holds at once */
const BlobShFitTile = 32;

/**
 * The sizes of `blob-fit-sh`'s arrays for `maxDegree`: the terms, the Legendre values, the normal equations' triangle,
 * a thread's entries of the triangle and the right-hand side, and the workgroup memory they take (WebGPU guarantees
 * 16,384 B: degree 6 takes 14,572)
 */
export function getBlobShFitLayout(maxDegree: number, workgroupSize: number) {
  const terms = (maxDegree + 1) ** 2;
  const legendre = ((maxDegree + 1) * (maxDegree + 2)) / 2;
  const triangle = (terms * (terms + 1)) / 2;
  const perThread = Math.ceil((triangle + terms) / workgroupSize);
  // tileTerms, tileR, tri, rhs, nearestSq, nearestAtom, maxR, failed: 4 B each
  const words = BlobShFitTile * terms + BlobShFitTile + triangle + terms + 3 * workgroupSize + 1;
  return { terms, legendre, triangle, perThread, workgroupBytes: 4 * words };
}

const ShFit = getBlobShFitLayout(BlobShFitMaxDegree, BlobShFitWorkgroupSize);

const blob_thread_wgsl = /* wgsl */ `
const NoCell = 0xffffffffu;

fn threadIndex(id: vec3<u32>, workgroupCount: vec3<u32>) -> u32 {
    return id.x + id.y * workgroupCount.x * WorkgroupSizeX;
}
`;

/**
 * The segments' grids (`segments`, three `vec4<u32>` a segment: the grid's min and first cell, its inverse cell size
 * and first atom, its size and end atom; floats as bits): a segment by atom or by cell, a point's cell
 */
const blob_segment_wgsl = /* wgsl */ `
struct Grid {
    min: vec3<f32>,
    inv: vec3<f32>,
    size: vec3<i32>,
    /** the segment's first cell */
    first: u32,
}

fn getGrid(s: u32) -> Grid {
    let r0 = segments[s * 3u];
    let r1 = segments[s * 3u + 1u];
    let r2 = segments[s * 3u + 2u];
    return Grid(bitcast<vec3<f32>>(r0.xyz), bitcast<vec3<f32>>(r1.xyz), vec3<i32>(r2.xyz), r0.w);
}

/** the last segment whose \`word\` (of its record's vec4 \`row\`) is at or below \`v\`: its first atom or cell */
fn findSegment(v: u32, row: u32) -> u32 {
    var lo = 0u;
    var hi = u32(uParams.uSegmentCount) - 1u;
    while (lo < hi) {
        let mid = (lo + hi + 1u) / 2u;
        if (segments[mid * 3u + row].w <= v) {
            lo = mid;
        } else {
            hi = mid - 1u;
        }
    }
    return lo;
}

/** the grid cell of \`p\`, clamped into the grid */
fn gridCell(g: Grid, p: vec3<f32>) -> vec3<i32> {
    let f = floor((p - g.min) * g.inv);
    return vec3<i32>(clamp(f, vec3<f32>(0.0), vec3<f32>(g.size - vec3<i32>(1))));
}

/** the index of a cell of the segment's grid among all segments' cells, as \`GridLookup3D\`'s (z fastest) */
fn cellIndex(g: Grid, c: vec3<i32>) -> u32 {
    return g.first + u32((c.x * g.size.y + c.y) * g.size.z + c.z);
}
`;

/**
 * Per atom: its cell in its segment's grid, counted per cell, its rank among the cell's atoms in `atomRank` (in any
 * order); an atom in no segment or with a non-finite coordinate in no cell and no cluster (`assignment`)
 */
export const blob_bin_wgsl = /* wgsl */ `
${blob_thread_wgsl}
${blob_segment_wgsl}

fn isFinite3(p: vec3<f32>) -> bool {
    // by the exponent bits: a comparison with itself may be optimized away
    let e = (bitcast<vec3<u32>>(p) >> vec3<u32>(23u)) & vec3<u32>(0xffu);
    return all(e != vec3<u32>(0xffu));
}

@compute @workgroup_size(WorkgroupSizeX)
fn main(@builtin(global_invocation_id) id: vec3<u32>, @builtin(num_workgroups) workgroupCount: vec3<u32>) {
    let i = threadIndex(id, workgroupCount);
    if (i >= u32(uParams.uCount)) {
        return;
    }
    let s = findSegment(i, 1u);
    let p = atoms[i].xyz;
    if (i < segments[s * 3u + 1u].w || i >= segments[s * 3u + 2u].w || !isFinite3(p)) {
        atomCell[i] = NoCell;
        assignment[i] = NoCell;
        return;
    }
    let g = getGrid(s);
    let cell = cellIndex(g, gridCell(g, p));
    atomCell[i] = cell;
    atomRank[i] = atomicAdd(&cellCounts[cell], 1u);
}
`;

/** Per item: its place in the items ordered by cell (`cellStarts`, the counts' exclusive prefix sum) */
export const blob_scatter_wgsl = /* wgsl */ `
${blob_thread_wgsl}

@compute @workgroup_size(WorkgroupSizeX)
fn main(@builtin(global_invocation_id) id: vec3<u32>, @builtin(num_workgroups) workgroupCount: vec3<u32>) {
    let i = threadIndex(id, workgroupCount);
    if (i >= u32(uParams.uCount)) {
        return;
    }
    let cell = atomCell[i];
    if (cell == NoCell) {
        return;
    }
    sorted[cellStarts[cell] + atomRank[i]] = i;
}
`;

/** Per cell: 1 where it holds atoms, the mark whose exclusive prefix sum numbers the bins */
export const blob_occupied_wgsl = /* wgsl */ `
${blob_thread_wgsl}

@compute @workgroup_size(WorkgroupSizeX)
fn main(@builtin(global_invocation_id) id: vec3<u32>, @builtin(num_workgroups) workgroupCount: vec3<u32>) {
    let c = threadIndex(id, workgroupCount);
    if (c >= u32(uParams.uCellCount)) {
        return;
    }
    occupied[c] = select(0u, 1u, cellCounts[c] > 0u);
}
`;

/**
 * Per occupied cell: its bin's first place in the sorted atoms and its atom count, bins in ascending cell order, and
 * the bin's segment
 */
export const blob_bins_wgsl = /* wgsl */ `
${blob_thread_wgsl}
${blob_segment_wgsl}

@compute @workgroup_size(WorkgroupSizeX)
fn main(@builtin(global_invocation_id) id: vec3<u32>, @builtin(num_workgroups) workgroupCount: vec3<u32>) {
    let c = threadIndex(id, workgroupCount);
    if (c >= u32(uParams.uCellCount)) {
        return;
    }
    let count = cellCounts[c];
    if (count > 0u) {
        let b = binIndex[c];
        bins[b] = vec2<u32>(cellStarts[c], count);
        binSegments[b] = findSegment(c, 0u);
    }
}
`;

/** One thread: the bin count (the marks' total) and the seeds' dispatch, a workgroup a bin (in rows past the limit) */
export const blob_bin_args_wgsl = /* wgsl */ `
@compute @workgroup_size(WorkgroupSizeX)
fn main(@builtin(local_invocation_id) lid: vec3<u32>) {
    if (lid.x != 0u) {
        return;
    }
    let n = binTotal[0];
    binCount[0] = n;
    let x = min(n, u32(uParams.uMaxWorkgroups));
    args[0] = x;
    args[1] = select(1u, (n + x - 1u) / max(x, 1u), x > 0u);
    args[2] = 1u;
}
`;

/**
 * A group's atoms (a range of `sorted`) by the workgroup: sorted by index (a bitonic sort in place, all
 * compare-exchanges ascending, so a count that is not a power of two needs no padding), their mean in a fixed order.
 * The same at every run (no atomics), the atoms in the CPU's order
 */
const blob_group_sort_wgsl = /* wgsl */ `
fn compareSwap(a: u32, b: u32) {
    let x = sorted[a];
    let y = sorted[b];
    if (x > y) {
        sorted[a] = y;
        sorted[b] = x;
    }
}

/** the \`n\` atoms of \`sorted\` from \`start\` by index, by the workgroup (a bitonic sort in place) */
fn sortGroup(start: u32, n: u32, lane: u32) {
    var size = 1u;
    while (size < n) {
        size *= 2u;
    }
    let pairs = size / 2u;
    for (var k = 2u; k <= size; k *= 2u) {
        // merging blocks of k: the first step compares mirrored pairs, the rest halves
        let half = k / 2u;
        for (var p = lane; p < pairs; p += WorkgroupSizeX) {
            let o = p % half;
            let base = (p / half) * k;
            let j = base + k - 1u - o;
            if (j < n) {
                compareSwap(start + base + o, start + j);
            }
        }
        storageBarrier();
        for (var s = half / 2u; s >= 1u; s /= 2u) {
            for (var p = lane; p < pairs; p += WorkgroupSizeX) {
                let i = (p / s) * 2u * s + p % s;
                if (i + s < n) {
                    compareSwap(start + i, start + i + s);
                }
            }
            storageBarrier();
        }
    }
}

var<workgroup> sums: array<vec3<f32>, WorkgroupSizeX>;

/**
 * The mean of the group's sorted atoms, by the workgroup: each thread sums a fixed stride in order, relative to the
 * first atom, the sums reduced in a fixed tree (the result valid in every thread)
 */
fn groupMean(start: u32, n: u32, lane: u32) -> vec3<f32> {
    let origin = atoms[sorted[start]].xyz;
    var sum = vec3<f32>(0.0);
    for (var q = lane; q < n; q += WorkgroupSizeX) {
        sum += atoms[sorted[start + q]].xyz - origin;
    }
    sums[lane] = sum;
    workgroupBarrier();
    for (var s = WorkgroupSizeX / 2u; s > 0u; s /= 2u) {
        if (lane < s) {
            sums[lane] += sums[lane + s];
        }
        workgroupBarrier();
    }
    return origin + sums[0] / f32(n);
}
`;

/** A workgroup a group of atoms (a bin, or a cluster): its atoms sorted, each assigned the group, then their mean */
export const blob_seeds_wgsl = /* wgsl */ `
${blob_group_sort_wgsl}

@compute @workgroup_size(WorkgroupSizeX)
fn main(
    @builtin(local_invocation_id) lid: vec3<u32>,
    @builtin(workgroup_id) wid: vec3<u32>,
    @builtin(num_workgroups) workgroupCount: vec3<u32>,
) {
    let bin = wid.x + wid.y * workgroupCount.x;
    if (bin >= binCount[0]) {
        return;
    }
    let range = bins[bin];
    let start = range.x;
    let n = range.y;
    if (n == 0u) {
        return;
    }
    sortGroup(start, n, lid.x);
    for (var q = lid.x; q < n; q += WorkgroupSizeX) {
        assignment[sorted[start + q]] = bin;
    }
    let mean = groupMean(start, n, lid.x);
    if (lid.x == 0u) {
        means[bin] = vec4<f32>(mean, f32(n));
    }
}
`;

/**
 * Per cluster: its centre's cell in its segment's grid, counted per cell (`centreCounts`, a count past the last cell
 * so that the counts' prefix sum ends each cell's centres), its rank among the cell's; a slot past the cluster count
 * in no cell
 */
export const blob_centre_bin_wgsl = /* wgsl */ `
${blob_thread_wgsl}
${blob_segment_wgsl}

@compute @workgroup_size(WorkgroupSizeX)
fn main(@builtin(global_invocation_id) id: vec3<u32>, @builtin(num_workgroups) workgroupCount: vec3<u32>) {
    let c = threadIndex(id, workgroupCount);
    if (c >= u32(uParams.uCount)) {
        return;
    }
    if (c >= binCount[0]) {
        centreCell[c] = NoCell;
        return;
    }
    let g = getGrid(binSegments[c]);
    let cell = cellIndex(g, gridCell(g, means[c].xyz));
    centreCell[c] = cell;
    centreRank[c] = atomicAdd(&centreCounts[cell], 1u);
}
`;

/**
 * Per atom: its nearest centre (a Lloyd pass's assignment) among its segment's, by rings of cells around its own
 * (the centres binned by cell, `centreStarts` the starts of the cells and their end), from its cluster's (the hint):
 * done once the ring holds every centre within the nearest's distance, or the grid. On a tie the hint, else the lower
 * cluster. An atom in no cluster stays in none
 */
const blob_assign_atom_wgsl = /* wgsl */ `
${blob_thread_wgsl}
${blob_segment_wgsl}

fn assignAtom(i: u32) {
    let hint = assignment[i];
    if (hint == NoCell) {
        return;
    }
    let g = getGrid(findSegment(i, 1u));
    let p = atoms[i].xyz;
    let c = gridCell(g, p);
    // the rings past a cell's side hold every centre within that distance: the shortest side bounds them
    let side = 1.0 / max(g.inv.x, max(g.inv.y, g.inv.z));
    var best = hint;
    let h = means[hint].xyz - p;
    var bestSq = dot(h, h);
    let maxR = max(g.size.x, max(g.size.y, g.size.z));
    for (var r = 0; r <= maxR; r++) {
        let lo = max(c - vec3<i32>(r), vec3<i32>(0));
        let hi = min(c + vec3<i32>(r), g.size - vec3<i32>(1));
        for (var x = lo.x; x <= hi.x; x++) {
            let ax = abs(x - c.x);
            for (var y = lo.y; y <= hi.y; y++) {
                let ay = abs(y - c.y);
                // the ring only: inside it in x and y, its two z faces
                let zStep = select(1, 2 * r, ax < r && ay < r);
                let z0 = select(lo.z, c.z - r, zStep > 1);
                for (var z = z0; z <= hi.z; z += zStep) {
                    if (z < lo.z) {
                        continue;
                    }
                    let cell = cellIndex(g, vec3<i32>(x, y, z));
                    for (var q = centreStarts[cell]; q < centreStarts[cell + 1u]; q++) {
                        let k = centreSorted[q];
                        let d = means[k].xyz - p;
                        let dSq = dot(d, d);
                        if (dSq < bestSq || (dSq == bestSq && best != hint && k < best)) {
                            best = k;
                            bestSq = dSq;
                        }
                    }
                }
            }
        }
        let reach = f32(r) * side;
        if (bestSq <= reach * reach || (all(c - vec3<i32>(r) <= vec3<i32>(0)) && all(c + vec3<i32>(r) >= g.size - vec3<i32>(1)))) {
            break;
        }
    }
    assignment[i] = best;
}
`;

export const blob_assign_wgsl = /* wgsl */ `
${blob_assign_atom_wgsl}

@compute @workgroup_size(WorkgroupSizeX)
fn main(@builtin(global_invocation_id) id: vec3<u32>, @builtin(num_workgroups) workgroupCount: vec3<u32>) {
    let i = threadIndex(id, workgroupCount);
    if (i < u32(uParams.uCount)) {
        assignAtom(i);
    }
}
`;

/** Per atom: counted in its cluster, its rank among the cluster's atoms (in any order) */
export const blob_count_wgsl = /* wgsl */ `
${blob_thread_wgsl}

@compute @workgroup_size(WorkgroupSizeX)
fn main(@builtin(global_invocation_id) id: vec3<u32>, @builtin(num_workgroups) workgroupCount: vec3<u32>) {
    let i = threadIndex(id, workgroupCount);
    if (i >= u32(uParams.uCount)) {
        return;
    }
    let a = assignment[i];
    if (a == NoCell) {
        return;
    }
    atomRank[i] = atomicAdd(&clusterCounts[a], 1u);
}
`;

/** Per cluster: its first place in the atoms sorted by cluster and its atom count (none for an empty one) */
export const blob_ranges_wgsl = /* wgsl */ `
${blob_thread_wgsl}

@compute @workgroup_size(WorkgroupSizeX)
fn main(@builtin(global_invocation_id) id: vec3<u32>, @builtin(num_workgroups) workgroupCount: vec3<u32>) {
    let c = threadIndex(id, workgroupCount);
    if (c >= u32(uParams.uCount) || c >= binCount[0]) {
        return;
    }
    bins[c] = vec2<u32>(clusterStarts[c], clusterCounts[c]);
}
`;

/** The batch of e-means (`eMeansBatch` of core's k-means, the same integer hash): see `blob-batch-key` */
const blob_batch_hash_wgsl = /* wgsl */ `
fn pcgHash(v: u32) -> u32 {
    let state = v * 747796405u + 2891336453u;
    let word = ((state >> ((state >> 28u) + 4u)) ^ state) * 277803737u;
    return (word >> 22u) ^ word;
}
`;

/**
 * Per atom in a cluster: its batch of the epoch (`uEpochKey`, core's `eMeansEpochKey`) by a hash of its place in its
 * segment, `uBatches` batches (at most 2^16), counted per batch, its rank among the batch's atoms (in any order): the
 * atoms then scattered by batch (`blob-scatter`)
 */
export const blob_batch_key_wgsl = /* wgsl */ `
${blob_thread_wgsl}
${blob_segment_wgsl}
${blob_batch_hash_wgsl}

@compute @workgroup_size(WorkgroupSizeX)
fn main(@builtin(global_invocation_id) id: vec3<u32>, @builtin(num_workgroups) workgroupCount: vec3<u32>) {
    let i = threadIndex(id, workgroupCount);
    if (i >= u32(uParams.uCount)) {
        return;
    }
    if (assignment[i] == NoCell) {
        atomCell[i] = NoCell;
        return;
    }
    let t = i - segments[findSegment(i, 1u) * 3u + 1u].w;
    let b = ((pcgHash(t + u32(uParams.uEpochKey)) >> 16u) * u32(uParams.uBatches)) >> 16u;
    atomCell[i] = b;
    atomRank[i] = atomicAdd(&batchCounts[b], 1u);
}
`;

/**
 * One workgroup: per batch its dispatch (`batchArgs`, three words a batch), a thread an atom of it in rows past the
 * limit (the threads' kernels have this kernel's workgroup size), from the batches' starts (the counts' exclusive
 * prefix sum, one past the last batch: the end)
 */
export const blob_batch_args_wgsl = /* wgsl */ `
@compute @workgroup_size(WorkgroupSizeX)
fn main(@builtin(local_invocation_id) lid: vec3<u32>) {
    for (var b = lid.x; b < u32(uParams.uBatches); b += WorkgroupSizeX) {
        let workgroups = (batchStarts[b + 1u] - batchStarts[b] + WorkgroupSizeX - 1u) / WorkgroupSizeX;
        let x = min(workgroups, u32(uParams.uMaxWorkgroups));
        batchArgs[b * 3u] = x;
        batchArgs[b * 3u + 1u] = select(1u, (workgroups + x - 1u) / max(x, 1u), x > 0u);
        batchArgs[b * 3u + 2u] = 1u;
    }
}
`;

/** a thread a batch's atom (`uBatch`, in `batchOrder` from its start); `batchAtom` its atom */
const blob_batch_thread_wgsl = /* wgsl */ `
fn batchAtom(id: vec3<u32>, workgroupCount: vec3<u32>) -> u32 {
    let b = u32(uParams.uBatch);
    let t = threadIndex(id, workgroupCount);
    let start = batchStarts[b];
    if (t >= batchStarts[b + 1u] - start) {
        return NoCell;
    }
    return batchOrder[start + t];
}
`;

/** Per atom of the batch: its nearest centre (`blob-assign`'s) */
export const blob_batch_assign_wgsl = /* wgsl */ `
${blob_assign_atom_wgsl}
${blob_batch_thread_wgsl}

@compute @workgroup_size(WorkgroupSizeX)
fn main(@builtin(global_invocation_id) id: vec3<u32>, @builtin(num_workgroups) workgroupCount: vec3<u32>) {
    let i = batchAtom(id, workgroupCount);
    if (i != NoCell) {
        assignAtom(i);
    }
}
`;

/** Per atom of the batch: counted in its cluster, its rank among the cluster's batch atoms (in any order) */
export const blob_batch_count_wgsl = /* wgsl */ `
${blob_thread_wgsl}
${blob_batch_thread_wgsl}

@compute @workgroup_size(WorkgroupSizeX)
fn main(@builtin(global_invocation_id) id: vec3<u32>, @builtin(num_workgroups) workgroupCount: vec3<u32>) {
    let i = batchAtom(id, workgroupCount);
    if (i != NoCell) {
        atomRank[i] = atomicAdd(&clusterCounts[assignment[i]], 1u);
    }
}
`;

/** Per atom of the batch: its place in the batch's atoms ordered by cluster */
export const blob_batch_scatter_wgsl = /* wgsl */ `
${blob_thread_wgsl}
${blob_batch_thread_wgsl}

@compute @workgroup_size(WorkgroupSizeX)
fn main(@builtin(global_invocation_id) id: vec3<u32>, @builtin(num_workgroups) workgroupCount: vec3<u32>) {
    let i = batchAtom(id, workgroupCount);
    if (i != NoCell) {
        sorted[clusterStarts[assignment[i]] + atomRank[i]] = i;
    }
}
`;

/**
 * A workgroup a cluster: e-means' update of its running average (`eMeans3D`'s `S, N <- γ (S, N) + α (sum, count)`)
 * by the batch's atoms of the cluster (their mean as `blob-seeds`' : sorted by index, a fixed reduction), held as the
 * centre and the count: `N' = γ N + α n`, `c' = c + α n (m - c) / N'` (`S / N` without the sums' magnitude); a
 * cluster without atoms in the batch keeps its centre, its count decays
 */
export const blob_batch_update_wgsl = /* wgsl */ `
${blob_group_sort_wgsl}

@compute @workgroup_size(WorkgroupSizeX)
fn main(
    @builtin(local_invocation_id) lid: vec3<u32>,
    @builtin(workgroup_id) wid: vec3<u32>,
    @builtin(num_workgroups) workgroupCount: vec3<u32>,
) {
    let c = wid.x + wid.y * workgroupCount.x;
    if (c >= binCount[0]) {
        return;
    }
    let range = bins[c];
    let start = range.x;
    let n = range.y;
    let alpha = uParams.uAlpha;
    let w = (1.0 - alpha) * weights[c];
    if (n == 0u) {
        if (lid.x == 0u) {
            weights[c] = w;
        }
        return;
    }
    sortGroup(start, n, lid.x);
    let m = groupMean(start, n, lid.x);
    if (lid.x == 0u) {
        let an = alpha * f32(n);
        let nw = w + an;
        let centre = means[c];
        means[c] = vec4<f32>(centre.xyz + (m - centre.xyz) * (an / nw), centre.w);
        weights[c] = nw;
    }
}
`;

/**
 * A workgroup a group (`blob-seeds`' layout: its atoms sorted, its mean): the ellipsoid blob of the CPU's fit
 * (`fitBlobs`): the covariance of the atoms about the mean (unnormalised), their mean radius plus `uRadiusOffset`, the
 * atom nearest the mean (on a tie the lower), reduced in a fixed tree; then one thread solves the covariance's
 * eigensystem (cyclic Jacobi), the semi-axes `sqrt(3 λ / n)` (`momentsAxesOfCovariance`) largest first, each plus the
 * mean radius, a degenerate one (under 1e-6) the mean radius alone; a single atom a sphere. Written as five `vec4`
 * a blob: the centre and the largest semi-axis, each axis over its semi-axis (`q = Σ (d · w)²`) and the semi-axis,
 * the half-widths of its box at the density's cutoff (2); and its atom in `blobAtoms` (`NoCell` for an empty group:
 * no blob)
 */
export const blob_fit_wgsl = /* wgsl */ `
const NoCell = 0xffffffffu;
const Cutoff = 2.0;

var<workgroup> covs: array<array<f32, 7>, WorkgroupSizeX>;
var<workgroup> nearestSq: array<f32, WorkgroupSizeX>;
var<workgroup> nearestAtom: array<u32, WorkgroupSizeX>;

/** one Jacobi rotation zeroing \`a[p][q]\` of the symmetric \`a\`, accumulated into the columns of \`v\` */
fn rotate(a: ptr<function, array<vec3<f32>, 3>>, v: ptr<function, array<vec3<f32>, 3>>, p: u32, q: u32) {
    let apq = (*a)[p][q];
    let app = (*a)[p][p];
    let aqq = (*a)[q][q];
    if (abs(apq) <= 1e-12 * (abs(app) + abs(aqq)) || apq == 0.0) {
        (*a)[p][q] = 0.0;
        (*a)[q][p] = 0.0;
        return;
    }
    let theta = (aqq - app) / (2.0 * apq);
    let t = select(-1.0, 1.0, theta >= 0.0) / (abs(theta) + sqrt(theta * theta + 1.0));
    let c = 1.0 / sqrt(t * t + 1.0);
    let s = t * c;
    let r = 3u - p - q;
    let arp = (*a)[r][p];
    let arq = (*a)[r][q];
    (*a)[p][p] = app - t * apq;
    (*a)[q][q] = aqq + t * apq;
    (*a)[p][q] = 0.0;
    (*a)[q][p] = 0.0;
    (*a)[r][p] = c * arp - s * arq;
    (*a)[p][r] = (*a)[r][p];
    (*a)[r][q] = s * arp + c * arq;
    (*a)[q][r] = (*a)[r][q];
    for (var k = 0u; k < 3u; k++) {
        let vkp = (*v)[k][p];
        let vkq = (*v)[k][q];
        (*v)[k][p] = c * vkp - s * vkq;
        (*v)[k][q] = s * vkp + c * vkq;
    }
}

@compute @workgroup_size(WorkgroupSizeX)
fn main(
    @builtin(local_invocation_id) lid: vec3<u32>,
    @builtin(workgroup_id) wid: vec3<u32>,
    @builtin(num_workgroups) workgroupCount: vec3<u32>,
) {
    let g = wid.x + wid.y * workgroupCount.x;
    if (g >= binCount[0]) {
        return;
    }
    let range = bins[g];
    let start = range.x;
    let n = range.y;
    if (n == 0u) {
        if (lid.x == 0u) {
            blobAtoms[g] = NoCell;
        }
        return;
    }
    let m = means[g].xyz;
    var c = array<f32, 7>(0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0);
    var bestSq = 3.4e38;
    var bestAtom = NoCell;
    for (var q = lid.x; q < n; q += WorkgroupSizeX) {
        let i = sorted[start + q];
        let atom = atoms[i];
        let d = atom.xyz - m;
        c[0] += d.x * d.x;
        c[1] += d.x * d.y;
        c[2] += d.x * d.z;
        c[3] += d.y * d.y;
        c[4] += d.y * d.z;
        c[5] += d.z * d.z;
        c[6] += atom.w;
        // the atoms come in order: the first strictly nearer wins a tie
        let dSq = dot(d, d);
        if (dSq < bestSq) {
            bestSq = dSq;
            bestAtom = i;
        }
    }
    covs[lid.x] = c;
    nearestSq[lid.x] = bestSq;
    nearestAtom[lid.x] = bestAtom;
    workgroupBarrier();
    for (var s = WorkgroupSizeX / 2u; s > 0u; s /= 2u) {
        if (lid.x < s) {
            for (var k = 0u; k < 7u; k++) {
                covs[lid.x][k] += covs[lid.x + s][k];
            }
            let o = nearestSq[lid.x + s];
            let b = nearestSq[lid.x];
            if (o < b || (o == b && nearestAtom[lid.x + s] < nearestAtom[lid.x])) {
                nearestSq[lid.x] = o;
                nearestAtom[lid.x] = nearestAtom[lid.x + s];
            }
        }
        workgroupBarrier();
    }
    if (lid.x != 0u) {
        return;
    }
    let cov = covs[0];
    let radius = cov[6] / f32(n) + uParams.uRadiusOffset;
    var u = array<vec3<f32>, 3>(vec3<f32>(1.0, 0.0, 0.0), vec3<f32>(0.0, 1.0, 0.0), vec3<f32>(0.0, 0.0, 1.0));
    var axes = vec3<f32>(radius);
    if (n > 1u) {
        var a = array<vec3<f32>, 3>(
            vec3<f32>(cov[0], cov[1], cov[2]),
            vec3<f32>(cov[1], cov[3], cov[4]),
            vec3<f32>(cov[2], cov[4], cov[5]),
        );
        var v = array<vec3<f32>, 3>(vec3<f32>(1.0, 0.0, 0.0), vec3<f32>(0.0, 1.0, 0.0), vec3<f32>(0.0, 0.0, 1.0));
        for (var sweep = 0; sweep < 12; sweep++) {
            if (a[0][1] == 0.0 && a[0][2] == 0.0 && a[1][2] == 0.0) {
                break;
            }
            rotate(&a, &v, 0u, 1u);
            rotate(&a, &v, 0u, 2u);
            rotate(&a, &v, 1u, 2u);
        }
        // the eigenvectors are the columns of v, sorted by eigenvalue, largest first
        var l = vec3<f32>(a[0][0], a[1][1], a[2][2]);
        var e = array<vec3<f32>, 3>(
            vec3<f32>(v[0][0], v[1][0], v[2][0]),
            vec3<f32>(v[0][1], v[1][1], v[2][1]),
            vec3<f32>(v[0][2], v[1][2], v[2][2]),
        );
        for (var i = 0u; i < 2u; i++) {
            for (var j = 0u; j < 2u - i; j++) {
                if (l[j] < l[j + 1u]) {
                    let lt = l[j];
                    l[j] = l[j + 1u];
                    l[j + 1u] = lt;
                    let et = e[j];
                    e[j] = e[j + 1u];
                    e[j + 1u] = et;
                }
            }
        }
        let s = sqrt(max(l, vec3<f32>(0.0)) / (f32(n) / 3.0));
        u = array<vec3<f32>, 3>(normalize(e[0]), normalize(e[1]), normalize(e[2]));
        axes = select(vec3<f32>(0.0), s, s > vec3<f32>(1e-6)) + vec3<f32>(radius);
    }
    blobAtoms[g] = nearestAtom[0];
    blobs[g * 5u] = vec4<f32>(m, max(axes.x, max(axes.y, axes.z)));
    var pad = vec3<f32>(0.0);
    for (var k = 0u; k < 3u; k++) {
        blobs[g * 5u + 1u + k] = vec4<f32>(u[k] / axes[k], axes[k]);
        let e = u[k] * axes[k];
        pad += e * e;
    }
    blobs[g * 5u + 4u] = vec4<f32>(Cutoff * sqrt(pad), 0.0);
}
`;

/**
 * Real spherical harmonics up to `MaxDegree` (`spherical-harmonics.ts`' `realSph`): a direction's terms by the flat
 * index `l * l + l + m`, the associated Legendre values without their `sin^m` (the recurrences in `l` keep the factor:
 * `P_l^m = sin^m Q_l^m`), which comes with `cos(m phi)`, `sin(m phi)` as the powers of `(x + i y) / r`: no angles
 */
const blob_sh_wgsl = /* wgsl */ `
const MaxDegree = ${BlobShFitMaxDegree};
const MaxTerms = ${ShFit.terms};
const MaxLegendre = ${ShFit.legendre};

fn legendreIndex(l: i32, m: i32) -> i32 {
    return l * (l + 1) / 2 + m;
}

/** the terms' normalisation by (l, m >= 0), realSph's, its sqrt(2) folded in for m > 0 */
fn shNorms(degree: i32) -> array<f32, MaxLegendre> {
    var n: array<f32, MaxLegendre>;
    for (var l = 0; l <= degree; l++) {
        for (var m = 0; m <= l; m++) {
            var ratio = 1.0;
            for (var k = l - m + 1; k <= l + m; k++) {
                ratio /= f32(k);
            }
            let f = select(1.0, 1.4142135623730951, m > 0);
            n[legendreIndex(l, m)] = f * sqrt(f32(2 * l + 1) / (4.0 * 3.141592653589793) * ratio);
        }
    }
    return n;
}

/** the terms of the unit direction d into t: the normalised Legendre values by the azimuth's powers */
fn shTerms(degree: i32, d: vec3<f32>, norms: ptr<function, array<f32, MaxLegendre>>, t: ptr<function, array<f32, MaxTerms>>) {
    let x = d.z;
    var q: array<f32, MaxLegendre>;
    q[0] = 1.0;
    var pmm = 1.0;
    var fact = 1.0;
    for (var m = 1; m <= degree; m++) {
        pmm *= -fact;
        fact += 2.0;
        q[legendreIndex(m, m)] = pmm;
    }
    for (var m = 0; m < degree; m++) {
        q[legendreIndex(m + 1, m)] = x * f32(2 * m + 1) * q[legendreIndex(m, m)];
    }
    for (var m = 0; m <= degree; m++) {
        for (var l = m + 2; l <= degree; l++) {
            q[legendreIndex(l, m)] =
                (x * f32(2 * l - 1) * q[legendreIndex(l - 1, m)] - f32(l + m - 1) * q[legendreIndex(l - 2, m)]) / f32(l - m);
        }
    }
    var c = 1.0;
    var s = 0.0;
    for (var m = 0; m <= degree; m++) {
        for (var l = m; l <= degree; l++) {
            let k = (*norms)[legendreIndex(l, m)] * q[legendreIndex(l, m)];
            let base = l * l + l;
            if (m == 0) {
                (*t)[base] = k;
            } else {
                (*t)[base + m] = k * c;
                (*t)[base - m] = k * s;
            }
        }
        let cn = c * d.x - s * d.y;
        s = s * d.x + c * d.y;
        c = cn;
    }
}
`;

/**
 * A workgroup a group (`blob-fit`'s layout): the spherical-harmonics blob of the CPU's fit (`fitBlobs` with `shape`
 * `sh`, `fitSphericalHarmonics`): per atom (every `stride`-th past `MaxPoints`, as the CPU's) a sample along its
 * direction from the mean at its distance plus its radius plus `uRadiusOffset`; the normal equations of the terms up
 * to `uDegree` accumulated a tile of samples at a time (their terms in workgroup memory, a thread a few entries of
 * the triangle and the right-hand side), regularized by `uRegularization` times their mean diagonal per band
 * (`1 + l(l + 1)`), solved by a Cholesky factorization in place (a column at a time, the trailing update over the
 * threads; a pivot not positive: the mean radius's sphere). The atom nearest the mean as `blob-fit`'s. Written as
 * `uBlobVec4s` `vec4` a blob: the centre and its largest radius (the samples' largest by 1.25, the CPU's clamp),
 * three unused, the half-widths of its box at the density's cutoff (2), then the coefficients
 */
export const blob_fit_sh_wgsl = /* wgsl */ `
const NoCell = 0xffffffffu;
const Cutoff = 2.0;
const MaxPoints = 8192u;
const Overshoot = 1.25;
const Tile = ${BlobShFitTile};
const MaxTriangle = ${ShFit.triangle};
const PerThread = ${ShFit.perThread};
${blob_sh_wgsl}

var<workgroup> tileTerms: array<array<f32, MaxTerms>, Tile>;
var<workgroup> tileR: array<f32, Tile>;
var<workgroup> tri: array<f32, MaxTriangle>;
var<workgroup> rhs: array<f32, MaxTerms>;
var<workgroup> nearestSq: array<f32, WorkgroupSizeX>;
var<workgroup> nearestAtom: array<u32, WorkgroupSizeX>;
var<workgroup> maxR: array<f32, WorkgroupSizeX>;
var<workgroup> failed: u32;

fn triIndex(i: i32, j: i32) -> i32 {
    return i * (i + 1) / 2 + j;
}

@compute @workgroup_size(WorkgroupSizeX)
fn main(
    @builtin(local_invocation_id) lid: vec3<u32>,
    @builtin(workgroup_id) wid: vec3<u32>,
    @builtin(num_workgroups) workgroupCount: vec3<u32>,
) {
    let g = wid.x + wid.y * workgroupCount.x;
    if (g >= binCount[0]) {
        return;
    }
    let range = bins[g];
    let start = range.x;
    let n = range.y;
    if (n == 0u) {
        if (lid.x == 0u) {
            blobAtoms[g] = NoCell;
        }
        return;
    }
    let centre = means[g].xyz;
    let degree = uParams.uDegree;
    let K = (degree + 1) * (degree + 1);
    let T = K * (K + 1) / 2;
    let stride = max(1u, (n + MaxPoints - 1u) / MaxPoints);
    let count = (n + stride - 1u) / stride;
    let t = i32(lid.x);
    var norms = shNorms(degree);

    // the nearest atom over all of them, the largest sample radius over the samples
    var bestSq = 3.4e38;
    var bestAtom = NoCell;
    var largest = 0.0;
    for (var q = lid.x; q < n; q += WorkgroupSizeX) {
        let i = sorted[start + q];
        let atom = atoms[i];
        let d = atom.xyz - centre;
        let dSq = dot(d, d);
        if (dSq < bestSq) {
            bestSq = dSq;
            bestAtom = i;
        }
        if (q % stride == 0u) {
            largest = max(largest, sqrt(dSq) + atom.w + uParams.uRadiusOffset);
        }
    }
    nearestSq[lid.x] = bestSq;
    nearestAtom[lid.x] = bestAtom;
    maxR[lid.x] = largest;

    // a thread's entries: the triangle's (a <= b) by rows, then the right-hand side's
    var ea: array<i32, PerThread>;
    var eb: array<i32, PerThread>;
    var acc: array<f32, PerThread>;
    for (var k = 0; k < PerThread; k++) {
        let e = t + k * i32(WorkgroupSizeX);
        ea[k] = -1;
        eb[k] = -1;
        acc[k] = 0.0;
        if (e < T) {
            var a = 0;
            var rest = e;
            while (rest >= K - a) {
                rest -= K - a;
                a++;
            }
            ea[k] = a;
            eb[k] = a + rest;
        } else if (e < T + K) {
            ea[k] = e - T;
        }
    }

    for (var tile = 0u; tile < count; tile += u32(Tile)) {
        if (t < Tile) {
            var terms: array<f32, MaxTerms>;
            var r = 0.0;
            let j = tile + u32(t);
            if (j < count) {
                let atom = atoms[sorted[start + j * stride]];
                let d = atom.xyz - centre;
                let dist = length(d);
                r = dist + atom.w + uParams.uRadiusOffset;
                let dir = select(vec3<f32>(1.0, 0.0, 0.0), d / dist, dist > 1e-8);
                if (r > 1e-12) {
                    shTerms(degree, dir, &norms, &terms);
                } else {
                    r = 0.0;
                }
            }
            for (var a = 0; a < K; a++) {
                tileTerms[t][a] = select(0.0, terms[a], r > 0.0);
            }
            tileR[t] = r;
        }
        workgroupBarrier();
        for (var k = 0; k < PerThread; k++) {
            let a = ea[k];
            if (a < 0) {
                continue;
            }
            let b = eb[k];
            var sum = 0.0;
            if (b >= 0) {
                for (var s = 0; s < Tile; s++) {
                    sum += tileTerms[s][a] * tileTerms[s][b];
                }
            } else {
                for (var s = 0; s < Tile; s++) {
                    sum += tileTerms[s][a] * tileR[s];
                }
            }
            acc[k] += sum;
        }
        workgroupBarrier();
    }
    for (var k = 0; k < PerThread; k++) {
        let a = ea[k];
        if (a < 0) {
            continue;
        }
        if (eb[k] >= 0) {
            tri[triIndex(eb[k], a)] = acc[k];
        } else {
            rhs[a] = acc[k];
        }
    }
    if (t == 0) {
        failed = 0u;
    }
    workgroupBarrier();

    // the regularization: the mean diagonal by band
    var trace = 0.0;
    for (var a = 0; a < K; a++) {
        trace += tri[triIndex(a, a)];
    }
    let meanDiag = trace / f32(K);
    let rhs0 = rhs[0];
    let diag0 = tri[0] + uParams.uRegularization * meanDiag;
    workgroupBarrier();
    for (var a = t; a < K; a += i32(WorkgroupSizeX)) {
        let l = i32(floor(sqrt(f32(a)) + 1e-4));
        tri[triIndex(a, a)] += uParams.uRegularization * meanDiag * f32(1 + l * (l + 1));
    }
    workgroupBarrier();

    // Cholesky, a column at a time: its pivot, its column below, the trailing triangle's update
    for (var j = 0; j < K; j++) {
        if (t == 0) {
            let d = tri[triIndex(j, j)];
            if (!(d > 0.0)) {
                failed = 1u;
            }
            tri[triIndex(j, j)] = sqrt(max(d, 1e-30));
        }
        workgroupBarrier();
        let pivot = tri[triIndex(j, j)];
        for (var i = j + 1 + t; i < K; i += i32(WorkgroupSizeX)) {
            tri[triIndex(i, j)] /= pivot;
        }
        workgroupBarrier();
        let m = K - j - 1;
        let pairs = m * (m + 1) / 2;
        for (var p = t; p < pairs; p += i32(WorkgroupSizeX)) {
            var ii = i32(floor((sqrt(8.0 * f32(p) + 1.0) - 1.0) / 2.0));
            while (ii * (ii + 1) / 2 > p) {
                ii--;
            }
            while ((ii + 1) * (ii + 2) / 2 <= p) {
                ii++;
            }
            let i = j + 1 + ii;
            let k = j + 1 + p - ii * (ii + 1) / 2;
            tri[triIndex(i, k)] -= tri[triIndex(i, j)] * tri[triIndex(k, j)];
        }
        workgroupBarrier();
    }

    // the reductions of the nearest atom and the largest radius
    for (var s = WorkgroupSizeX / 2u; s > 0u; s /= 2u) {
        if (lid.x < s) {
            let o = nearestSq[lid.x + s];
            let b = nearestSq[lid.x];
            if (o < b || (o == b && nearestAtom[lid.x + s] < nearestAtom[lid.x])) {
                nearestSq[lid.x] = o;
                nearestAtom[lid.x] = nearestAtom[lid.x + s];
            }
            maxR[lid.x] = max(maxR[lid.x], maxR[lid.x + s]);
        }
        workgroupBarrier();
    }
    if (t != 0) {
        return;
    }
    // the substitutions, forward then back, in rhs
    if (failed == 0u) {
        for (var i = 0; i < K; i++) {
            var sum = rhs[i];
            for (var k = 0; k < i; k++) {
                sum -= tri[triIndex(i, k)] * rhs[k];
            }
            rhs[i] = sum / tri[triIndex(i, i)];
        }
        for (var i = K - 1; i >= 0; i--) {
            var sum = rhs[i];
            for (var k = i + 1; k < K; k++) {
                sum -= tri[triIndex(k, i)] * rhs[k];
            }
            rhs[i] = sum / tri[triIndex(i, i)];
        }
    } else {
        for (var a = 1; a < K; a++) {
            rhs[a] = 0.0;
        }
        rhs[0] = rhs0 / diag0;
    }
    let radius = maxR[0] * Overshoot;
    let o = g * u32(uParams.uBlobVec4s);
    blobAtoms[g] = nearestAtom[0];
    blobs[o] = vec4<f32>(centre, radius);
    for (var k = 1u; k < 4u; k++) {
        blobs[o + k] = vec4<f32>(0.0);
    }
    blobs[o + 4u] = vec4<f32>(vec3<f32>(Cutoff * radius), 0.0);
    for (var a = 0; a < K; a += 4) {
        var v = vec4<f32>(0.0);
        for (var c = 0; c < 4; c++) {
            if (a + c < K) {
                v[c] = rhs[a + c];
            }
        }
        blobs[o + 5u + u32(a / 4)] = v;
    }
}
`;

/**
 * The fields' grids (`fieldSegments`, three `vec4<u32>` a segment): the grid's first point (f32 bits, on the world
 * lattice of the resolution) and its first cell along z in the stacked bricks' grid, its size and its first atom, its
 * blobs' largest pad (f32 bits, `blob-field-records`' copy of its record's, for the fill's reach); a
 * blob's range of cells (`[beg, end)`, as the CPU's fill visits them: its centre's cell and its padded box's cells
 * around, one more above); the words of a segment's record (`fieldRecords`, 12 a segment: its first kept slot, kept
 * and marked bricks, then the blobs' cell range offset by `RangeBias`, both by an atomic max, and their largest pad)
 */
const blob_field_wgsl = /* wgsl */ `
const RangeBias = 1073741824;
const RecordWords = 12u;

struct FieldGrid {
    min: vec3<f32>,
    originZ: i32,
    dim: vec3<i32>,
    atomStart: u32,
}

fn getFieldGrid(s: u32) -> FieldGrid {
    let r0 = fieldSegments[s * 3u];
    let r1 = fieldSegments[s * 3u + 1u];
    return FieldGrid(bitcast<vec3<f32>>(r0.xyz), i32(r0.w), vec3<i32>(r1.xyz), r1.w);
}

fn blobBeg(f: FieldGrid, centre: vec3<f32>, pad: vec3<f32>) -> vec3<i32> {
    let res = uParams.uResolution;
    return vec3<i32>(floor((centre - f.min) / res)) - vec3<i32>(ceil(pad / res));
}

fn blobEnd(f: FieldGrid, centre: vec3<f32>, pad: vec3<f32>) -> vec3<i32> {
    let res = uParams.uResolution;
    return vec3<i32>(floor((centre - f.min) / res)) + vec3<i32>(ceil(pad / res)) + vec3<i32>(2);
}
`;

/**
 * Per blob (a group with one): the bricks of its cells grown by two (`gd-mark`'s: the points of a crossed edge and of
 * its normals' central differences), within its segment's grid, flagged: its range's two cells below, and its end
 * (two past its last cell inside, the cell of its centre plus its pad's cells); its cell range and pad into its
 * segment's record (`fieldRecords`)
 */
export const blob_field_mark_wgsl = /* wgsl */ `
${blob_thread_wgsl}
${blob_field_wgsl}

@compute @workgroup_size(WorkgroupSizeX)
fn main(@builtin(global_invocation_id) id: vec3<u32>, @builtin(num_workgroups) workgroupCount: vec3<u32>) {
    let g = threadIndex(id, workgroupCount);
    if (g >= u32(uParams.uCount) || g >= binCount[0] || blobAtoms[g] == NoCell) {
        return;
    }
    let s = binSegments[g];
    let f = getFieldGrid(s);
    let o = g * u32(uParams.uBlobVec4s);
    let centre = blobs[o].xyz;
    let pad = blobs[o + 4u].xyz;
    let beg = blobBeg(f, centre, pad);
    let end = blobEnd(f, centre, pad);
    let r = s * RecordWords;
    for (var k = 0u; k < 3u; k++) {
        atomicMax(&fieldRecords[r + 3u + k], u32(RangeBias - beg[k]));
        atomicMax(&fieldRecords[r + 6u + k], u32(RangeBias + end[k]));
    }
    atomicMax(&fieldRecords[r + 9u], bitcast<u32>(max(pad.x, max(pad.y, pad.z))));
    let lo = max(beg - vec3<i32>(2), vec3<i32>(0));
    let hi = min(end, f.dim - vec3<i32>(1));
    if (any(hi < lo)) {
        return;
    }
    let shift = vec3<i32>(0, 0, f.originZ);
    let b0 = (lo + shift) / 8;
    let b1 = (hi + shift) / 8;
    let bd = uParams.uBrickDim;
    for (var z = b0.z; z <= b1.z; z++) {
        for (var y = b0.y; y <= b1.y; y++) {
            for (var x = b0.x; x <= b1.x; x++) {
                brickFlags[u32(x + y * bd.x + z * bd.x * bd.y)] = 1u;
            }
        }
    }
}
`;

/**
 * Per blob (a group with one): its group in the field, by its atom (`blobAtoms`), `NoCell` none: the atom's in
 * `atomGroups` where mapped (`uMapped`), else its index in its segment
 */
export const blob_field_groups_wgsl = /* wgsl */ `
${blob_thread_wgsl}
${blob_field_wgsl}

@compute @workgroup_size(WorkgroupSizeX)
fn main(@builtin(global_invocation_id) id: vec3<u32>, @builtin(num_workgroups) workgroupCount: vec3<u32>) {
    let g = threadIndex(id, workgroupCount);
    if (g >= u32(uParams.uCount) || g >= binCount[0]) {
        return;
    }
    let a = blobAtoms[g];
    if (a == NoCell) {
        blobGroups[g] = NoCell;
    } else if (uParams.uMapped != 0) {
        blobGroups[g] = atomGroups[a];
    } else {
        blobGroups[g] = a - getFieldGrid(binSegments[g]).atomStart;
    }
}
`;

/**
 * Eight workgroups a kept brick (a cell a thread, by slot as the marching cubes read them): the cell's field, the sum
 * of its blobs' `exp(-α q)` where `q` is at most the cutoff's 4 (`computeBlobSurface`'s, within each blob's cell
 * range): an ellipsoid's `Σ (d · w)²`, a spherical-harmonics blob's (`uDegree` 0 or more) `|d|² / R²`, `R` its
 * radius in the direction of `d` from its coefficients (`blob-fit-sh`'s; the CPU's a table of them) within `1e-3` and
 * its largest; and the group of the largest (on a tie the lower blob, the CPU's order) plus one, 0 none; the
 * blobs found by their centres binned in the segment's clustering grid (`centreStarts`, `centreSorted`) within the
 * segment's largest pad of the brick. A cell beyond its segment's grid 0
 */
export const blob_field_fill_wgsl = /* wgsl */ `
const NoCell = 0xffffffffu;
${blob_segment_wgsl}
${blob_field_wgsl}
${blob_sh_wgsl}

/** the last field segment whose first cell along z is at or below \`z\` */
fn findFieldSegment(z: i32) -> u32 {
    var lo = 0u;
    var hi = u32(uParams.uSegmentCount) - 1u;
    while (lo < hi) {
        let mid = (lo + hi + 1u) / 2u;
        if (i32(fieldSegments[mid * 3u].w) <= z) {
            lo = mid;
        } else {
            hi = mid - 1u;
        }
    }
    return lo;
}

@compute @workgroup_size(WorkgroupSizeX)
fn main(
    @builtin(local_invocation_id) lid: vec3<u32>,
    @builtin(workgroup_id) wid: vec3<u32>,
    @builtin(num_workgroups) workgroupCount: vec3<u32>,
) {
    let w = wid.x + wid.y * workgroupCount.x;
    let slot = w / 8u;
    if (slot >= brickMeta[0]) {
        return;
    }
    let local = (w % 8u) * WorkgroupSizeX + lid.x;
    let out = slot * 512u + local;
    let brick = i32(brickMeta[u32(uParams.uMetaSlots) + slot]);
    let bd = uParams.uBrickDim;
    let b = vec3<i32>(brick % bd.x, (brick / bd.x) % bd.y, brick / (bd.x * bd.y));
    let stacked = b * 8;
    let s = findFieldSegment(stacked.z);
    let f = getFieldGrid(s);
    let l = vec3<i32>(i32(local % 8u), i32((local / 8u) % 8u), i32(local / 64u));
    let c = stacked + l - vec3<i32>(0, 0, f.originZ);
    let res = uParams.uResolution;
    let p = f.min + vec3<f32>(c) * res;
    let inside = all(c >= vec3<i32>(0)) && all(c < f.dim);

    // the brick's blobs: their centres within the largest pad of the brick's points
    let maxPad = bitcast<f32>(fieldSegments[s * 3u + 2u].x);
    let corner = f.min + vec3<f32>(stacked - vec3<i32>(0, 0, f.originZ)) * res;
    let g = getGrid(s);
    let lo = gridCell(g, corner - vec3<f32>(maxPad));
    let hi = gridCell(g, corner + vec3<f32>(7.0 * res + maxPad));
    let alpha = uParams.uAlpha;
    let degree = uParams.uDegree;
    let K = (degree + 1) * (degree + 1);
    var norms: array<f32, MaxLegendre>;
    if (degree >= 0) {
        norms = shNorms(degree);
    }
    var sum = 0.0;
    var best = 0.0;
    var bestBlob = NoCell;
    for (var x = lo.x; x <= hi.x; x++) {
        for (var y = lo.y; y <= hi.y; y++) {
            for (var z = lo.z; z <= hi.z; z++) {
                let cell = cellIndex(g, vec3<i32>(x, y, z));
                for (var q = centreStarts[cell]; q < centreStarts[cell + 1u]; q++) {
                    let k = centreSorted[q];
                    if (!inside || blobGroups[k] == NoCell) {
                        continue;
                    }
                    let o = k * u32(uParams.uBlobVec4s);
                    let centre = blobs[o].xyz;
                    let pad = blobs[o + 4u].xyz;
                    if (any(c < blobBeg(f, centre, pad)) || any(c >= blobEnd(f, centre, pad))) {
                        continue;
                    }
                    let d = p - centre;
                    var qd: f32;
                    if (degree < 0) {
                        // a zero semi-axis (radii and offset 0: one atom, collinear or coplanar ones): no finite
                        // q, as the CPU's, which skips it (not left to a NaN's comparison)
                        if (any(vec3<f32>(blobs[o + 1u].w, blobs[o + 2u].w, blobs[o + 3u].w) <= vec3<f32>(0.0))) {
                            continue;
                        }
                        let l0 = dot(d, blobs[o + 1u].xyz);
                        let l1 = dot(d, blobs[o + 2u].xyz);
                        let l2 = dot(d, blobs[o + 3u].xyz);
                        qd = l0 * l0 + l1 * l1 + l2 * l2;
                    } else {
                        // the radius in the cell's direction from the coefficients, within its fit's clamp
                        let radius = blobs[o].w;
                        let dist = length(d);
                        if (!(radius > 0.0) || dist > 2.0 * radius) {
                            continue;
                        }
                        let dir = select(vec3<f32>(0.0, 0.0, 1.0), d / dist, dist > 1e-12);
                        var terms: array<f32, MaxTerms>;
                        shTerms(degree, dir, &norms, &terms);
                        var r = 0.0;
                        for (var a = 0; a < K; a++) {
                            r += terms[a] * blobs[o + 5u + u32(a / 4)][a % 4];
                        }
                        r = clamp(r, 1e-3, radius);
                        qd = dist * dist / (r * r);
                    }
                    if (qd > 4.0) {
                        continue;
                    }
                    let dens = exp(-alpha * qd);
                    sum += dens;
                    if (dens > best || (dens == best && k < bestBlob)) {
                        best = dens;
                        bestBlob = k;
                    }
                }
            }
        }
    }
    data[out] = bitcast<u32>(sum);
    data[u32(uParams.uCells) + out] = select(0u, blobGroups[bestBlob] + 1u, bestBlob != NoCell);
}
`;

/**
 * Per segment: its record's first words, its first kept slot and its kept and marked bricks (`ses-brick-segments`'),
 * and its blobs' largest pad into its grid's words (the fill's eight storage buffers)
 */
export const blob_field_records_wgsl = /* wgsl */ `
const RecordWords = 12u;

@compute @workgroup_size(WorkgroupSizeX)
fn main(@builtin(global_invocation_id) id: vec3<u32>) {
    let s = id.x;
    if (s >= u32(uParams.uSegmentCount)) {
        return;
    }
    for (var k = 0u; k < 3u; k++) {
        fieldRecords[s * RecordWords + k] = segmentTable[s * RecordWords + k];
    }
    fieldSegments[s * 3u + 2u].x = fieldRecords[s * RecordWords + 9u];
}
`;

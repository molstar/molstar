/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author Alexander Rose <alexander.rose@weirdbyte.de>
 */

import { pack_int_wgsl } from './chunks/common.wgsl.js';

// The exact molecular surface field (`gl/compute/molecular-surface.ts`): the distance to the SAS from its exposed sphere
// patches, arcs and intersection points, the minimum per voxel by atomics on keys that order the values.

/**
 * Keys of the per-voxel minima, compared by `atomicMax` so that a cleared buffer (0) holds none: `sasKey` for signed
 * values (the SAS distance), `distKey` for distances (never negative)
 */
const ses_keys_wgsl = /* wgsl */ `
fn sasKey(f: f32) -> u32 {
    let u = bitcast<u32>(f);
    let ordered = select(u | 0x80000000u, ~u, (u & 0x80000000u) != 0u);
    return ~ordered;
}

fn sasValue(key: u32) -> f32 {
    let ordered = ~key;
    let u = select(~ordered, ordered & 0x7fffffffu, (ordered & 0x80000000u) != 0u);
    return bitcast<f32>(u);
}

fn distKey(d: f32) -> u32 {
    return ~bitcast<u32>(d);
}

fn distValue(key: u32) -> f32 {
    return bitcast<f32>(~key);
}
`;

/** The linear thread index of a dispatch over two dimensions */
const ses_thread_wgsl = /* wgsl */ `
fn threadIndex(id: vec3<u32>, workgroupCount: vec3<u32>) -> u32 {
    return id.x + id.y * workgroupCount.x * WorkgroupSizeX;
}
`;

/**
 * The index of a cell in the grid (x fastest); \`cellSlot\` where it is stored: the grid's index, or with \`dBricks\` its
 * brick's slot times 8³ plus its index in the brick, -1 where the brick is not kept
 */
const ses_cell_wgsl = /* wgsl */ `
fn cellIndex(c: vec3<i32>) -> u32 {
    let dim = uParams.uGridDim;
    return u32(c.x + c.y * dim.x + c.z * dim.x * dim.y);
}

fn cellSlot(c: vec3<i32>) -> i32 {
    #if defined(dBricks)
        let b = c / 8;
        let dim = uParams.uBrickDim;
        let t = brickMeta[2u + u32(b.x + b.y * dim.x + b.z * dim.x * dim.y)];
        if (t == 0u) {
            return -1;
        }
        let l = c - b * 8;
        return i32((t - 1u) * 512u + u32(l.x + l.y * 8 + l.z * 64));
    #else
        return i32(cellIndex(c));
    #endif
}
`;

const ses_column_wgsl = /* wgsl */ `
fn cellPosition(c: vec3<i32>) -> vec3<f32> {
    return uParams.uGridMin + vec3<f32>(c) * uParams.uResolution;
}

/**
 * The column \`col\` (of \`uFootprint\` × \`uFootprint\`) of the box \`[lo, hi]\` (Å), and the z range of its cells within the ball
 * of \`radius\` about \`center\`; \`valid\` false where the column is outside the box, the grid or the ball
 */
struct Column {
    valid: bool,
    x: i32,
    y: i32,
    zMin: i32,
    zMax: i32,
};

fn getColumn(col: u32, lo: vec3<f32>, hi: vec3<f32>, center: vec3<f32>, radius: f32) -> Column {
    var c: Column;
    c.valid = false;
    let h = uParams.uResolution;
    let dim = uParams.uGridDim;
    let lowest = vec2<i32>(floor((lo.xy - uParams.uGridMin.xy) / h));
    let highest = vec2<i32>(ceil((hi.xy - uParams.uGridMin.xy) / h));
    let footprint = u32(uParams.uFootprint);
    let xy = lowest + vec2<i32>(i32(col % footprint), i32(col / footprint));
    if (any(xy > highest) || any(xy < vec2<i32>(0)) || any(xy >= dim.xy)) {
        return c;
    }
    let p = uParams.uGridMin.xy + vec2<f32>(xy) * h - center.xy;
    let zz = radius * radius - dot(p, p);
    if (zz < 0.0) {
        return c;
    }
    let dz = sqrt(zz);
    c.x = xy.x;
    c.y = xy.y;
    c.zMin = max(i32(floor((center.z - dz - uParams.uGridMin.z) / h)), max(i32(floor((lo.z - uParams.uGridMin.z) / h)), 0));
    c.zMax = min(i32(ceil((center.z + dz - uParams.uGridMin.z) / h)), min(i32(ceil((hi.z - uParams.uGridMin.z) / h)), dim.z - 1));
    c.valid = c.zMin <= c.zMax;
    return c;
}
`;

/**
 * Owners (the groups of the vertices) matter at the ends of crossed edges only, within a cell of the level: the
 * distance \`d\` of a cell within \`h\` of \`r_p\` (the owner passes skip the rest of the tube)
 */
const ses_owner_wgsl = /* wgsl */ `
fn ownerMatters(d: f32) -> bool {
    return abs(d - uParams.uProbeRadius) <= 1.01 * uParams.uResolution;
}
`;

/** Is \`q\` inside the SAS sphere of a neighbour of atom \`a\`? */
const ses_obscured_wgsl = /* wgsl */ `
fn insideNeighbour(e: u32, q: vec3<f32>) -> bool {
    let k = atoms[nbIndices[e]];
    let d = q - k.xyz;
    return dot(d, d) < k.w * k.w;
}

/**
 * \`last\`: the slot of the neighbour that obscured the last point tested (a column's next cell is mostly obscured by
 * the same one: tested first, as the CPU field's \`lastClip\`)
 */
fn obscured(a: u32, q: vec3<f32>, last: ptr<function, u32>) -> bool {
    let firstSlot = nbOffsets[a];
    let endSlot = nbOffsets[a + 1u];
    if (*last >= firstSlot && *last < endSlot && insideNeighbour(*last, q)) {
        return true;
    }
    for (var e = firstSlot; e < endSlot; e++) {
        if (insideNeighbour(e, q)) {
            *last = e;
            return true;
        }
    }
    return false;
}
`;

/**
 * The arcs or points the circles found (\`counts\` slot \`uCountSlot\`: the circles' counters), at most the capacity
 * (\`uCount\`): their kernels are dispatched indirectly from the same count (\`ses-candidate-args\`), not read back
 */
const ses_candidates_wgsl = /* wgsl */ `
fn candidateCount() -> u32 {
    return min(counts[u32(uParams.uCountSlot)], u32(uParams.uCount));
}
`;

/** The circle of the SAS spheres of atoms \`a\` and \`b\`, its frame chosen as the CPU field chooses it */
const ses_circle_wgsl = /* wgsl */ `
struct Circle {
    valid: bool,
    m: vec3<f32>,
    u: vec3<f32>,
    e1: vec3<f32>,
    e2: vec3<f32>,
    rc: f32,
};

fn getCircle(a: vec4<f32>, b: vec4<f32>) -> Circle {
    var c: Circle;
    c.valid = false;
    let ab = b.xyz - a.xyz;
    let dSq = dot(ab, ab);
    let d = sqrt(dSq);
    if (d == 0.0) {
        return c;
    }
    let dmp = (a.w * a.w + dSq - b.w * b.w) / (2.0 * d);
    let rcSq = a.w * a.w - dmp * dmp;
    if (!(rcSq > 0.0)) {
        return c;
    }
    c.rc = sqrt(rcSq);
    c.u = ab / d;
    c.m = a.xyz + c.u * dmp;
    let au = abs(c.u);
    var e1: vec3<f32>;
    if (au.x <= au.y && au.x <= au.z) {
        e1 = vec3<f32>(0.0, c.u.z, -c.u.y);
    } else if (au.y <= au.z) {
        e1 = vec3<f32>(-c.u.z, 0.0, c.u.x);
    } else {
        e1 = vec3<f32>(c.u.y, -c.u.x, 0.0);
    }
    c.e1 = normalize(e1);
    c.e2 = cross(c.u, c.e1);
    c.valid = true;
    return c;
}
`;

/** The coarse cell of a point (cells of `uCellSize`, at least twice the largest SAS radius) */
const ses_cells_wgsl = /* wgsl */ `
fn coarseCell(p: vec3<f32>) -> vec3<i32> {
    let c = vec3<i32>(floor((p - uParams.uCellMin) / uParams.uCellSize));
    return clamp(c, vec3<i32>(0), uParams.uCellDim - vec3<i32>(1));
}

fn coarseIndex(c: vec3<i32>) -> u32 {
    let dim = uParams.uCellDim;
    return u32(c.x + c.y * dim.x + c.z * dim.x * dim.y);
}

/** SAS spheres that intersect, but not twins (the same centre and radius, \`isTwin\` in the CPU field) */
fn isNeighbour(a: vec4<f32>, b: vec4<f32>) -> bool {
    let d = b - a;
    let dSq = dot(d.xyz, d.xyz);
    let reach = a.w + b.w;
    return dSq < reach * reach && !(dSq < 1e-8 && abs(d.w) < 1e-4);
}
`;

/** Per atom: its coarse cell and its rank there (a counting sort of the atoms by cell) */
export const ses_bin_wgsl = /* wgsl */ `
${ses_thread_wgsl}
${ses_cells_wgsl}

@compute @workgroup_size(WorkgroupSizeX, WorkgroupSizeY, WorkgroupSizeZ)
fn main(@builtin(global_invocation_id) id: vec3<u32>, @builtin(num_workgroups) workgroupCount: vec3<u32>) {
    let i = threadIndex(id, workgroupCount);
    if (i >= u32(uParams.uCount)) {
        return;
    }
    let cell = coarseIndex(coarseCell(atoms[i].xyz));
    atomCell[i] = cell;
    atomRank[i] = atomicAdd(&cellCounts[cell], 1u);
}
`;

/** Per atom: its place in the atoms ordered by cell */
export const ses_scatter_wgsl = /* wgsl */ `
${ses_thread_wgsl}

@compute @workgroup_size(WorkgroupSizeX, WorkgroupSizeY, WorkgroupSizeZ)
fn main(@builtin(global_invocation_id) id: vec3<u32>, @builtin(num_workgroups) workgroupCount: vec3<u32>) {
    let i = threadIndex(id, workgroupCount);
    if (i >= u32(uParams.uCount)) {
        return;
    }
    sorted[cellStarts[atomCell[i]] + atomRank[i]] = i;
}
`;

/**
 * Per atom: its neighbours from the 27 cells around it; `fill` false: their count, and the most (`counters[3]`); true:
 * the atoms, from `nbOffsets`, within `uCapacity` entries (two kernels: one would bind more storage buffers than a
 * stage holds under the core limits)
 */
function sesNeighboursWgsl(fill: boolean) {
  const start = fill ? 'nbOffsets[i]' : '0u';
  const write = fill ? 'if (e < u32(uParams.uCapacity)) { nbIndices[e] = j; nbAtom[e] = i; }' : '';
  const end = fill ? '' : 'nbCount[i] = e; atomicMax(&counters[3], e);';
  return /* wgsl */ `
${ses_thread_wgsl}
${ses_cells_wgsl}

@compute @workgroup_size(WorkgroupSizeX, WorkgroupSizeY, WorkgroupSizeZ)
fn main(@builtin(global_invocation_id) id: vec3<u32>, @builtin(num_workgroups) workgroupCount: vec3<u32>) {
    let i = threadIndex(id, workgroupCount);
    if (i >= u32(uParams.uCount)) {
        return;
    }
    let atom = atoms[i];
    let c = coarseCell(atom.xyz);
    let lo = max(c - vec3<i32>(1), vec3<i32>(0));
    let hi = min(c + vec3<i32>(1), uParams.uCellDim - vec3<i32>(1));
    var e = ${start};
    for (var z = lo.z; z <= hi.z; z++) {
        for (var y = lo.y; y <= hi.y; y++) {
            for (var x = lo.x; x <= hi.x; x++) {
                let cell = coarseIndex(vec3<i32>(x, y, z));
                let cellFirst = cellStarts[cell];
                let stop = cellFirst + cellCounts[cell];
                for (var s = cellFirst; s < stop; s++) {
                    let j = sorted[s];
                    if (j == i || !isNeighbour(atom, atoms[j])) {
                        continue;
                    }
                    ${write}
                    e++;
                }
            }
        }
    }
    ${end}
}
`;
}

export const ses_neighbour_count_wgsl = sesNeighboursWgsl(false);
export const ses_neighbour_fill_wgsl = sesNeighboursWgsl(true);

/**
 * Per atom and column of its box: the SAS distance of the cells within the band (\`sas\`), and inside its SAS sphere the
 * distance to it where the projection onto it is exposed (\`dist\`). \`uPass\` 1: the owner of the cells whose SAS distance
 * is the atom's; 2: of those whose distance is the atom's face
 */
export const ses_atoms_wgsl = /* wgsl */ `
${ses_thread_wgsl}
${ses_keys_wgsl}
${ses_cell_wgsl}
${ses_column_wgsl}
${ses_owner_wgsl}
${ses_obscured_wgsl}

@compute @workgroup_size(WorkgroupSizeX, WorkgroupSizeY, WorkgroupSizeZ)
fn main(@builtin(global_invocation_id) id: vec3<u32>, @builtin(num_workgroups) workgroupCount: vec3<u32>) {
    let index = threadIndex(id, workgroupCount);
    let footprint = u32(uParams.uFootprint);
    let columns = footprint * footprint;
    if (index >= u32(uParams.uCount) * columns) {
        return;
    }
    let a = index / columns;
    let atom = atoms[a];
    let R = atom.w;
    let reach = R + uParams.uBand;
    let col = getColumn(index % columns, atom.xyz - vec3<f32>(reach), atom.xyz + vec3<f32>(reach), atom.xyz, reach);
    if (!col.valid) {
        return;
    }
    let mode = uParams.uPass;
    // a circle and no exposed arc: buried, all its sphere obscured (no face; the flags are the circles', with bricks
    // computed before this pass, else none yet: 0)
    let buried = atomFlags[a] == 1u;
    var lastObscuring = 0xffffffffu;
    for (var z = col.zMin; z <= col.zMax; z++) {
        let cell = vec3<i32>(col.x, col.y, z);
        let slot = cellSlot(cell);
        if (slot < 0) {
            continue;
        }
        let idx = u32(slot);
        let v = cellPosition(cell) - atom.xyz;
        let d = length(v);
        let s = d - R;
        if (s >= uParams.uBand) {
            continue;
        }
        if (mode == 0) {
            atomicMax(&sas[idx], sasKey(s));
        } else if (mode == 1) {
            if (sasKey(s) == atomicLoad(&sas[idx])) {
                owner[idx] = a + 1u;
            }
            continue;
        }
        // deeper than the tube the face is not the field's least where it matters (\`calcMolecularSurface\`)
        if (buried || d >= R || d <= 0.0 || R - d > uParams.uTube || (mode == 2 && !ownerMatters(R - d))) {
            continue;
        }
        let key = distKey(R - d);
        let current = atomicLoad(&dist[idx]);
        if (mode == 0) {
            // tested only where it would lower the distance (the outcome is the same)
            if (key > current && !obscured(a, atom.xyz + v * (R / d), &lastObscuring)) {
                atomicMax(&dist[idx], key);
            }
        } else if (key == current && !obscured(a, atom.xyz + v * (R / d), &lastObscuring)) {
            owner[idx] = a + 1u;
        }
    }
}
`;

/**
 * Per neighbour pair \`a < b\` (a thread per atom and neighbour slot): the angular intervals the other neighbours of \`a\`
 * cover on the pair's circle, the gaps between them its exposed arcs and their ends its exposed SAS intersection points
 * (each from the circle of its two lowest atoms). Arcs: \`[a, b, flags, 0]\`, \`[start, end]\` directions in the circle's
 * frame (flags: 1 full, 2 at most half a turn); points: \`[a, b, k, 0]\`, \`[position, 0]\`. \`counters\`: arcs, points,
 * 1 where a circle had more gaps than its segments hold (\`SegmentCapacity\`), the most neighbours of an atom
 * (\`ses-neighbour-count\`), the most a circle met. \`atomFlags\`: 1 an atom with a circle, 2 with an exposed arc
 * (one with a circle and none exposed is buried: no face)
 */
export const ses_circles_wgsl = /* wgsl */ `
${ses_thread_wgsl}
${ses_circle_wgsl}

/**
 * The pseudo-angle length of the interval from \`ps\` to \`pe\` of half-width \`α\`: ends that rounded past each other
 * (f32) undone by \`cos α\`, a narrow one (less than a quarter turn each side) a sliver of no length, a wide one (more
 * than a third of a turn each side) all round; \`molecular-surface.ts\`'s \`intervalLength\` on the CPU
 */
fn intervalLength(ps: f32, pe: f32, cosA: f32) -> f32 {
    var len = pe - ps;
    if (len < 0.0) {
        len += 4.0;
    }
    if (cosA > 0.0 && len > 2.0) {
        return 0.0;
    }
    if (cosA < -0.5 && len < 2.0) {
        return 4.0;
    }
    return len;
}

/** a monotone stand-in for the angle of a unit vector, in [0, 4) */
fn pseudoAngle(v: vec2<f32>) -> f32 {
    if (v.y >= 0.0) {
        return select(1.0 - v.x / (v.y - v.x), v.y / (v.x + v.y), v.x >= 0.0);
    }
    return select(3.0 + v.x / (v.x - v.y), 2.0 - v.y / (-v.x - v.y), v.x < 0.0);
}

/** The ends of the interval atom \`k\` covers on circle \`c\`, as unit vectors in its frame, and the cosine of its half-width */
struct IntervalEnds {
    s: vec2<f32>,
    e: vec2<f32>,
    cosA: f32,
};

fn intervalEnds(c: Circle, k: vec4<f32>) -> IntervalEnds {
    let w = k.xyz - c.m;
    let h = dot(w, c.u);
    let f = vec2<f32>(dot(w, c.e1), dot(w, c.e2));
    let rhoSq = dot(f, f);
    let rho = sqrt(rhoSq);
    // |p(θ) − c_k|² = rc² + |w|² − 2 rc ρ cos(θ − φ) < R_k²  ⇔  cos(θ − φ) > cosA
    let cosA = clamp((c.rc * c.rc + h * h + rhoSq - k.w * k.w) / (2.0 * c.rc * rho), -1.0, 1.0);
    let sinA = sqrt(1.0 - cosA * cosA);
    let fd = f / rho;
    var r: IntervalEnds;
    r.s = vec2<f32>(fd.x * cosA + fd.y * sinA, fd.y * cosA - fd.x * sinA);
    r.e = vec2<f32>(fd.x * cosA - fd.y * sinA, fd.y * cosA + fd.x * sinA);
    r.cosA = cosA;
    return r;
}

/**
 * The union of the intervals a circle's neighbours cover, as segments sorted by start (pseudo-angles in [0, 4]) with
 * the entries (\`nbIndices\` slots) whose interval starts and ends each: an exposed arc runs from a segment's end to the
 * next one's start. An interval past 4 is cut there, its rest from 0 (the cut ends have no entry, \`NoEntry\`: they
 * meet, never bound a gap). Each new interval is folded in at once (\`fold\`: inserted, overlaps merged), so the union
 * stays short and a covered circle is found as soon as it is (7qpd at 5 Å: the circle pass 22 ms; folding every 2, 4,
 * 8 or 16 intervals 28, 38, 57, 101 ms). The segments hold far fewer than a circle's neighbours (its gaps), so no
 * limit on those, and less private memory than the arrays of all of them were
 */
const SegmentCapacity = 32u;
const NoEntry = 0xffffffffu;
var<private> segStart: array<f32, SegmentCapacity>;
var<private> segEnd: array<f32, SegmentCapacity>;
var<private> segStartEntry: array<u32, SegmentCapacity>;
var<private> segEndEntry: array<u32, SegmentCapacity>;
var<private> segments: u32;

fn pushSegment(s: f32, e: f32, se: u32, ee: u32) {
    segStart[segments] = s;
    segEnd[segments] = e;
    segStartEntry[segments] = se;
    segEndEntry[segments] = ee;
    segments++;
}

/** the interval from \`s\` to \`e\` (unwrapped, \`e\` up to \`s + 4\`) of entry \`entry\`, cut at 4 */
fn addInterval(s: f32, e: f32, entry: u32) {
    if (e > 4.0) {
        pushSegment(s, 4.0, entry, NoEntry);
        pushSegment(0.0, e - 4.0, NoEntry, entry);
    } else {
        pushSegment(s, e, entry, entry);
    }
}

/**
 * The segments sorted by start (an insertion sort: all but the one or two appended are sorted) and overlapping or
 * touching ones merged, the end kept the farther one's (the first of equal ends, as the sorted sweep did)
 */
fn fold() {
    for (var i = 1u; i < segments; i++) {
        let s = segStart[i];
        let e = segEnd[i];
        let se = segStartEntry[i];
        let ee = segEndEntry[i];
        var j = i;
        while (j > 0u && segStart[j - 1u] > s) {
            segStart[j] = segStart[j - 1u];
            segEnd[j] = segEnd[j - 1u];
            segStartEntry[j] = segStartEntry[j - 1u];
            segEndEntry[j] = segEndEntry[j - 1u];
            j--;
        }
        segStart[j] = s;
        segEnd[j] = e;
        segStartEntry[j] = se;
        segEndEntry[j] = ee;
    }
    var w = 0u;
    for (var r = 0u; r < segments; r++) {
        if (w > 0u && segStart[r] <= segEnd[w - 1u]) {
            if (segEnd[r] > segEnd[w - 1u]) {
                segEnd[w - 1u] = segEnd[r];
                segEndEntry[w - 1u] = segEndEntry[r];
            }
        } else {
            segStart[w] = segStart[r];
            segEnd[w] = segEnd[r];
            segStartEntry[w] = segStartEntry[r];
            segEndEntry[w] = segEndEntry[r];
            w++;
        }
    }
    segments = w;
}

/** folded segments that cover the circle all round (one from 0 to 4) */
fn coversAll() -> bool {
    return segments == 1u && segStart[0] <= 0.0 && segEnd[0] >= 4.0;
}

fn emitArc(a: u32, b: u32, flags: u32, s: vec2<f32>, e: vec2<f32>) {
    atomicOr(&atomFlags[a], 2u);
    atomicOr(&atomFlags[b], 2u);
    let i = atomicAdd(&counters[0], 1u);
    if (i >= u32(uParams.uArcCapacity)) {
        return;
    }
    arcs[2u * i] = vec4<u32>(a, b, flags, 0u);
    arcs[2u * i + 1u] = vec4<u32>(bitcast<u32>(s.x), bitcast<u32>(s.y), bitcast<u32>(e.x), bitcast<u32>(e.y));
}

fn emitPoint(a: u32, b: u32, k: u32, p: vec3<f32>) {
    let i = atomicAdd(&counters[1], 1u);
    if (i >= u32(uParams.uPointCapacity)) {
        return;
    }
    points[2u * i] = vec4<u32>(a, b, k, 0u);
    points[2u * i + 1u] = vec4<u32>(bitcast<u32>(p.x), bitcast<u32>(p.y), bitcast<u32>(p.z), 0u);
}

@compute @workgroup_size(WorkgroupSizeX, WorkgroupSizeY, WorkgroupSizeZ)
fn main(@builtin(global_invocation_id) id: vec3<u32>, @builtin(num_workgroups) workgroupCount: vec3<u32>) {
    let slot = threadIndex(id, workgroupCount);
    // the entries written (beyond the capacity the circles run again, \`nbOffsets[uCount]\` the total)
    if (slot >= min(nbOffsets[u32(uParams.uCount)], u32(uParams.uCapacity))) {
        return;
    }
    let a = nbAtom[slot];
    let firstSlot = nbOffsets[a];
    let endSlot = nbOffsets[a + 1u];
    let b = nbIndices[slot];
    if (b <= a) {
        return;
    }
    let atomA = atoms[a];
    let c = getCircle(atomA, atoms[b]);
    if (!c.valid) {
        return;
    }
    atomicOr(&atomFlags[a], 1u);
    atomicOr(&atomFlags[b], 1u);

    // the neighbours of a (but b and its twins) that meet the circle, their intervals folded into the union of the
    // covered ones as they come (\`addInterval\`, \`fold\`); one containing the circle buries it, and so does the union
    // once it covers the circle all round: the rest of the neighbourhood is not visited
    segments = 0u;
    var hits = 0u;
    let atomB = atoms[b];
    for (var e = firstSlot; e < endSlot; e++) {
        let k = nbIndices[e];
        if (k == b) {
            continue;
        }
        let atomK = atoms[k];
        // a twin of b holds the whole circle on its sphere (\`isTwin\` in the CPU field)
        let tw = atomK - atomB;
        if (dot(tw.xyz, tw.xyz) < 1e-8 && abs(tw.w) < 1e-4) {
            continue;
        }
        let w = atomK.xyz - c.m;
        let wSq = dot(w, w);
        let reach = c.rc + atomK.w;
        if (wSq >= reach * reach) {
            continue;
        }
        let h = dot(w, c.u);
        let hSq = h * h;
        let rkSq = atomK.w * atomK.w;
        if (hSq >= rkSq) {
            continue;
        }
        let rho = sqrt(max(wSq - hSq, 0.0));
        let far = rho + c.rc;
        if (hSq + far * far < rkSq) {
            atomicMax(&counters[4], hits + 1u);
            return;
        }
        let near = rho - c.rc;
        if (hSq + near * near >= rkSq) {
            continue;
        }
        hits++;
        // its start and length as pseudo-angles: a sliver whose ends round onto each other covers nothing
        let ends = intervalEnds(c, atomK);
        let ps = pseudoAngle(ends.s);
        let len = intervalLength(ps, pseudoAngle(ends.e), ends.cosA);
        if (len <= 0.0) {
            continue;
        }
        if (segments + 2u > SegmentCapacity) {
            // more gaps on one circle than the segments hold
            atomicMax(&counters[2], 1u);
            return;
        }
        addInterval(ps, ps + len, e);
        fold();
        if (coversAll()) {
            atomicMax(&counters[4], hits);
            return;
        }
    }
    atomicMax(&counters[4], hits);
    if (segments == 0u) {
        emitArc(a, b, 1u, vec2<f32>(1.0, 0.0), vec2<f32>(1.0, 0.0));
        return;
    }
    if (coversAll()) {
        return;
    }
    // the gaps between the segments, the last wrapping to the first: an exposed arc from a segment's end to the next
    // one's start, and the exposed SAS intersection points at its ends (each from the circle of its two lowest atoms)
    let last = segments - 1u;
    for (var n = 0u; n < segments; n++) {
        let next = select(n + 1u, 0u, n == last);
        let g0 = segEnd[n];
        let g1 = select(segStart[next], segStart[next] + 4.0, n == last);
        // the wrap joined where the last segment reaches 4 and the first starts at 0 (an interval cut there)
        if (g1 <= g0) {
            continue;
        }
        let e0 = segEndEntry[n];
        let e1 = segStartEntry[next];
        let s0 = intervalEnds(c, atoms[nbIndices[e0]]).e;
        let s1 = intervalEnds(c, atoms[nbIndices[e1]]).s;
        // at most half a turn: the pseudo-angles of opposite directions differ by 2
        let flags = select(0u, 2u, g1 - g0 <= 2.0);
        emitArc(a, b, flags, s0, s1);
        let k0 = nbIndices[e0];
        if (k0 > b) {
            emitPoint(a, b, k0, c.m + c.rc * (s0.x * c.e1 + s0.y * c.e2));
        }
        let k1 = nbIndices[e1];
        if (k1 > b) {
            emitPoint(a, b, k1, c.m + c.rc * (s1.x * c.e1 + s1.y * c.e2));
        }
    }
}
`;

/**
 * Per arc and column of its circle's box: inside the SAS, the distance to the circle where its nearest point is on the
 * arc. \`uPass\` 2: the owner of the cells whose distance is the arc's (the atom on the cell's side of the circle's plane)
 */
export const ses_arcs_wgsl = /* wgsl */ `
${ses_candidates_wgsl}
${ses_thread_wgsl}
${ses_keys_wgsl}
${ses_cell_wgsl}
${ses_column_wgsl}
${ses_owner_wgsl}
${ses_circle_wgsl}

@compute @workgroup_size(WorkgroupSizeX, WorkgroupSizeY, WorkgroupSizeZ)
fn main(@builtin(global_invocation_id) id: vec3<u32>, @builtin(num_workgroups) workgroupCount: vec3<u32>) {
    let index = threadIndex(id, workgroupCount);
    let footprint = u32(uParams.uFootprint);
    let columns = footprint * footprint;
    if (index >= candidateCount() * columns) {
        return;
    }
    let i = index / columns;
    let head = arcs[2u * i];
    let dirs = arcs[2u * i + 1u];
    let a = head.x;
    let b = head.y;
    let full = (head.z & 1u) != 0u;
    let small = (head.z & 2u) != 0u;
    let s0 = vec2<f32>(bitcast<f32>(dirs.x), bitcast<f32>(dirs.y));
    let s1 = vec2<f32>(bitcast<f32>(dirs.z), bitcast<f32>(dirs.w));
    let c = getCircle(atoms[a], atoms[b]);
    if (!c.valid) {
        return;
    }
    let tube = uParams.uTube;
    // the box of the whole circle and the tube, the rows cut to the ball |w| < rc + tube
    let ext = c.rc * sqrt(max(vec3<f32>(1.0) - c.u * c.u, vec3<f32>(0.0))) + vec3<f32>(tube);
    let col = getColumn(index % columns, c.m - ext, c.m + ext, c.m, c.rc + tube);
    if (!col.valid) {
        return;
    }
    // the column cut to the slab |h| < tube and the cylinder ρ ≤ rc: an arc is a cell's nearest point only within rc
    // of the axis (Quan & Stamm thm 4.2), as \`calcMolecularSurface\` cuts its rows;
    // ρ² = (1 − uz²) wz² − 2 hxy uz wz + (wx² + wy² − hxy²)
    let res = uParams.uResolution;
    let wxy = uParams.uGridMin.xy + vec2<f32>(f32(col.x), f32(col.y)) * res - c.m.xy;
    let hxy = dot(wxy, c.u.xy);
    var zLo = -1e30;
    var zHi = 1e30;
    if (abs(c.u.z) > 1e-6) {
        let za = (-tube - hxy) / c.u.z;
        let zb = (tube - hxy) / c.u.z;
        zLo = min(za, zb);
        zHi = max(za, zb);
    } else if (abs(hxy) >= tube) {
        return;
    }
    let qa = 1.0 - c.u.z * c.u.z;
    let qb = -2.0 * hxy * c.u.z;
    let qc = dot(wxy, wxy) - hxy * hxy - c.rc * c.rc;
    if (qa > 1e-6) {
        let disc = qb * qb - 4.0 * qa * qc;
        if (disc < 0.0) {
            return;
        }
        let sq = sqrt(disc);
        zLo = max(zLo, (-qb - sq) / (2.0 * qa));
        zHi = min(zHi, (-qb + sq) / (2.0 * qa));
    } else if (qc > 0.0) {
        return;
    }
    if (zLo >= zHi) {
        return;
    }
    let zFrom = max(col.zMin, i32(floor((c.m.z + zLo - uParams.uGridMin.z) / res)));
    let zTo = min(col.zMax, i32(ceil((c.m.z + zHi - uParams.uGridMin.z) / res)));
    let mode = uParams.uPass;
    for (var z = zFrom; z <= zTo; z++) {
        let cell = vec3<i32>(col.x, col.y, z);
        let slot = cellSlot(cell);
        if (slot < 0) {
            continue;
        }
        let idx = u32(slot);
        let sasK = atomicLoad(&sas[idx]);
        if (sasK == 0u || sasValue(sasK) >= 0.0) {
            continue;
        }
        let w = cellPosition(cell) - c.m;
        let h = dot(w, c.u);
        if (abs(h) >= tube) {
            continue;
        }
        let f = vec2<f32>(dot(w, c.e1), dot(w, c.e2));
        if (!full) {
            // the nearest circle point is in the direction f: is it on the arc?
            let c0 = s0.x * f.y - s0.y * f.x;
            let c1 = f.x * s1.y - f.y * s1.x;
            if (select(c0 < 0.0 && c1 < 0.0, c0 < 0.0 || c1 < 0.0, small)) {
                continue;
            }
        }
        let dr = length(f) - c.rc;
        let distance = sqrt(h * h + dr * dr);
        if (mode == 2 && !ownerMatters(distance)) {
            continue;
        }
        let key = distKey(distance);
        let current = atomicLoad(&dist[idx]);
        if (mode == 0) {
            if (key > current) {
                atomicMax(&dist[idx], key);
            }
        } else if (key == current) {
            owner[idx] = select(a, b, h > 0.0) + 1u;
        }
    }
}
`;

/**
 * Per exposed SAS intersection point and column of its ball: inside the SAS, the distance to the point. \`uPass\` 2: the
 * owner of the cells whose distance is the point's (the atom the cell's direction from the point is closest to)
 */
export const ses_points_wgsl = /* wgsl */ `
${ses_candidates_wgsl}
${ses_thread_wgsl}
${ses_keys_wgsl}
${ses_cell_wgsl}
${ses_column_wgsl}
${ses_owner_wgsl}

@compute @workgroup_size(WorkgroupSizeX, WorkgroupSizeY, WorkgroupSizeZ)
fn main(@builtin(global_invocation_id) id: vec3<u32>, @builtin(num_workgroups) workgroupCount: vec3<u32>) {
    let index = threadIndex(id, workgroupCount);
    let footprint = u32(uParams.uFootprint);
    let columns = footprint * footprint;
    if (index >= candidateCount() * columns) {
        return;
    }
    let i = index / columns;
    let head = points[2u * i];
    let pos = points[2u * i + 1u];
    let p = vec3<f32>(bitcast<f32>(pos.x), bitcast<f32>(pos.y), bitcast<f32>(pos.z));
    let tube = uParams.uTube;
    let col = getColumn(index % columns, p - vec3<f32>(tube), p + vec3<f32>(tube), p, tube);
    if (!col.valid) {
        return;
    }
    let mode = uParams.uPass;
    for (var z = col.zMin; z <= col.zMax; z++) {
        let cell = vec3<i32>(col.x, col.y, z);
        let slot = cellSlot(cell);
        if (slot < 0) {
            continue;
        }
        let idx = u32(slot);
        let sasK = atomicLoad(&sas[idx]);
        if (sasK == 0u || sasValue(sasK) >= 0.0) {
            continue;
        }
        let v = cellPosition(cell) - p;
        let distance = length(v);
        if (mode == 2 && !ownerMatters(distance)) {
            continue;
        }
        let key = distKey(distance);
        let current = atomicLoad(&dist[idx]);
        if (mode == 0) {
            if (key > current) {
                atomicMax(&dist[idx], key);
            }
        } else if (key == current) {
            let atomA = atoms[head.x];
            let atomB = atoms[head.y];
            let atomK = atoms[head.z];
            let da = dot(v, atomA.xyz - p) / atomA.w;
            let db = dot(v, atomB.xyz - p) / atomB.w;
            let dk = dot(v, atomK.xyz - p) / atomK.w;
            var o = head.z;
            if (da >= db && da >= dk) {
                o = head.x;
            } else if (db >= dk) {
                o = head.y;
            }
            owner[idx] = o + 1u;
        }
    }
}
`;

/**
 * Per cell: the field \`d − r_p\` in alpha (\`d\` the signed distance to the SAS, positive inside: the surface at 0, the
 * excluded region positive), clamped to \`uClamp\`, and the owner's group packed in rgb
 */
export const ses_write_wgsl = /* wgsl */ `
${pack_int_wgsl}
${ses_keys_wgsl}
${ses_cell_wgsl}

@compute @workgroup_size(WorkgroupSizeX, WorkgroupSizeY, WorkgroupSizeZ)
fn main(@builtin(global_invocation_id) id: vec3<u32>) {
    let dim = vec3<u32>(uParams.uGridDim);
    if (any(id >= dim)) {
        return;
    }
    let idx = cellIndex(vec3<i32>(id));
    let limit = uParams.uClamp;
    let sasK = sas[idx];
    var value = -limit;
    if (sasK != 0u) {
        let s = sasValue(sasK);
        if (s < 0.0) {
            let distK = dist[idx];
            value = select(limit, distValue(distK) - uParams.uProbeRadius, distK != 0u);
        } else {
            value = -s - uParams.uProbeRadius;
        }
    }
    let o = owner[idx];
    var group = vec3<f32>(0.0);
    if (o > 0u) {
        group = packIntToRGB(groups[o - 1u]);
    }
    textureStore(outField, id, vec4<f32>(group, clamp(value, -limit, limit)));
}
`;

/**
 * The bricks of the band (`gl/compute/molecular-surface.ts`): boxes of 4³ cells tested, two a side in a brick of 8³.
 * A box is kept when a candidate's distance at its centre, ± its half diagonal (`uBoxRadius`; the distance is
 * 1-Lipschitz), meets the window `uWindow` (`[r_p − 2h, r_p + 2h]`: all the marching cubes read), within the region the
 * candidate can be nearest in (Quan & Stamm)
 */
const ses_marks_wgsl = /* wgsl */ `
fn boxCenter(b: vec3<i32>) -> vec3<f32> {
    return uParams.uGridMin + (vec3<f32>(b * 4) + vec3<f32>(1.5)) * uParams.uResolution;
}

fn inWindow(d: f32) -> bool {
    let r = uParams.uBoxRadius;
    return d + r >= uParams.uWindow.x && d - r <= uParams.uWindow.y;
}

fn markBrick(b: vec3<i32>) {
    let c = b / 2;
    let dim = uParams.uBrickDim;
    // every writer stores 1: no atomics needed
    brickFlags[u32(c.x + c.y * dim.x + c.z * dim.x * dim.y)] = 1u;
}

struct BoxColumn {
    valid: bool,
    x: i32,
    y: i32,
    zMin: i32,
    zMax: i32,
};

/** The column \`col\` (of \`uFootprint\` × \`uFootprint\`) of the boxes holding cells of \`[lo, hi]\` (Å) */
fn getBoxColumn(col: u32, lo: vec3<f32>, hi: vec3<f32>) -> BoxColumn {
    var c: BoxColumn;
    c.valid = false;
    let size = 4.0 * uParams.uResolution;
    let lowest = vec3<i32>(floor((lo - uParams.uGridMin) / size));
    let highest = vec3<i32>(floor((hi - uParams.uGridMin) / size));
    let footprint = u32(uParams.uFootprint);
    let xy = lowest.xy + vec2<i32>(i32(col % footprint), i32(col / footprint));
    let dim = uParams.uBoxDim;
    if (any(xy > highest.xy) || any(xy < vec2<i32>(0)) || any(xy >= dim.xy)) {
        return c;
    }
    c.x = xy.x;
    c.y = xy.y;
    c.zMin = max(lowest.z, 0);
    c.zMax = min(highest.z, dim.z - 1);
    c.valid = c.zMin <= c.zMax;
    return c;
}
`;

/**
 * Per atom with a face (no circle, or an exposed arc) and column of its box: `R − |x − c|` over its sphere, and beyond
 * it where the window holds negative values (`2h > r_p`: outside the SAS, the atom pass's signed distance)
 */
export const ses_mark_atoms_wgsl = /* wgsl */ `
${ses_thread_wgsl}
${ses_marks_wgsl}

@compute @workgroup_size(WorkgroupSizeX, WorkgroupSizeY, WorkgroupSizeZ)
fn main(@builtin(global_invocation_id) id: vec3<u32>, @builtin(num_workgroups) workgroupCount: vec3<u32>) {
    let index = threadIndex(id, workgroupCount);
    let footprint = u32(uParams.uFootprint);
    let columns = footprint * footprint;
    if (index >= u32(uParams.uCount) * columns) {
        return;
    }
    let a = index / columns;
    if (atomFlags[a] == 1u) {
        return;
    }
    let atom = atoms[a];
    let ext = vec3<f32>(atom.w - uParams.uWindow.x);
    let col = getBoxColumn(index % columns, atom.xyz - ext, atom.xyz + ext);
    if (!col.valid) {
        return;
    }
    for (var z = col.zMin; z <= col.zMax; z++) {
        let b = vec3<i32>(col.x, col.y, z);
        if (inWindow(atom.w - length(boxCenter(b) - atom.xyz))) {
            markBrick(b);
        }
    }
}
`;

/**
 * Per exposed arc and column of its box: the distance to the arc (beyond its span, to the nearer end) within the
 * cylinder `ρ ≤ r_c` between its atoms' planes (thm 4.2)
 */
export const ses_mark_arcs_wgsl = /* wgsl */ `
${ses_candidates_wgsl}
${ses_thread_wgsl}
${ses_circle_wgsl}
${ses_marks_wgsl}

@compute @workgroup_size(WorkgroupSizeX, WorkgroupSizeY, WorkgroupSizeZ)
fn main(@builtin(global_invocation_id) id: vec3<u32>, @builtin(num_workgroups) workgroupCount: vec3<u32>) {
    let index = threadIndex(id, workgroupCount);
    let footprint = u32(uParams.uFootprint);
    let columns = footprint * footprint;
    if (index >= candidateCount() * columns) {
        return;
    }
    let i = index / columns;
    let head = arcs[2u * i];
    let dirs = arcs[2u * i + 1u];
    let atomA = atoms[head.x];
    let atomB = atoms[head.y];
    let c = getCircle(atomA, atomB);
    if (!c.valid) {
        return;
    }
    let full = (head.z & 1u) != 0u;
    let small = (head.z & 2u) != 0u;
    let s0 = vec2<f32>(bitcast<f32>(dirs.x), bitcast<f32>(dirs.y));
    let s1 = vec2<f32>(bitcast<f32>(dirs.z), bitcast<f32>(dirs.w));
    let ext = c.rc * sqrt(max(vec3<f32>(1.0) - c.u * c.u, vec3<f32>(0.0))) + vec3<f32>(uParams.uWindow.y);
    let col = getBoxColumn(index % columns, c.m - ext, c.m + ext);
    if (!col.valid) {
        return;
    }
    let r = uParams.uBoxRadius;
    let ha = dot(atomA.xyz - c.m, c.u);
    let hb = dot(atomB.xyz - c.m, c.u);
    let hMin = min(ha, hb) - r;
    let hMax = max(ha, hb) + r;
    let p0 = c.m + c.rc * (s0.x * c.e1 + s0.y * c.e2);
    let p1 = c.m + c.rc * (s1.x * c.e1 + s1.y * c.e2);
    for (var z = col.zMin; z <= col.zMax; z++) {
        let b = vec3<i32>(col.x, col.y, z);
        let x = boxCenter(b);
        let w = x - c.m;
        let h = dot(w, c.u);
        let f = vec2<f32>(dot(w, c.e1), dot(w, c.e2));
        let rho = length(f);
        if (rho > c.rc + r || h < hMin || h > hMax) {
            continue;
        }
        var d = sqrt(h * h + (rho - c.rc) * (rho - c.rc));
        if (!full) {
            // as \`ses-arcs\`: is the nearest circle point, in the direction f, on the arc?
            let c0 = s0.x * f.y - s0.y * f.x;
            let c1 = f.x * s1.y - f.y * s1.x;
            if (select(c0 < 0.0 && c1 < 0.0, c0 < 0.0 || c1 < 0.0, small)) {
                d = min(length(x - p0), length(x - p1));
            }
        }
        if (inWindow(d)) {
            markBrick(b);
        }
    }
}
`;

/** Per exposed SAS intersection point and column of its box: the distance to it within its cone through its atoms (cor. 4.1) */
export const ses_mark_points_wgsl = /* wgsl */ `
${ses_candidates_wgsl}
${ses_thread_wgsl}
${ses_marks_wgsl}

/** the normal of the cone's face spanned by \`u\` and \`v\`, towards \`w\`; none (0) where they are parallel */
fn coneNormal(u: vec3<f32>, v: vec3<f32>, w: vec3<f32>) -> vec3<f32> {
    let n = cross(u, v);
    let l = length(n);
    if (l < 1e-6) {
        return vec3<f32>(0.0);
    }
    return select(n, -n, dot(n, w) < 0.0) / l;
}

@compute @workgroup_size(WorkgroupSizeX, WorkgroupSizeY, WorkgroupSizeZ)
fn main(@builtin(global_invocation_id) id: vec3<u32>, @builtin(num_workgroups) workgroupCount: vec3<u32>) {
    let index = threadIndex(id, workgroupCount);
    let footprint = u32(uParams.uFootprint);
    let columns = footprint * footprint;
    if (index >= candidateCount() * columns) {
        return;
    }
    let i = index / columns;
    let head = points[2u * i];
    let pos = points[2u * i + 1u];
    let p = vec3<f32>(bitcast<f32>(pos.x), bitcast<f32>(pos.y), bitcast<f32>(pos.z));
    let ext = vec3<f32>(uParams.uWindow.y);
    let col = getBoxColumn(index % columns, p - ext, p + ext);
    if (!col.valid) {
        return;
    }
    let da = atoms[head.x].xyz - p;
    let db = atoms[head.y].xyz - p;
    let dk = atoms[head.z].xyz - p;
    let n0 = coneNormal(da, db, dk);
    let n1 = coneNormal(db, dk, da);
    let n2 = coneNormal(dk, da, db);
    let r = uParams.uBoxRadius;
    for (var z = col.zMin; z <= col.zMax; z++) {
        let b = vec3<i32>(col.x, col.y, z);
        let v = boxCenter(b) - p;
        if (dot(v, n0) < -r || dot(v, n1) < -r || dot(v, n2) < -r) {
            continue;
        }
        if (inWindow(length(v))) {
            markBrick(b);
        }
    }
}
`;

/**
 * Per brick: its slot plus one in the table (0 not kept), and its index in the active list by slot; marked bricks
 * beyond the slots reserved (\`uCapacity\`) are not kept (the field is computed again with their count)
 */
export const ses_brick_slots_wgsl = /* wgsl */ `
${ses_thread_wgsl}

@compute @workgroup_size(WorkgroupSizeX, WorkgroupSizeY, WorkgroupSizeZ)
fn main(@builtin(global_invocation_id) id: vec3<u32>, @builtin(num_workgroups) workgroupCount: vec3<u32>) {
    let b = threadIndex(id, workgroupCount);
    if (b >= u32(uParams.uCount)) {
        return;
    }
    let slot = brickStarts[b];
    if (brickFlags[b] != 0u && slot < u32(uParams.uCapacity)) {
        brickMeta[2u + b] = slot + 1u;
        brickMeta[2u + u32(uParams.uCount) + slot] = b;
    } else {
        brickMeta[2u + b] = 0u;
    }
}
`;

/**
 * Per kept cell (by slot, \`ses-write\`'s values in place): the field \`d − r_p\`, clamped to \`uClamp\`, as f32 into
 * \`dist\`, and the owner's group plus one (0 none) after them (from \`uCells\`): the \`bricks\` input of the marching
 * cubes, one buffer (with the brick meta, two: within the core's 8 storage buffers of its emit kernel)
 */
export const ses_brick_write_wgsl = /* wgsl */ `
${ses_thread_wgsl}
${ses_keys_wgsl}

@compute @workgroup_size(WorkgroupSizeX, WorkgroupSizeY, WorkgroupSizeZ)
fn main(@builtin(global_invocation_id) id: vec3<u32>, @builtin(num_workgroups) workgroupCount: vec3<u32>) {
    let i = threadIndex(id, workgroupCount);
    if (i >= brickMeta[0] * 512u) {
        return;
    }
    let limit = uParams.uClamp;
    let sasK = sas[i];
    var value = -limit;
    if (sasK != 0u) {
        let s = sasValue(sasK);
        if (s < 0.0) {
            let distK = dist[i];
            value = select(limit, distValue(distK) - uParams.uProbeRadius, distK != 0u);
        } else {
            value = -s - uParams.uProbeRadius;
        }
    }
    let o = owner[i];
    var group = 0u;
    if (o > 0u) {
        group = u32(round(groups[o - 1u])) + 1u;
    }
    dist[i] = bitcast<u32>(clamp(value, -limit, limit));
    dist[u32(uParams.uCells) + i] = group;
}
`;

/**
 * The kept bricks' count (\`brickMeta\` 0: the kept, at most \`uCapacity\`; 1: all marked) and the indirect dispatch of
 * 8 workgroups a kept brick (\`brickArgs\`: x, y, 1; the brick write's 64 invocations, the marching cubes' 4³)
 */
export const ses_brick_args_wgsl = /* wgsl */ `
@compute @workgroup_size(1)
fn main() {
    let marked = brickStarts[u32(uParams.uCount)];
    let kept = min(marked, u32(uParams.uCapacity));
    brickMeta[0] = kept;
    brickMeta[1] = marked;
    let groups = max(kept * 8u, 1u);
    let x = min(groups, 65535u);
    brickArgs[0] = x;
    brickArgs[1] = (groups + x - 1u) / x;
    brickArgs[2] = 1u;
}
`;

/**
 * Per segment of a batch (its unit, its bricks a range of the grid's and its own slots: \`segmentBricks\` first, end,
 * capacity; the ranges in order) its kept bricks (\`segmentKept\`): its marked, at most its capacity (one short of its
 * slots takes none of the others'); a last 0 (a thread more), the kept's prefix sum their slots' starts
 */
export const ses_brick_kept_wgsl = /* wgsl */ `
${ses_thread_wgsl}

@compute @workgroup_size(WorkgroupSizeX, WorkgroupSizeY, WorkgroupSizeZ)
fn main(@builtin(global_invocation_id) id: vec3<u32>, @builtin(num_workgroups) workgroupCount: vec3<u32>) {
    let s = threadIndex(id, workgroupCount);
    let segments = u32(uParams.uSegments);
    if (s > segments) {
        return;
    }
    if (s == segments) {
        segmentKept[s] = 0u;
        return;
    }
    let marked = brickStarts[segmentBricks[3u * s + 1u]] - brickStarts[segmentBricks[3u * s]];
    segmentKept[s] = min(marked, segmentBricks[3u * s + 2u]);
}
`;

/**
 * Per segment of a batch its slots (\`brickMeta\`, 2 u32 a segment from \`uMetaSegments\`: its first kept slot and its
 * kept bricks, from the prefix sum of \`ses-brick-kept\`'s, \`segmentStarts\`); the first thread the kept bricks'
 * count (\`brickMeta\` 0; 1: all marked) and the indirect dispatch of 8 workgroups a kept brick (\`brickArgs\`, as
 * \`ses-brick-args\`)
 */
export const ses_brick_bases_wgsl = /* wgsl */ `
${ses_thread_wgsl}

@compute @workgroup_size(WorkgroupSizeX, WorkgroupSizeY, WorkgroupSizeZ)
fn main(@builtin(global_invocation_id) id: vec3<u32>, @builtin(num_workgroups) workgroupCount: vec3<u32>) {
    let s = threadIndex(id, workgroupCount);
    let segments = u32(uParams.uSegments);
    if (s >= segments) {
        return;
    }
    let m = u32(uParams.uMetaSegments) + 2u * s;
    brickMeta[m] = segmentStarts[s];
    brickMeta[m + 1u] = segmentStarts[s + 1u] - segmentStarts[s];
    if (s == 0u) {
        let kept = segmentStarts[segments];
        brickMeta[0] = kept;
        brickMeta[1] = brickStarts[u32(uParams.uCount)];
        let groups = max(kept * 8u, 1u);
        let x = min(groups, 65535u);
        brickArgs[0] = x;
        brickArgs[1] = (groups + x - 1u) / x;
        brickArgs[2] = 1u;
    }
}
`;

/**
 * Per brick of a batch's grid (\`ses-brick-slots\` by segment): its slot plus one in the table (0 not kept), and its
 * index in the active list by slot; a marked brick kept where its rank in its segment is below the segment's kept
 * bricks (\`ses-brick-bases\`), at its segment's first slot plus its rank
 */
export const ses_brick_segment_slots_wgsl = /* wgsl */ `
${ses_thread_wgsl}

@compute @workgroup_size(WorkgroupSizeX, WorkgroupSizeY, WorkgroupSizeZ)
fn main(@builtin(global_invocation_id) id: vec3<u32>, @builtin(num_workgroups) workgroupCount: vec3<u32>) {
    let b = threadIndex(id, workgroupCount);
    let count = u32(uParams.uCount);
    if (b >= count) {
        return;
    }
    // its segment: the first whose bricks end after it
    let segments = u32(uParams.uSegments);
    var lo = 0u;
    var hi = segments;
    while (lo < hi) {
        let mid = (lo + hi) / 2u;
        if (segmentBricks[3u * mid + 1u] <= b) {
            lo = mid + 1u;
        } else {
            hi = mid;
        }
    }
    var t = 0u;
    if (brickFlags[b] != 0u && lo < segments && segmentBricks[3u * lo] <= b) {
        let rank = brickStarts[b] - brickStarts[segmentBricks[3u * lo]];
        let m = u32(uParams.uMetaSegments) + 2u * lo;
        if (rank < brickMeta[m + 1u]) {
            let slot = brickMeta[m] + rank;
            t = slot + 1u;
            brickMeta[2u + count + slot] = b;
        }
    }
    brickMeta[2u + b] = t;
}
`;

/**
 * Per segment (a unit of a batch, its bricks a range of the grid's: \`segmentBricks\` first, end, capacity; its slots
 * from \`ses-brick-bases\`) its record (\`segments\`, 12 u32): its first kept slot, its kept and its marked bricks,
 * then the field's check (the counters, the neighbour total, the kept and marked bricks of all); and the indirect
 * dispatch of its extraction (\`segmentArgs\`: x, y, 1; 8 workgroups a kept brick)
 */
export const ses_brick_segments_wgsl = /* wgsl */ `
${ses_thread_wgsl}

@compute @workgroup_size(WorkgroupSizeX, WorkgroupSizeY, WorkgroupSizeZ)
fn main(@builtin(global_invocation_id) id: vec3<u32>, @builtin(num_workgroups) workgroupCount: vec3<u32>) {
    let s = threadIndex(id, workgroupCount);
    if (s >= u32(uParams.uSegments)) {
        return;
    }
    let first = brickStarts[segmentBricks[3u * s]];
    let end = brickStarts[segmentBricks[3u * s + 1u]];
    let m = u32(uParams.uMetaSegments) + 2u * s;
    let keptFirst = brickMeta[m];
    let kept = brickMeta[m + 1u];
    let r = 12u * s;
    segments[r] = keptFirst;
    segments[r + 1u] = kept;
    segments[r + 2u] = end - first;
    segments[r + 3u] = 0u;
    for (var i = 0u; i < 5u; i++) {
        segments[r + 4u + i] = counters[i];
    }
    segments[r + 9u] = nbOffsets[u32(uParams.uAtoms)];
    segments[r + 10u] = brickMeta[0];
    segments[r + 11u] = brickMeta[1];
    let groups = max(kept * 8u, 1u);
    let x = min(groups, 65535u);
    segmentArgs[3u * s] = x;
    segmentArgs[3u * s + 1u] = (groups + x - 1u) / x;
    segmentArgs[3u * s + 2u] = 1u;
}
`;

/**
 * The indirect dispatches of the arcs' and points' kernels from the circles' counts (\`counts\`: arcs, points), at most
 * the capacities: per kernel 3 u32 (x, y, 1) of 64 invocations, a thread per candidate and column (\`uColumns\`: the
 * field's arcs, its points, the marks' arcs, their points)
 */
export const ses_candidate_args_wgsl = /* wgsl */ `
fn writeArgs(offset: u32, threads: u32) {
    let groups = (threads + 63u) / 64u;
    let x = min(groups, 65535u);
    candidateArgs[offset] = x;
    candidateArgs[offset + 1u] = select(1u, (groups + x - 1u) / max(x, 1u), x > 0u);
    candidateArgs[offset + 2u] = 1u;
}

@compute @workgroup_size(1)
fn main() {
    let arcs = min(counts[0], u32(uParams.uArcCapacity));
    let points = min(counts[1], u32(uParams.uPointCapacity));
    let columns = vec4<u32>(uParams.uColumns);
    writeArgs(0u, arcs * columns.x);
    writeArgs(3u, points * columns.y);
    writeArgs(6u, arcs * columns.z);
    writeArgs(9u, points * columns.w);
}
`;

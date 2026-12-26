/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author Alexander Rose <alexander.rose@weirdbyte.de>
 * @author David Sehnal <david.sehnal@gmail.com>
 */

import {
  IsosurfaceSegment,
  IsosurfaceTablePageShift,
  IsosurfaceTableHeader,
} from '../../compute/marching-cubes/page-size.js';
import { mc_common_wgsl, mc_vertex_wgsl } from './marching-cubes.wgsl.js';

/**
 * Marching cubes into pages of a vertex arena (see `extractArenaIsosurface`), indexed: a vertex per crossed edge of
 * the grid, owned by the edge's lower point (its +x, +y and +z edges), shared by the triangles of the cells around
 * it. A page of the arena holds `2^pageShift` vertices (3 words each); a surface's triangles are a range of the
 * arena's triangle buffer (`triangles`, reserved on the CPU), a triangle the 3 arena slots of its vertices: the
 * triangles an index buffer as they are, drawn indexed. The page table of a surface: its vertex count (`TableCount`),
 * vertex page count (`TablePages`), overflow status (`TableStatus`), drawn count (`TableDrawn`: 3 per triangle drawn),
 * the box its positions are quantized in (`TableBox`: min and step, f32 bits), its triangle count (`TableTriangles`),
 * the first triangle of its range (`TableTriangleBase`) and the vertex pages it holds (`TableVertexCapacity`), then
 * the ids of its vertex pages (`iso_vertex_wgsl`, `chunks/iso-vertex.wgsl.ts`). The free pages are a stack: its size, then the page ids. With
 * `dPrimitive` `lines` the triangles are the segments of the lines marching cubes (`getContourTable`), the ends'
 * slots in a triangle's slot (the third word unused), 6 drawn a line.
 */
const mc_arena_common_wgsl = /* wgsl */ `
const TableCount = 0u;
const TablePages = 1u;
const TableStatus = 2u;
const TableDrawn = 3u;
const TableBox = 4u;
const TableTriangles = 10u;
const TableTriangleBase = 11u;
const TableVertexCapacity = 12u;
const TablePageShift = ${IsosurfaceTablePageShift}u;
const TableHeader = ${IsosurfaceTableHeader}u;

#if defined(dSegments)
    /**
     * Of a batch's units extracted together: per unit its parameters (\`IsosurfaceSegment\`) from \`uTableBase\` of
     * \`table\`, \`SegmentWords\` each, then a record each of what the extraction wrote (\`SegmentOutWords\`);
     * \`tableWord\` reads a word of \`table\` (of the kernel's access: atomic in the count)
     */
    const SegmentWords = ${IsosurfaceSegment.words}u;
    const SegmentOutWords = ${IsosurfaceSegment.outWords}u;
    const SegmentOutFirstIndex = ${IsosurfaceSegment.outFirstIndex}u;
    const SegTable = ${IsosurfaceSegment.table}u;
    const SegVertexCapacity = ${IsosurfaceSegment.vertexCapacity}u;
    const SegTriangleBase = ${IsosurfaceSegment.triangleBase}u;
    const SegTriangleCapacity = ${IsosurfaceSegment.triangleCapacity}u;
    const SegGridDim = ${IsosurfaceSegment.gridDim}u;
    const SegOrigin = ${IsosurfaceSegment.origin}u;
    const SegBoxMin = ${IsosurfaceSegment.boxMin}u;
    const SegBoxStep = ${IsosurfaceSegment.boxStep}u;
    const SegBoxScale = ${IsosurfaceSegment.boxScale}u;
    const SegTransform = ${IsosurfaceSegment.transform}u;
    const SegAdjoint = ${IsosurfaceSegment.adjoint}u;
    /**
     * the table of a unit not of the arena at hand (\`IsosurfaceSegment.noTable\`): skipped by every kernel (its words
     * beyond the table buffer: robust access clamps them onto other tables' words or drops them, the allocation then
     * moves pages by garbage counts, other surfaces' pages and the free stack corrupted, its loops long enough to hang
     * a device)
     */
    const SegNoTable = ${IsosurfaceSegment.noTable}u;

    /** the table of the unit at hand */
    var<private> gTableBase: u32;
    var<private> gSegment: u32;

    fn segmentWord(s: u32, i: u32) -> u32 {
        return tableWord(u32(uParams.uTableBase) + s * SegmentWords + i);
    }

    fn segmentVec3(s: u32, i: u32) -> vec3<f32> {
        return bitcast<vec3<f32>>(vec3<u32>(segmentWord(s, i), segmentWord(s, i + 1u), segmentWord(s, i + 2u)));
    }

    /** the record of unit \`s\` after all units' parameters */
    fn segmentOut(s: u32) -> u32 {
        return u32(uParams.uTableBase) + u32(uParams.uSegments) * SegmentWords + s * SegmentOutWords;
    }
#endif

/**
 * the surface's table's first word in \`table\` (its range of the arena's table buffer); with \`dSegments\` the table of
 * the unit at hand
 */
fn tableBase() -> u32 {
    #if defined(dSegments)
        return gTableBase;
    #else
        return u32(uParams.uTableBase);
    #endif
}

fn workgroupIndex(wid: vec3<u32>, count: vec3<u32>) -> u32 {
    return wid.x + wid.y * count.x + wid.z * count.x * count.y;
}
`;

/** Which own edges of a grid point the surface crosses, of the points and cells of the grid */
const mc_arena_edges_wgsl = /* wgsl */ `
const Axes = array<vec3<i32>, 3>(vec3<i32>(1, 0, 0), vec3<i32>(0, 1, 0), vec3<i32>(0, 0, 1));

fn isInside(p: vec3<i32>) -> bool {
    return value(p) <= uParams.uIsoValue;
}

/** whether the edge from \`p\` along \`axis\` is in the grid and its ends on either side (as \`cubeCase\` takes them) */
fn isCrossed(p: vec3<i32>, inside: bool, axis: u32) -> bool {
    let q = p + Axes[axis];
    #if defined(dInput_bricks)
        if (q[axis] < gridDim()[axis] && brickSlot(q) < 0) {
            return false;
        }
    #endif
    return q[axis] < gridDim()[axis] && isInside(q) != inside;
}

fn pointIndex(p: vec3<i32>) -> u32 {
    #if defined(dInput_bricks)
        return u32(brickSlot(p));
    #else
        let d = vec3<u32>(gridDim());
        let u = vec3<u32>(p);
        return u.x + u.y * d.x + u.z * d.x * d.y;
    #endif
}

#if defined(dSegments)
    /**
     * The unit of kept slot \`slot\`: the last whose first slot is at most it (a unit's kept slots follow the one's
     * before, its first and count at \`uMetaSegments\` of \`brickMeta\`, 2 words a unit; one without kept bricks has
     * the next one's first)
     */
    fn findSegment(slot: u32) -> u32 {
        let first = u32(uParams.uMetaSegments);
        var lo = 0u;
        var hi = u32(uParams.uSegments);
        while (hi - lo > 1u) {
            let mid = (lo + hi) / 2u;
            if (brickMeta[first + 2u * mid] <= slot) {
                lo = mid;
            } else {
                hi = mid;
            }
        }
        return lo;
    }

    /**
     * the unit \`s\` at hand: its table, its grid and its grid's first brick (\`loadSegment\`, the kernel's: of the
     * slot of its workgroup)
     */
    fn setSegment(s: u32) {
        gSegment = s;
        gTableBase = segmentWord(s, SegTable);
        gGridDim = vec3<i32>(
            i32(segmentWord(s, SegGridDim)), i32(segmentWord(s, SegGridDim + 1u)), i32(segmentWord(s, SegGridDim + 2u))
        );
        gOrigin = vec3<i32>(
            i32(segmentWord(s, SegOrigin)), i32(segmentWord(s, SegOrigin + 1u)), i32(segmentWord(s, SegOrigin + 2u))
        );
    }
#endif

/**
 * The grid point of an invocation: its id, or with bricks of the kept brick of its workgroup (8 workgroups of 4³ a
 * brick, the active list of \`brickMeta\` by slot; with \`dBrickSegment\` a unit's kept slots, its first and count at
 * \`uSegment\` of \`brickMeta\`, its point of its grid at \`uBrickOrigin\`; with \`dSegments\` all kept slots, a
 * workgroup's unit that of its slot, \`setSegment\`, before any invocation returns); \`valid\` false beyond the grid or
 * the kept bricks
 */
struct GridPoint {
    valid: bool,
    p: vec3<i32>,
};

fn gridPoint(id: vec3<u32>, lid: vec3<u32>, wid: vec3<u32>, workgroups: vec3<u32>) -> GridPoint {
    var g: GridPoint;
    #if defined(dInput_bricks)
        g.valid = false;
        let w = workgroupIndex(wid, workgroups);
        #if defined(dSegments)
            let slot = w / 8u;
            if (slot >= brickMeta[0]) {
                return g;
            }
            loadSegment(slot);
            // a unit of another arena: its bricks not this extraction's
            if (gTableBase == SegNoTable) {
                return g;
            }
        #elif defined(dBrickSegment)
            let segment = u32(uParams.uSegment);
            if (w / 8u >= brickMeta[segment + 1u]) {
                return g;
            }
            let slot = brickMeta[segment] + w / 8u;
        #else
            let slot = w / 8u;
            if (slot >= brickMeta[0]) {
                return g;
            }
        #endif
        let d = vec3<u32>(uParams.uBrickDim);
        let brick = brickMeta[2u + d.x * d.y * d.z + slot];
        let b = vec3<u32>(brick % d.x, (brick / d.x) % d.y, brick / (d.x * d.y));
        let sub = vec3<u32>(w % 2u, (w / 2u) % 2u, (w / 4u) % 2u) * 4u;
        g.p = vec3<i32>(b * 8u + sub + lid);
        #if defined(dSegments)
            g.p -= gOrigin * 8;
            if (any(g.p < vec3<i32>(0))) {
                return g;
            }
        #elif defined(dBrickSegment)
            g.p -= uParams.uBrickOrigin * 8;
            if (any(g.p < vec3<i32>(0))) {
                return g;
            }
        #endif
    #else
        g.p = vec3<i32>(id);
    #endif
    g.valid = all(g.p < gridDim());
    return g;
}

/**
 * \`pointBases\` of a point: its first vertex, its crossed edges (a bit per axis) in the top 3 bits; a surface has
 * fewer than 2^29 vertices (a storage buffer of 4 GiB holds 358 M)
 */
const EdgeShift = 29u;
const BaseMask = (1u << EdgeShift) - 1u;

/**
 * Of lines (\`dPrimitive\` \`lines\`): the axes along which cell \`c\` is the grid's first (a bit per axis), which draws
 * the segments on its lower faces there (\`getContourTable\`)
 */
fn firstAxes(c: vec3<i32>) -> u32 {
    return select(0u, 1u, c.x == 0) | select(0u, 2u, c.y == 0) | select(0u, 4u, c.z == 0);
}
`;

/**
 * Per grid point the vertices of its crossed edges and per cell its triangles, reserved in the surface's counts, once
 * per workgroup: the point's first vertex and its crossed edges into \`pointBases\`, the workgroup's first triangle
 * into \`bases\`
 */
export const mc_arena_count_wgsl = /* wgsl */ `
${mc_common_wgsl}
${mc_arena_common_wgsl}
${mc_arena_edges_wgsl}

fn tableWord(i: u32) -> u32 {
    return atomicLoad(&table[i]);
}

#if defined(dSegments)
    /**
     * the unit of the workgroup's slot, read once a workgroup (\`table\` atomic here: its loads by every invocation
     * were most of the kernel's time)
     */
    var<workgroup> wgSegment: u32;
    var<workgroup> wgTableBase: u32;
    var<workgroup> wgGridDim: vec3<i32>;
    var<workgroup> wgOrigin: vec3<i32>;

    fn loadSegment(slot: u32) {
        gSegment = wgSegment;
        gTableBase = wgTableBase;
        gGridDim = wgGridDim;
        gOrigin = wgOrigin;
    }
#endif

var<workgroup> wgVertices: atomic<u32>;
var<workgroup> wgTriangles: atomic<u32>;
var<workgroup> wgVertexBase: u32;

@compute @workgroup_size(WorkgroupSizeX, WorkgroupSizeY, WorkgroupSizeZ)
fn main(
    @builtin(global_invocation_id) id: vec3<u32>,
    @builtin(local_invocation_id) lid: vec3<u32>,
    @builtin(local_invocation_index) local: u32,
    @builtin(workgroup_id) wid: vec3<u32>,
    @builtin(num_workgroups) workgroups: vec3<u32>,
) {
    // reset here, not left to the zero-initialization of workgroup memory, which a device may skip (SwiftShader: the
    // memory of the previous dispatch)
    if (local == 0u) {
        atomicStore(&wgVertices, 0u);
        atomicStore(&wgTriangles, 0u);
        #if defined(dSegments)
            let slot = workgroupIndex(wid, workgroups) / 8u;
            if (slot < brickMeta[0]) {
                setSegment(findSegment(slot));
                wgSegment = gSegment;
                wgTableBase = gTableBase;
                wgGridDim = gGridDim;
                wgOrigin = gOrigin;
            }
        #endif
    }
    workgroupBarrier();
    let gp = gridPoint(id, lid, wid, workgroups);
    let isPoint = gp.valid;
    let p = gp.p;
    var offset = 0u;
    var edges = 0u;
    if (isPoint) {
        let inside = isInside(p);
        for (var axis = 0u; axis < 3u; axis++) {
            if (isCrossed(p, inside, axis)) {
                edges |= 1u << axis;
            }
        }
        let count = countOneBits(edges);
        if (count > 0u) {
            offset = atomicAdd(&wgVertices, count);
        }
        if (all(p < gridDim() - 1)) {
            #if defined(dPrimitive_lines)
                let triangles = triCounts[cubeCase(p) * 8u + firstAxes(p)];
            #else
                let triangles = triCounts[cubeCase(p)];
            #endif
            if (triangles > 0u) {
                atomicAdd(&wgTriangles, triangles);
            }
        }
    }
    workgroupBarrier();
    if (local == 0u) {
        let vertices = atomicLoad(&wgVertices);
        let triangles = atomicLoad(&wgTriangles);
        var vertexBase = 0u;
        if (vertices > 0u) {
            vertexBase = atomicAdd(&table[tableBase() + TableCount], vertices);
        }
        var triangleBase = 0u;
        if (triangles > 0u) {
            triangleBase = atomicAdd(&table[tableBase() + TableTriangles], triangles);
        }
        wgVertexBase = vertexBase;
        bases[workgroupIndex(wid, workgroups)] = triangleBase;
    }
    workgroupBarrier();
    if (isPoint) {
        pointBases[pointIndex(p)] = (wgVertexBase + offset) | (edges << EdgeShift);
    }
}
`;

/**
 * The vertex pages the surface's count needs: popped from the free stack, or the surplus pushed back; without enough
 * free pages, room in the table or triangles in its range the status is set. The drawn count (3 per triangle, 6 a
 * line; none when vertices are missing, which its triangles would index) into the draw arguments (\`drawIndirect\`, the
 * instance count the render item's; of triangles indexed, the range's first index); the box of the positions, the
 * range's first triangle and the vertex capacity into the table
 */
/** The allocation of a surface (\`mc-arena-allocate\`, of each unit of a batch), its drawn count returned */
const mc_arena_allocate_table_wgsl = /* wgsl */ `
/**
 * the free stack's size (\`free[0]\`), read once before the first unit and written once after the last: not through the
 * buffer from one unit to the next, where Metal's compiler (macOS 26, Apple M4) reads the size of before the loop: each
 * unit then took the pages of the first again (two surfaces in one page), those a unit returned lost
 */
var<private> gFreeCount: u32;

fn allocateTable(
    vertexCapacity: u32,
    // its range of the arena's triangle buffer (reserved on the CPU), not the buffer's length
    triangleBase: u32,
    triangleCapacity: u32,
    boxMin: vec3<f32>,
    boxStep: vec3<f32>,
) -> u32 {
    let vertexCount = table[tableBase() + TableCount];
    let triangleCount = table[tableBase() + TableTriangles];
    // the arena's page size: the table's from now on (its pages are of this arena: those of another were freed)
    let pageShift = u32(uParams.uPageShift);
    let pageSize = 1u << pageShift;
    let wantedVertices = (vertexCount + pageSize - 1u) / pageSize;
    let needVertices = min(wantedVertices, vertexCapacity);
    var status = select(0u, 1u, wantedVertices > vertexCapacity || triangleCount > triangleCapacity);
    var haveVertices = table[tableBase() + TablePages];
    var freeCount = gFreeCount;
    // the surplus back first
    for (var i = needVertices; i < haveVertices; i++) {
        freeCount += 1u;
        free[freeCount] = table[tableBase() + TableHeader + i];
    }
    haveVertices = min(haveVertices, needVertices);
    let takeVertices = min(needVertices - haveVertices, freeCount);
    for (var i = 0u; i < takeVertices; i++) {
        let page = free[freeCount - i];
        table[tableBase() + TableHeader + haveVertices + i] = page;
        // the inverse of the table: a vertex's index in its surface from its slot (\`iso_local_index_wgsl\`)
        pageIndex[page] = haveVertices + i;
    }
    freeCount -= takeVertices;
    haveVertices += takeVertices;
    if (haveVertices < needVertices) {
        status = 1u;
    }
    gFreeCount = freeCount;
    let itemVertices = u32(uParams.uItemVertices);
    var drawn = min(triangleCount, triangleCapacity) * itemVertices;
    if (haveVertices < wantedVertices) {
        drawn = 0u;
    }
    table[tableBase() + TablePages] = haveVertices;
    table[tableBase() + TableTriangleBase] = triangleBase;
    table[tableBase() + TableVertexCapacity] = vertexCapacity;
    table[tableBase() + TablePageShift] = pageShift;
    table[tableBase() + TableStatus] = status;
    table[tableBase() + TableDrawn] = drawn;
    for (var i = 0u; i < 3u; i++) {
        table[tableBase() + TableBox + i] = bitcast<u32>(boxMin[i]);
        table[tableBase() + TableBox + 3u + i] = bitcast<u32>(boxStep[i]);
    }
    return drawn;
}
`;

/**
 * The vertex pages the surface's count needs: popped from the free stack, or the surplus pushed back; without enough
 * free pages, room in the table or triangles in its range the status is set. The drawn count (3 per triangle, 6 a
 * line; none when vertices are missing, which its triangles would index) into the draw arguments (\`drawIndirect\`, the
 * instance count the render item's; of triangles indexed, the range's first index); the box of the positions, the
 * range's first triangle and the vertex capacity into the table
 */
export const mc_arena_allocate_wgsl = /* wgsl */ `
${mc_arena_common_wgsl}
${mc_arena_allocate_table_wgsl}

@compute @workgroup_size(1)
fn main() {
    let triangleBase = u32(uParams.uTriangleBase);
    gFreeCount = free[0];
    let drawn = allocateTable(
        u32(uParams.uVertexCapacity),
        triangleBase,
        u32(uParams.uTriangleCapacity),
        uParams.uBoxMin,
        uParams.uBoxStep,
    );
    free[0] = gFreeCount;
    // triangles drawn indexed (count, instances, first index, base vertex, first instance), lines unindexed (count,
    // instances, first vertex, first instance)
    drawArgs[0] = drawn;
    drawArgs[2] = select(0u, triangleBase * 3u, u32(uParams.uItemVertices) == 3u);
    drawArgs[3] = 0u;
    drawArgs[4] = 0u;
}
`;

/**
 * \`mc-arena-allocate\` for each unit of a batch in turn (one invocation: their pages from one free stack), its
 * parameters from \`table\` (\`dSegments\`); its table's header and its draws' first index into its record
 * (\`segmentOut\`), from which its draw arguments are copied and its counts read back
 */
export const mc_arena_allocate_segments_wgsl = /* wgsl */ `
${mc_arena_common_wgsl}
${mc_arena_allocate_table_wgsl}

fn tableWord(i: u32) -> u32 {
    return table[i];
}

@compute @workgroup_size(1)
fn main() {
    let itemVertices = u32(uParams.uItemVertices);
    gFreeCount = free[0];
    for (var s = 0u; s < u32(uParams.uSegments); s++) {
        gTableBase = segmentWord(s, SegTable);
        if (gTableBase == SegNoTable) {
            continue;
        }
        let triangleBase = segmentWord(s, SegTriangleBase);
        _ = allocateTable(
            segmentWord(s, SegVertexCapacity),
            triangleBase,
            segmentWord(s, SegTriangleCapacity),
            segmentVec3(s, SegBoxMin),
            segmentVec3(s, SegBoxStep),
        );
        let out = segmentOut(s);
        for (var i = 0u; i < TableHeader; i++) {
            table[out + i] = table[tableBase() + i];
        }
        table[out + SegmentOutFirstIndex] = select(0u, triangleBase * 3u, itemVertices == 3u);
    }
    free[0] = gFreeCount;
}
`;

/** The counts of each unit of a batch reset (its vertices and triangles), before its count (\`dSegments\`) */
export const mc_arena_reset_segments_wgsl = /* wgsl */ `
${mc_arena_common_wgsl}

fn tableWord(i: u32) -> u32 {
    return table[i];
}

@compute @workgroup_size(64)
fn main(@builtin(global_invocation_id) id: vec3<u32>) {
    let s = id.x;
    if (s >= u32(uParams.uSegments)) {
        return;
    }
    let base = segmentWord(s, SegTable);
    if (base == SegNoTable) {
        return;
    }
    table[base + TableCount] = 0u;
    table[base + TableTriangles] = 0u;
}
`;

/**
 * Per grid point the vertices of its crossed edges (\`pointBases\`), from its first vertex in the order of the axes;
 * per cell its triangles, from its workgroup's base and its offset within the workgroup (in the order the cells
 * reserve them), each the indices of the vertices of its edges; both written through the page table into
 * \`vertices\` (see \`iso_vertex_wgsl\`)
 */
export const mc_arena_emit_wgsl = /* wgsl */ `
${mc_common_wgsl}
${mc_vertex_wgsl}
${mc_arena_common_wgsl}
${mc_arena_edges_wgsl}

var<workgroup> wgOffset: atomic<u32>;

fn tableWord(i: u32) -> u32 {
    return table[i];
}

#if defined(dSegments)
    fn loadSegment(slot: u32) {
        setSegment(findSegment(slot));
    }

    /** the unit at hand's (\`setSegment\`, \`loadEmitSegment\`) */
    var<private> gTransform: mat4x4<f32>;
    var<private> gTransformAdjoint: mat3x3<f32>;
    var<private> gBoxMin: vec3<f32>;
    var<private> gBoxScale: vec3<f32>;
    var<private> gTriangleCapacity: u32;

    fn loadEmitSegment() {
        let s = gSegment;
        var m: array<f32, 16>;
        for (var i = 0u; i < 16u; i++) {
            m[i] = bitcast<f32>(segmentWord(s, SegTransform + i));
        }
        gTransform = mat4x4<f32>(
            vec4<f32>(m[0], m[1], m[2], m[3]),
            vec4<f32>(m[4], m[5], m[6], m[7]),
            vec4<f32>(m[8], m[9], m[10], m[11]),
            vec4<f32>(m[12], m[13], m[14], m[15])
        );
        gTransformAdjoint = mat3x3<f32>(
            segmentVec3(s, SegAdjoint),
            segmentVec3(s, SegAdjoint + 3u),
            segmentVec3(s, SegAdjoint + 6u)
        );
        gBoxMin = segmentVec3(s, SegBoxMin);
        gBoxScale = segmentVec3(s, SegBoxScale);
        gTriangleCapacity = segmentWord(s, SegTriangleCapacity);
    }
#endif

/** the transform of the grid's points and its adjoint (the normals'), the box of the positions, the range's triangles */
fn transformMatrix() -> mat4x4<f32> {
    #if defined(dSegments)
        return gTransform;
    #else
        return uParams.uTransform;
    #endif
}

fn transformAdjoint() -> mat3x3<f32> {
    #if defined(dSegments)
        return gTransformAdjoint;
    #else
        return uParams.uTransformAdjoint;
    #endif
}

fn boxMin() -> vec3<f32> {
    #if defined(dSegments)
        return gBoxMin;
    #else
        return uParams.uBoxMin;
    #endif
}

fn boxScale() -> vec3<f32> {
    #if defined(dSegments)
        return gBoxScale;
    #else
        return uParams.uBoxScale;
    #endif
}

fn triangleCapacity() -> u32 {
    #if defined(dSegments)
        return gTriangleCapacity;
    #else
        return u32(uParams.uTriangleCapacity);
    #endif
}

/** the case counts' first word in \`triTable\` (after the 256 cases of 16 words) */
const CaseCounts = 4096u;

/** rgb (a volume's packed group, \`dPackedGroup\`: 24 bits) as the integer of its bytes */
fn rgbBits(rgb: vec3<f32>) -> u32 {
    let v = vec3<u32>(floor(rgb * 255.0 + 0.5));
    return (v.r << 16u) | (v.g << 8u) | v.b;
}

/** the unit vector \`n\` octahedral, 8 bits per axis: x, then y in the upper 8 bits; +z for no direction */
fn octEncode(n: vec3<f32>) -> u32 {
    let l1 = abs(n.x) + abs(n.y) + abs(n.z);
    var p = vec2<f32>(0.0);
    if (l1 > 0.0) {
        p = n.xy / l1;
        if (n.z < 0.0) {
            p = (1.0 - abs(p.yx)) * select(vec2<f32>(-1.0), vec2<f32>(1.0), p >= vec2<f32>(0.0));
        }
    }
    let o = vec2<u32>(round((p * 0.5 + 0.5) * 255.0));
    return o.x | (o.y << 8u);
}

/** the group of grid point \`p\` plus 1 (its index: 32 bits, past 2^24), 0 for none */
fn pointGroup(p: vec3<i32>) -> u32 {
    #if defined(dInput_bricks)
        return brickData[u32(uParams.uCapacity) * 512u + u32(brickSlot(p))];
    #elif defined(dInput_buffer)
        let d = uParams.uDataDim;
        return u32(dot(select(p, p - d, p >= d), uParams.uStrides)) + 1u;
    #elif defined(dPackedGroup)
        return rgbBits(textureLoad(tVolume, p, 0).rgb);
    #else
        return pointIndex(p) + 1u;
    #endif
}

/** the slot of item \`i\` of the pages whose ids start at \`ids\` of the table */
fn pageSlot(ids: u32, i: u32) -> u32 {
    let shift = table[tableBase() + TablePageShift];
    return (table[tableBase() + ids + (i >> shift)] << shift) + (i & ((1u << shift) - 1u));
}

/** the vertex on the edge of \`p\` along \`axis\`, at \`index\` of the surface */
fn emitVertex(p: vec3<i32>, axis: u32, index: u32) {
    let b0 = p;
    let b1 = p + Axes[axis];
    let v0 = value(b0);
    let v1 = value(b1);
    let t = (uParams.uIsoValue - v0) / (v0 - v1);
    let p0 = vec3<f32>(b0);
    let p1 = vec3<f32>(b1);
    let position = (transformMatrix() * vec4<f32>(p0 + t * (p0 - p1), 1.0)).xyz;

    let n0 = gradientNormal(b0);
    let n1 = gradientNormal(b1);
    var normal = -(n0 + t * (n0 - n1));
    if (uParams.uInvert != 0u) {
        normal = -normal;
    }
    normal = transformAdjoint() * normal;
    let normalLength = length(normal);
    if (normalLength > 0.0) {
        normal /= normalLength;
    }

    // the group of the nearer end (at \`-t\` from \`b0\`), else of the other, as the CPU marching cubes; a triangle's
    // is of its first vertex (flat interpolation)
    var near = b0;
    var far = b1;
    if (-t >= 0.5) {
        near = b1;
        far = b0;
    }
    var group = pointGroup(near);
    if (group == 0u) {
        group = pointGroup(far);
    }

    let slot = pageSlot(TableHeader, index);
    let box = clamp((position - boxMin()) * boxScale(), vec3<f32>(0.0), vec3<f32>(65535.0));
    let q = vec3<u32>(round(box));
    let oct = octEncode(normal);
    vertices[slot * 3u] = q.x | (q.y << 16u);
    vertices[slot * 3u + 1u] = q.z | (oct << 16u);
    vertices[slot * 3u + 2u] = group;
}

/** the index in the surface of the vertex on edge \`e\` (of \`EdgeCorners\`) of the cell at \`c\`: of the edge's lower point */
fn edgeIndex(c: vec3<i32>, e: u32) -> u32 {
    let edge = EdgeCorners[e];
    let a = c + Corners[edge.x];
    let b = c + Corners[edge.y];
    let d = abs(b - a);
    let axis = select(select(2u, 1u, d.y != 0), 0u, d.x != 0);
    let point = pointBases[pointIndex(min(a, b))];
    // after the crossed edges of the axes before
    return (point & BaseMask) + countOneBits((point >> EdgeShift) & ((1u << axis) - 1u));
}

@compute @workgroup_size(WorkgroupSizeX, WorkgroupSizeY, WorkgroupSizeZ)
fn main(
    @builtin(global_invocation_id) id: vec3<u32>,
    @builtin(local_invocation_id) lid: vec3<u32>,
    @builtin(local_invocation_index) local: u32,
    @builtin(workgroup_id) wid: vec3<u32>,
    @builtin(num_workgroups) workgroups: vec3<u32>,
) {
    // as the count kernel's: reset here, before any invocation returns (the barrier in uniform control flow)
    if (local == 0u) {
        atomicStore(&wgOffset, 0u);
    }
    workgroupBarrier();
    let gp = gridPoint(id, lid, wid, workgroups);
    if (!gp.valid) {
        return;
    }
    let p = gp.p;
    #if defined(dSegments)
        loadEmitSegment();
    #endif
    // beyond the pages the surface got and its range, see \`mc-arena-allocate\`
    let vertexLimit = table[tableBase() + TablePages] << table[tableBase() + TablePageShift];
    let triangleLimit = triangleCapacity();
    let triangleBase = table[tableBase() + TableTriangleBase];

    let point = pointBases[pointIndex(p)];
    // the set bits in turn: a loop of a varying count, not unrolled into a copy of the vertex per axis
    var edges = point >> EdgeShift;
    var index = point & BaseMask;
    while (edges != 0u && index < vertexLimit) {
        emitVertex(p, firstTrailingBit(edges), index);
        edges &= edges - 1u;
        index += 1u;
    }

    if (any(p >= gridDim() - 1)) {
        return;
    }
    let k = cubeCase(p);
    #if defined(dPrimitive_lines)
        let first = firstAxes(p);
        let count = triTable[CaseCounts + k * 8u + first];
    #else
        let count = triTable[CaseCounts + k];
    #endif
    if (count == 0u) {
        return;
    }
    let base = bases[workgroupIndex(wid, workgroups)] + atomicAdd(&wgOffset, count);
    #if defined(dPrimitive_lines)
        // the case's segments on its upper faces, and on its lower faces where first along their axis: the ends' vertex
        // indices in a triangle's slot (the third word unused), swapped with the winding
        var line = base;
        for (var s = 0u; s < 16u; s++) {
            let w = triTable[k * 16u + s];
            if (w == 0u || line >= triangleLimit) {
                return;
            }
            if (((w >> 8u) & (8u | first)) == 0u) {
                continue;
            }
            let slot = triangleBase + line;
            let ia = edgeIndex(p, w & 15u);
            let ib = edgeIndex(p, (w >> 4u) & 15u);
            // an end beyond the vertex pages (the surface short of them: extracted again): degenerate, its first
            // vertex twice (not a line to it from the other end)
            let short = max(ia, ib) >= vertexLimit;
            let a = pageSlot(TableHeader, select(ia, 0u, short));
            let b = pageSlot(TableHeader, select(ib, 0u, short));
            let invert = uParams.uInvert != 0u;
            triangles[slot * 3u] = select(a, b, invert);
            triangles[slot * 3u + 1u] = select(b, a, invert);
            triangles[slot * 3u + 2u] = 0u;
            line += 1u;
        }
    #else
        for (var t = 0u; t < count; t++) {
            let triangle = base + t;
            if (triangle >= triangleLimit) {
                return;
            }
            let slot = triangleBase + triangle;
            var corners: array<u32, 3>;
            for (var corner = 0u; corner < 3u; corner++) {
                // the same winding for negative and positive iso values
                let source = select(corner, 2u - corner, uParams.uInvert != 0u);
                corners[corner] = edgeIndex(p, triTable[k * 16u + t * 3u + source]);
            }
            // a corner beyond the vertex pages (the surface short of them: extracted again): degenerate, its first
            // vertex thrice (not a sliver to it from the other corners)
            let short = max(corners[0], max(corners[1], corners[2])) >= vertexLimit;
            for (var corner = 0u; corner < 3u; corner++) {
                triangles[slot * 3u + corner] = pageSlot(TableHeader, select(corners[corner], 0u, short));
            }
        }
    #endif
}
`;

/** The surface's vertex pages pushed back onto the free stack, its counts reset (its triangles' range the CPU's) */
export const mc_arena_free_wgsl = /* wgsl */ `
${mc_arena_common_wgsl}

@compute @workgroup_size(1)
fn main() {
    var freeCount = free[0];
    let vertexPages = table[tableBase() + TablePages];
    for (var i = 0u; i < vertexPages; i++) {
        freeCount += 1u;
        free[freeCount] = table[tableBase() + TableHeader + i];
    }
    free[0] = freeCount;
    table[tableBase() + TableCount] = 0u;
    table[tableBase() + TablePages] = 0u;
    table[tableBase() + TableStatus] = 0u;
    table[tableBase() + TableDrawn] = 0u;
    table[tableBase() + TableTriangles] = 0u;
}
`;

/**
 * The surface's range past its triangles (up to its capacity) filled with degenerate triangles (its first vertex
 * thrice): draws of an upper bound before the count is read back (merged objects' segments) raster nothing of it
 */
const mc_arena_tail_triangle_wgsl = /* wgsl */ `
/** triangle \`t\` of the surface's range degenerate where past its count */
fn fillTail(t: u32) {
    if (t < table[tableBase() + TableTriangles]) {
        return;
    }
    let shift = table[tableBase() + TablePageShift];
    let first = select(0u, table[tableBase() + TableHeader] << shift, table[tableBase() + TablePages] > 0u);
    let slot = table[tableBase() + TableTriangleBase] + t;
    triangles[slot * 3u] = first;
    triangles[slot * 3u + 1u] = first;
    triangles[slot * 3u + 2u] = first;
}
`;

export const mc_arena_tail_wgsl = /* wgsl */ `
${mc_arena_common_wgsl}
${mc_arena_tail_triangle_wgsl}

@compute @workgroup_size(64)
fn main(
    @builtin(local_invocation_index) local: u32,
    @builtin(workgroup_id) wid: vec3<u32>,
    @builtin(num_workgroups) workgroups: vec3<u32>,
) {
    let t = workgroupIndex(wid, workgroups) * 64u + local;
    if (t < u32(uParams.uTriangleCapacity)) {
        fillTail(t);
    }
}
`;

/**
 * \`mc-arena-tail\` of each unit of a batch (\`dSegments\`): its workgroups along y, along x its range's triangles, by
 * as many as the dispatch's x a turn
 */
export const mc_arena_tail_segments_wgsl = /* wgsl */ `
${mc_arena_common_wgsl}
${mc_arena_tail_triangle_wgsl}

fn tableWord(i: u32) -> u32 {
    return table[i];
}

@compute @workgroup_size(64)
fn main(
    @builtin(local_invocation_index) local: u32,
    @builtin(workgroup_id) wid: vec3<u32>,
    @builtin(num_workgroups) workgroups: vec3<u32>,
) {
    let s = wid.y;
    if (s >= u32(uParams.uSegments)) {
        return;
    }
    gTableBase = segmentWord(s, SegTable);
    if (gTableBase == SegNoTable) {
        return;
    }
    let capacity = segmentWord(s, SegTriangleCapacity);
    for (var t = wid.x * 64u + local; t < capacity; t += workgroups.x * 64u) {
        fillTail(t);
    }
}
`;

/** The pages \`uFirst\` to \`uFirst + uCount\` (new pages of a grown arena) pushed onto the free stack */
export const mc_arena_push_wgsl = /* wgsl */ `
@compute @workgroup_size(1)
fn main() {
    var freeCount = free[0];
    for (var i = 0u; i < u32(uParams.uCount); i++) {
        freeCount += 1u;
        free[freeCount] = u32(uParams.uFirst) + i;
    }
    free[0] = freeCount;
}
`;

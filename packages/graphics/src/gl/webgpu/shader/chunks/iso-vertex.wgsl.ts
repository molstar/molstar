/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author Alexander Rose <alexander.rose@weirdbyte.de>
 */

import { IsosurfaceTablePageShift, IsosurfaceTableTriangleBase } from '../../../compute/marching-cubes/page-size.js';

// The readers of the vertex arena's vertices, for the programs that draw or sample its surfaces: apart from the
// compute marching cubes' kernels (`marching-cubes-arena.wgsl.ts`), bundled only where isosurfaces are extracted

/**
 * The vertices of the arena (see `extractArenaIsosurface`) through the page table `table`, from the `u32` words
 * of `vertices`, 3 a vertex: `x | y << 16`, `z | n << 16` and `group`, the position quantized to 16 bits per axis in
 * the surface's box (`TableBox` of the table), `n` the normal octahedral in 16 bits (`octEncode`), the group plus 1
 * in 32 bits (0 for none; past 2^24: its byte the normal's 24-bit encoding had). With \`triangles\` (the arena's
 * triangle buffer: of what reads the items, not of indexed draws, whose vertex index is the slot) \`isoItemSlot\` takes
 * vertex \`k\` of triangle (or line) \`item\` of the surface's range, \`isoSlot\` the \`i\`th vertex of its triangles (3
 * each); \`isoDrawn\` is the drawn count (3 per triangle, 6 per line).
 */
export function iso_vertex_wgsl(table: string, vertices: string, base: string, triangles?: string) {
  const items = triangles
    ? /* wgsl */ `
fn isoItemSlot(item: u32, k: u32) -> u32 {
    return ${triangles}[(${table}[(${base}) + ${IsosurfaceTableTriangleBase}u] + item) * 3u + k];
}

fn isoSlot(i: u32) -> u32 {
    return isoItemSlot(i / 3u, i % 3u);
}
`
    : '';
  return /* wgsl */ `${items}
fn isoDrawn() -> u32 {
    return ${table}[(${base}) + 3u];
}

fn isoPosition(slot: u32) -> vec3<f32> {
    let xy = ${vertices}[slot * 3u];
    let z = ${vertices}[slot * 3u + 1u] & 0xffffu;
    let q = vec3<f32>(f32(xy & 0xffffu), f32(xy >> 16u), f32(z));
    let boxMin = bitcast<vec3<f32>>(vec3<u32>(${table}[(${base}) + 4u], ${table}[(${base}) + 5u], ${table}[(${base}) + 6u]));
    let boxStep = bitcast<vec3<f32>>(vec3<u32>(${table}[(${base}) + 7u], ${table}[(${base}) + 8u], ${table}[(${base}) + 9u]));
    return boxMin + q * boxStep;
}

/** of unit length */
fn isoNormal(slot: u32) -> vec3<f32> {
    let n = ${vertices}[slot * 3u + 1u] >> 16u;
    let e = vec2<f32>(f32(n & 0xffu), f32(n >> 8u)) / 255.0 * 2.0 - 1.0;
    var v = vec3<f32>(e, 1.0 - abs(e.x) - abs(e.y));
    let t = max(-v.z, 0.0);
    v.x += select(t, -t, v.x >= 0.0);
    v.y += select(t, -t, v.y >= 0.0);
    return normalize(v);
}

/** the group plus 1 (0 for none), 32 bits */
fn isoPackedGroup(slot: u32) -> u32 {
    return ${vertices}[slot * 3u + 2u];
}
`;
}

/**
 * A vertex's index in its surface from its slot in the arena (\`isoLocalIndex\`): its page's index in the surface's
 * table (\`pageIndex\`, written by \`mc-arena-allocate\`) times the page size, plus its place in the page; the inverse of
 * the emit's slot lookup. Of the surface's table at \`base\` of \`table\`, below its vertex count
 */
export function iso_local_index_wgsl(table: string, pageIndex: string, base: string) {
  return /* wgsl */ `
fn isoLocalIndex(slot: u32) -> u32 {
    let shift = ${table}[(${base}) + ${IsosurfaceTablePageShift}u];
    return (${pageIndex}[slot >> shift] << shift) | (slot & ((1u << shift) - 1u));
}
`;
}

/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author Alexander Rose <alexander.rose@weirdbyte.de>
 */

/** Vertices per page of the vertex arena's isosurfaces (a triangle may span two pages) */
export const IsosurfacePageSize = 4096;
/** log2 of `IsosurfacePageSize` */
export const IsosurfacePageShift = Math.log2(IsosurfacePageSize);

/**
 * Words of a page table before its page ids: vertex count, vertex page count, status, drawn count, the min (3 f32) and
 * the step (3 f32) of the box the surface's positions are quantized in, triangle count, the first triangle of its range
 * of the arena's triangle buffer (`IsosurfaceTableTriangleBase`), vertex capacity, the log2 of its arena's page size
 * (vertices a page: `IsosurfaceTablePageShift`, written by the allocation; see `mc_arena_common_wgsl`)
 */
export const IsosurfaceTableHeader = 14;
/** The header word of a page table with the first triangle of the surface's range */
export const IsosurfaceTableTriangleBase = 11;
/** The header word of a page table with the log2 of its arena's page size */
export const IsosurfaceTablePageShift = 13;

/** Bytes per vertex of the arena, and per triangle (3 vertex slots): 3 words, see `iso_vertex_wgsl` */
export const IsosurfaceVertexBytes = 12;

/**
 * Words of a unit's parameters among a batch's extracted together (`extractArenaIsosurfaces`), in a range of its
 * arena's table buffer (the emit kernel at the core's 8 storage buffers: no buffer of their own): its table's first
 * word, its vertex pages, its range of triangles (first, capacity), its grid (3 i32), its grid's first brick (3 i32),
 * the box of its positions (min, step and steps per unit: 3 f32 each), its transform (16 f32) and the transform's
 * adjoint (9 f32); after all units' parameters a record each of what the extraction wrote (`out`: the table's header,
 * then the first index of its draws). A unit of the batch not of the arena at hand (another's, extracted in its own
 * dispatches) has `noTable` as its table: every kernel skips it (its bricks, its counts, its allocation)
 */
export const IsosurfaceSegment = {
  table: 0,
  vertexCapacity: 1,
  triangleBase: 2,
  triangleCapacity: 3,
  gridDim: 4,
  origin: 8,
  boxMin: 12,
  boxStep: 16,
  boxScale: 20,
  transform: 24,
  adjoint: 40,
  words: 52,
  outFirstIndex: 14,
  outWords: 16,
  noTable: 0xffffffff,
} as const;

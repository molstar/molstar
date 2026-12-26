/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author Alexander Rose <alexander.rose@weirdbyte.de>
 * @author David Sehnal <david.sehnal@gmail.com>
 */

import { Box3D } from '@molstar/core/math/geometry';
import { Mat3, Mat4, Vec3 } from '@molstar/core/math/linear-algebra';
import { ValueCell } from '@molstar/core/util';
import type { ComputeContext, ComputeKernel, DrawIndirect, StorageBuffer } from '../../compute.js';
import { KeptKernels } from '../kept-kernels.js';
import { createRangeAllocator, type RangeAllocator } from '../../range-allocator.js';
import { getScratchBuffer } from '../scratch.js';
import {
  IsosurfacePageShift,
  IsosurfaceSegment,
  IsosurfaceTablePageShift,
  IsosurfaceTableHeader,
  IsosurfaceTableTriangleBase,
  IsosurfaceVertexBytes,
} from './page-size.js';
import {
  getInputValues,
  getBatchedIsosurfaceKernels,
  getIsosurfaceKernels,
  getPrimitiveVertices,
  getShared,
  IsosurfaceBrickSize,
  type IsosurfaceInput,
  type IsosurfacePrimitive,
  McArenaAllocateKernel,
  McArenaAllocateSchema,
  McArenaAllocateSegmentsKernel,
  McArenaAllocateSegmentsSchema,
  McArenaCountKernel,
  McArenaCountOutput,
  McArenaEmitKernel,
  McArenaEmitOutput,
  McArenaFreeKernel,
  McArenaFreeSchema,
  McArenaPushKernel,
  McArenaPushSchema,
  McArenaResetSegmentsKernel,
  McArenaResetSegmentsSchema,
  McArenaTailKernel,
  McArenaTailSchema,
  McArenaTailSegmentsKernel,
  McArenaTailSegmentsSchema,
  WorkgroupSize,
} from './compute.js';
import type { GraphicsTimer } from '../../timer.js';

/**
 * Marching cubes into pages of vertex arenas, without reading the vertex count back first: an arena is a pool of
 * pages (`IsosurfacePageSize` vertices), a context has a list of them shared by all its surfaces; a surface is indexed
 * (a vertex per crossed edge, shared by the triangles around it: about a sixth of the vertices drawn), has a page table
 * (its counts, its box and the ids of its vertex pages) and its pages in one arena, the GPU takes the pages its counts
 * need from the arena's free pages (`mc-arena-allocate`) between counting (`mc-arena-count`, one atomic reservation
 * per workgroup) and emitting (`mc-arena-emit`). Its triangles are a range of the arena's triangle buffer, reserved on
 * the CPU for the expected count with headroom (`VertexArena.triangles`), each the arena slots of its vertices: an
 * index buffer as it is, drawn indexed (the vertex index the slot: no lookup per vertex drawn, and the vertex cache
 * shares a vertex between its triangles, which drew it 6 times unindexed); the range past the count filled with
 * degenerate triangles (`mc-arena-tail`: what draws an upper bound before the count is read back rasters nothing of
 * it), trimmed to the count once read back (`trimArenaTriangles`). The vertex and triangle order varies between runs
 * (workgroups and cells reserve in the order they run). The count and the arena's free pages are read back
 * afterwards, never awaited before drawing.
 * The pages an extraction expects are reserved beforehand (`reserveVertexArenaPages`: an arena grown, or one added,
 * the device's memory checked before any command uses it); a surface that did not get all its pages is extracted again
 * with its count.
 */

const TableHeader = IsosurfaceTableHeader;
/** Most steps of a quantized position (16 bits per axis), see `iso_vertex_wgsl` */
const QuantizedSteps = 65535;
/**
 * log2 of the page sizes of arenas: small surfaces' (512 vertices, 6 KB) and the others' (`IsosurfacePageSize`, 4 K,
 * 48 KB). A surface takes at least a page of vertices: a small unit's (a 50-atom chain's molecular surface: about
 * 21 KB) in 4 K pages took 96 KB, 10 k of them a GB
 */
export const SmallPageShift = 9;
export const LargePageShift = IsosurfacePageShift;
/** Surfaces expected to have at most these vertices and triangles together take an arena of small pages */
const SmallSurfaceItems = 32 * 1024;
/** Pages of `vertices` vertices at the page size of `pageShift`: the sizes below in vertices */
const pagesOf = (vertices: number, pageShift: number) => Math.ceil(vertices / 2 ** pageShift);
/** Pages of the first arena (256 K vertices, 3 MB; its pages large) */
const InitialPages = pagesOf(256 * 1024, LargePageShift);
/**
 * Bytes of an arena (the first grows to it, others are created with it): a growth copies, the old and the new buffers
 * at once, more arenas copy nothing; larger for a surface that needs more, up to the storage buffer limit
 */
const ArenaBytes = 256 * 1024 * 1024;
/** Free pages kept beyond the estimate of an extraction (64 K vertices, of small pages 8 K) */
const headroomPages = (pageShift: number) => pagesOf(pageShift === SmallPageShift ? 8 * 1024 : 64 * 1024, pageShift);
/**
 * Page ids of a table beyond the estimate (at 4 bytes a page, a table of the arena's pages was 128 KiB per surface at
 * a 2 GiB arena): a surface exceeding them is extracted again with its count (`ArenaExtractionCount.missingPages`)
 */
const TableHeadroom = 2;
/**
 * Triangles of a range beyond the estimate: reserved before the count is known (all of a structure's units at once),
 * trimmed to it after; a surface exceeding them is extracted again with its count
 */
const TriangleHeadroom = 1.5;
/**
 * Triangles (or lines) of a range at least: the upper bound drawn before the count is read back is at least these
 * (`computeArenaIsosurface`), within the range
 */
export const MinTriangleCapacity = 1024;
/**
 * Triangles of a range without an estimate, at most (3 MB; a surface exceeding them extracted again with its count),
 * and a quarter of a storage buffer's at most
 */
const UnestimatedTriangles = 256 * 1024;
/** (64 K vertices, of small pages 8 K) */
const tableSlackPages = (pageShift: number) => pagesOf(pageShift === SmallPageShift ? 8 * 1024 : 64 * 1024, pageShift);
const GrowthFactor = 1.5;
/**
 * Vertices per triangle of an estimate: about 1/2 for a closed surface (Euler), more where the grid's faces cut it and
 * for small surfaces, see `getIsosurfacePages`; as many per line (a vertex on 4 cube faces, a line on one with 2 ends)
 */
const VerticesPerTriangle = 0.6;
/**
 * How long an arena stays without surfaces before it is released: longer than a frame of a trajectory played back,
 * whose surfaces may be created again each frame (the pages of the old ones freed, taken again by the new ones), so
 * that its arenas are kept while playing and released when it stops
 */
const ArenaIdleMs = 3000;
/** The times arenas wait (`ArenaIdleMs`), shorter in a test that waits for them (and set back after it) */
export const ArenaTimes = { idleMs: ArenaIdleMs };

/** Pages of a context's surfaces in one buffer */
export interface VertexArena {
  /**
   * 3 `u32` per vertex (`IsosurfaceVertexBytes`): the position quantized in the surface's box, the normal octahedral
   * and the group (32 bits), see `iso_vertex_wgsl`
   */
  readonly vertices: ValueCell<StorageBuffer>;
  /** log2 of its page size (`SmallPageShift`, `LargePageShift`), written into its surfaces' tables */
  readonly pageShift: number;
  /** the free page stack: its size, then the page ids */
  free: StorageBuffer;
  /**
   * per page its index in its surface's table (the vertices of its page from that index times the page size), written
   * where the page is assigned: a vertex's index in its surface from its slot without the table
   * (`iso_local_index_wgsl`); stale for free pages
   */
  readonly pageIndex: ValueCell<StorageBuffer>;
  /**
   * the page tables of its surfaces, ranges of words (`tableRanges`): one buffer an arena, so that a draw of several
   * surfaces binds one (a merged object's segments); another buffer once grown, as `vertices`
   */
  readonly tables: ValueCell<StorageBuffer>;
  readonly tableRanges: RangeAllocator;
  /**
   * the triangles of its surfaces, ranges of triangles (`triangleRanges`, 3 words a triangle: its vertices' slots; a
   * line's ends in the first 2), an index buffer as well as a storage buffer: one buffer an arena (a merged object's
   * segments drawn from one); another buffer once grown, as `vertices`
   */
  readonly triangles: ValueCell<StorageBuffer>;
  readonly triangleRanges: RangeAllocator;
  /** its surfaces' ranges by their base: the size each was taken at, before its trim to the count (`trimTriangleBuffer`) */
  readonly takenTriangles: Map<number, number>;
  pageCount: number;
  /** the most pages it grows to */
  readonly maxPages: number;
  /** free pages at the last readback */
  freeRead: number;
  /** pages extractions since that readback may take */
  reserved: number;
  /** surfaces with pages here (or about to take them): an arena without any is released, see `ArenaIdleMs` */
  surfaces: number;
  /**
   * objects that bind its buffers apart from a surface's (`holdVertexArena`: a merged object's, whose members may all
   * have moved to another arena until it is updated): an arena held is not released
   */
  holds: number;
  releaseTimer?: ReturnType<typeof setTimeout>;
  /** its triangle buffer made smaller once that long without a range freed (`trimTriangleBuffer`) */
  trimTimer?: ReturnType<typeof setTimeout>;
  readonly owner: VertexArenas;
}

/**
 * Surfaces an update announced before reserving them (`expectVertexArenaSurfaces`), counted by a growth as the queued
 * ones are (`getQueuedDemand`): by page size, the reservations queued so far and their triangles and estimated pages,
 * the surfaces counted so far and their pages
 */
interface ExpectedSurfaces {
  /** announced, not yet queued */
  remaining: number;
  queued: number;
  readonly shifts: Map<
    number,
    { queued: number; triangles: number; estimated: number; counted: number; pages: number }
  >;
}

/** A reservation waiting for its turn (`VertexArenas.queued`) */
interface QueuedReservation {
  readonly size: ArenaSize;
  readonly pageShift: number;
}

interface VertexArenas {
  readonly compute: ComputeContext;
  readonly list: VertexArena[];
  /** an arena could not be grown or created for want of memory, until a surface returns its pages */
  exhausted: boolean;
  /** reservations in turn: one may grow or create an arena, which the next then sees */
  lock: Promise<unknown>;
  /**
   * the reservations waiting for their turn (`lock`), in their order: an arena grown or created for one is sized for
   * those after it too (`getQueuedDemand`), not grown again by each (a merged object's window of surfaces reserves at
   * once: grown step by step, its buffers were allocated about twice and copied each time)
   */
  readonly queued: Set<QueuedReservation>;
  /** the surfaces updates announced (`expectVertexArenaSurfaces`), in their order */
  readonly expected: Set<ExpectedSurfaces>;
  /** called after an arena grew (its buffers replaced), see `onVertexArenaGrow` */
  readonly listeners: Set<() => void>;
}

const contexts = new WeakMap<ComputeContext, VertexArenas>();

/** Pages of a buffer at the storage buffer limit */
function getMaxPages(compute: ComputeContext, pageShift = LargePageShift) {
  return Math.floor(compute.maxStorageBufferSize / getPageByteCount(1, pageShift));
}

function getArenaPages(compute: ComputeContext, pageShift: number) {
  return Math.min(getMaxPages(compute, pageShift), Math.floor(ArenaBytes / getPageByteCount(1, pageShift)));
}

/** Words of an arena's table buffer at first (64 K: 256 KB, about a thousand small surfaces' tables) */
const InitialTableWords = 64 * 1024;
/** Triangles of an arena's triangle buffer at first (64 K: 768 KB) */
const InitialTriangles = 64 * 1024;
/** Bytes of a triangle of the triangle buffer: its 3 vertex slots */
const TriangleBytes = 12;

/** A table buffer, a triangle buffer and their allocators for a new arena */
function createRanges(compute: ComputeContext) {
  return {
    tables: ValueCell.create(compute.createBuffer(InitialTableWords * 4, 'isosurface page tables')),
    tableRanges: createRangeAllocator(InitialTableWords, 1),
    triangles: ValueCell.create(compute.createBuffer(InitialTriangles * TriangleBytes, 'isosurface triangles')),
    triangleRanges: createRangeAllocator(InitialTriangles, 1),
    takenTriangles: new Map<number, number>(),
  };
}

/**
 * The most triangles (or lines) to estimate a surface at: its range, with headroom (`TriangleHeadroom`), half of a
 * storage buffer, the rest other surfaces'; a larger one is extracted again with its count
 */
export function getMaxEstimatedTriangles(compute: { readonly maxStorageBufferSize: number }) {
  return Math.floor(compute.maxStorageBufferSize / TriangleBytes / TriangleHeadroom / 2);
}

/** Triangles of a buffer at the storage buffer limit */
function getMaxTriangles(compute: ComputeContext) {
  return Math.floor(compute.maxStorageBufferSize / TriangleBytes);
}

/**
 * The capacity the triangle buffer of `arena` grows to for a range of `triangles`: doubled, or with `queued` (the
 * triangles of the reservations queued that it is expected to take, `getQueuedDemand`) by them, by `GrowthFactor` at
 * least (a range that did not fit in its free ranges, fragmented by surfaces trimmed to their counts: doubled, a
 * 600 MB buffer grew to 1.2 GB for half of it used)
 */
function getGrownTriangles(compute: ComputeContext, arena: VertexArena, triangles: number, queued?: number) {
  const { capacity } = arena.triangleRanges;
  const grown = queued === undefined ? capacity * 2 : Math.ceil(capacity * GrowthFactor);
  return Math.min(getMaxTriangles(compute), Math.max(grown, capacity + triangles + (queued ?? 0)));
}

/** `arena`'s triangle buffer replaced by `grown` (of `capacity` triangles), its contents copied: the listeners called */
function setTriangleBuffer(arena: VertexArena, grown: StorageBuffer, capacity: number) {
  const old = arena.triangles.ref.value;
  old.copyTo(grown, 0, 0, Math.min(old.byteLength, grown.byteLength));
  // destroyed after the commands recorded with it
  old.destroy();
  if (capacity < arena.triangleRanges.capacity) arena.triangleRanges.shrink(capacity);
  else arena.triangleRanges.grow(capacity);
  ValueCell.update(arena.triangles, grown);
  for (const listener of arena.owner.listeners) listener();
}

/**
 * A triangle buffer of an arena is made smaller where its ranges in use end before this share of it (surfaces let
 * go: levels of detail a view left), to that end and the headroom a growth adds
 */
const TrimTriangleShare = 0.5;
/**
 * Ranges as large as the largest its surfaces took that a triangle buffer made smaller has room for: a surface
 * extracted again takes one beside its own, past the ones it left until those hold it (one would do for the next
 * extraction, not for those after it: the buffer grown and made smaller over and over)
 */
const TrimTriangleRoom = 2;

/**
 * `arena`'s triangle buffer made smaller, to where its last range in use ends and a growth's headroom
 * (`GrowthFactor`, at least `TrimTriangleRoom`), where that is under `TrimTriangleShare` of it: the ranges stay where they are (what draws them
 * reads the buffer again, as after a growth), so what a range at its end holds stays. Not with an extraction pending
 * (its range reserved; its commands recorded with the buffer)
 */
function trimTriangleBuffer(compute: ComputeContext, arena: VertexArena) {
  if (!arena.owner.list.includes(arena) || arena.reserved > 0) return;
  const ranges = arena.triangleRanges;
  let largest = 0;
  for (const taken of arena.takenTriangles.values()) largest = Math.max(largest, taken);
  const room = Math.max(Math.ceil(ranges.end * (GrowthFactor - 1)), largest * TrimTriangleRoom);
  const capacity = Math.max(InitialTriangles, ranges.end + room);
  if (capacity > ranges.capacity * TrimTriangleShare) return;
  setTriangleBuffer(arena, compute.createBuffer(capacity * TriangleBytes, 'isosurface triangles'), capacity);
}

/** A range of `arena`'s triangles was freed: its buffer made smaller once none was for `ArenaIdleMs` */
function scheduleTriangleTrim(compute: ComputeContext, arena: VertexArena) {
  if (arena.triangleRanges.end > arena.triangleRanges.capacity * TrimTriangleShare) return;
  clearTimeout(arena.trimTimer);
  arena.trimTimer = setTimeout(() => {
    arena.trimTimer = undefined;
    // not with an extraction pending: scheduled again where the last returns its reservation (`removeReserved`)
    trimTriangleBuffer(compute, arena);
  }, ArenaTimes.idleMs);
  // not keeping Node (headless rendering, tests) alive: its timers are objects, browsers' numbers
  if (typeof arena.trimTimer === 'object') arena.trimTimer.unref();
}

/**
 * A range of `triangles` in the triangle buffer of `arena`: the buffer grown where none is free and `grow` (the
 * device's memory not checked: `reserveTriangles` grows it before, where it can; not after it could not, a buffer the
 * device has no memory for invalid); else, and at the storage buffer limit, a smaller range (halved until one is free:
 * the surface then exceeds it, drawn incomplete and reported, see `ArenaExtractionCount`)
 */
function allocateTriangles(compute: ComputeContext, arena: VertexArena, triangles: number, grow = true) {
  let base = arena.triangleRanges.allocate(triangles);
  if (base >= 0) return { base, capacity: triangles };
  const capacity = getGrownTriangles(compute, arena, triangles);
  if (grow && capacity > arena.triangleRanges.capacity) {
    setTriangleBuffer(arena, compute.createBuffer(capacity * TriangleBytes, 'isosurface triangles'), capacity);
  }
  for (let size = triangles; size >= 1; size = Math.floor(size / 2)) {
    base = arena.triangleRanges.allocate(size);
    if (base >= 0) return { base, capacity: size };
  }
  throw new Error('isosurface triangles: no range free within the storage buffer limit');
}

/**
 * The largest free range of `arena`'s triangle buffer of at most `triangles` and more than `than` (halved until one is
 * free), not grown; undefined if none
 */
function allocateLargerTriangles(arena: VertexArena, triangles: number, than: number) {
  for (let size = triangles; size > than; size = Math.floor(size / 2)) {
    const base = arena.triangleRanges.allocate(size);
    if (base >= 0) return { base, capacity: size };
  }
}

/**
 * `create` of `most` (what is queued and a growth's share with its own need), where the device has no memory for that of
 * `least`, the need alone: what others may take does not refuse the one asking
 */
async function createOfMost<T>(most: number, least: number, create: (size: number) => Promise<T | undefined>) {
  const made = await create(most);
  if (made || least >= most) return { made, size: most };
  return { made: await create(least), size: least };
}

/** A range of `triangles` in `arena`, its triangle buffer grown if the device has the memory; undefined if not */
async function reserveTriangles(compute: ComputeContext, arena: VertexArena, triangles: number, queued?: () => number) {
  const base = arena.triangleRanges.allocate(triangles);
  if (base >= 0) return { base, capacity: triangles };
  const most = getGrownTriangles(compute, arena, triangles, queued?.());
  if (most <= arena.triangleRanges.capacity) return;
  const least = arena.triangleRanges.capacity + triangles;
  const { made: grown, size: capacity } = await createOfMost(most, least, (size) =>
    compute.tryCreateBuffer(size * TriangleBytes, 'isosurface triangles'),
  );
  if (!grown) return;
  // grown meanwhile (reservations are in turn, extractions not): the larger kept
  if (arena.triangleRanges.capacity >= capacity) grown.destroy();
  else setTriangleBuffer(arena, grown, capacity);
  const grownBase = arena.triangleRanges.allocate(triangles);
  return grownBase >= 0 ? { base: grownBase, capacity: triangles } : undefined;
}

/**
 * Whether `arena` has room for a range of `triangles` (its surface `surface` keeps its own where large enough): a range
 * free in its triangle buffer, or one the buffer can grow to within the storage buffer limit (not the units free in
 * all: at the limit, fragmented, the arena would take it with no range and be taken as exhausted). The triangles of an arena's
 * surfaces take about twice the bytes of their vertices (closed surfaces: twice the triangles), so that its triangle
 * buffer may reach the limit before its vertex pages run out: an arena without the room is full as one without the
 * pages
 */
function hasTriangleRoom(compute: ComputeContext, arena: VertexArena, triangles: number, surface?: ArenaAllocation) {
  if (surface?.arena === arena && surface.triangleCapacity >= triangles) return true;
  const ranges = arena.triangleRanges;
  return ranges.fits(triangles, Math.max(ranges.capacity, getMaxTriangles(compute)));
}

/**
 * Triangles (or lines) of a range for a surface of `size`: with headroom (`TriangleHeadroom`), at least
 * `MinTriangleCapacity`, at most a storage buffer's; without a size the cells' most (`cellItems`), at most
 * `UnestimatedTriangles`
 */
function getTriangleCapacity(compute: ComputeContext, size: ArenaSize | undefined, cellItems = UnestimatedTriangles) {
  const max = getMaxTriangles(compute);
  const unestimated = Math.min(cellItems, UnestimatedTriangles, Math.floor(max / 4));
  const capacity = size ? Math.ceil(size.triangles * TriangleHeadroom) : unestimated;
  return Math.min(max, Math.max(MinTriangleCapacity, capacity));
}

/**
 * A range of `words` in the table buffer of `arena` (grown, its contents copied, where none is free: the listeners of
 * `onVertexArenaGrow` called), its base; its header cleared (no pages, no counts: a range freed by another surface
 * holds that one's, which `mc-arena-allocate` would take for pages of this one and push onto the free stack again)
 */
function allocateTable(compute: ComputeContext, arena: VertexArena, words: number) {
  const base = allocateTableRange(compute, arena, words);
  arena.tables.ref.value.clear(base * 4, TableHeader * 4);
  return base;
}

function allocateTableRange(compute: ComputeContext, arena: VertexArena, words: number) {
  let base = arena.tableRanges.allocate(words);
  if (base >= 0) return base;
  const old = arena.tables.ref.value;
  const capacity = Math.max(arena.tableRanges.capacity * 2, arena.tableRanges.capacity + words);
  const grown = compute.createBuffer(capacity * 4, 'isosurface page tables');
  old.copyTo(grown, 0, 0, old.byteLength);
  // destroyed after the commands recorded with it
  old.destroy();
  arena.tableRanges.grow(capacity);
  ValueCell.update(arena.tables, grown);
  base = arena.tableRanges.allocate(words);
  for (const listener of arena.owner.listeners) listener();
  return base;
}

function getArenas(compute: ComputeContext): VertexArenas {
  let arenas = contexts.get(compute);
  if (!arenas) {
    arenas = {
      compute,
      list: [],
      exhausted: false,
      lock: Promise.resolve(),
      queued: new Set(),
      expected: new Set(),
      listeners: new Set(),
    };
    contexts.set(compute, arenas);
  }
  return arenas;
}

/**
 * A first arena (large pages, small: growing to an arena's size), created without awaiting the device where a surface
 * is placed and there is none (none made yet, or all released idle): not by reading the arenas (their stats, a growth
 * subscription), so that a context whose surfaces all left keeps none, nor one of large pages its small surfaces never
 * use (a reservation makes its arenas itself, of its page size, with the device's memory checked)
 */
function createFirstArena(compute: ComputeContext, arenas: VertexArenas): VertexArena {
  const pages = Math.min(InitialPages, getMaxPages(compute));
  const vertices = compute.createBuffer(getPageByteCount(pages), 'isosurface vertices');
  const free = compute.createBuffer((pages + 1) * 4, 'isosurface free pages');
  pushPages(compute, free, 0, pages);
  const arena: VertexArena = {
    vertices: ValueCell.create(vertices),
    pageShift: LargePageShift,
    free,
    pageIndex: ValueCell.create(compute.createBuffer(pages * 4, 'isosurface page indices')),
    ...createRanges(compute),
    pageCount: pages,
    maxPages: getArenaPages(compute, LargePageShift),
    freeRead: pages,
    reserved: 0,
    surfaces: 0,
    holds: 0,
    owner: arenas,
  };
  arenas.list.push(arena);
  return arena;
}

/**
 * Releases `arena` once it has had no surfaces and no reservations for `ArenaIdleMs`, or keeps it when it has: called
 * whenever either changed
 */
function updateIdle(arena: VertexArena) {
  if (arena.surfaces > 0 || arena.reserved > 0 || arena.holds > 0) {
    clearTimeout(arena.releaseTimer);
    arena.releaseTimer = undefined;
    return;
  }
  if (arena.releaseTimer !== undefined) return;
  arena.releaseTimer = setTimeout(() => {
    arena.releaseTimer = undefined;
    if (arena.surfaces === 0 && arena.reserved === 0 && arena.holds === 0) releaseArena(arena);
  }, ArenaTimes.idleMs);
  // not keeping Node (headless rendering, tests) alive: its timers are objects, browsers' numbers
  if (typeof arena.releaseTimer === 'object') arena.releaseTimer.unref();
}

/**
 * Keeps `arena` from being released while an object binds its buffers apart from its surfaces (a merged object of
 * surfaces drawn from it, whose members may move to another arena before it is updated): the returned function lets it
 * go (once; an arena idle then released after `ArenaIdleMs`)
 */
export function holdVertexArena(arena: VertexArena): () => void {
  arena.holds += 1;
  updateIdle(arena);
  let held = true;
  return () => {
    if (!held) return;
    held = false;
    arena.holds -= 1;
    updateIdle(arena);
  };
}

/** Destroys the buffers of `arena`, which no surface uses (none draws them), and drops it from its context's arenas */
function releaseArena(arena: VertexArena) {
  const { list } = arena.owner;
  const index = list.indexOf(arena);
  if (index < 0) return;
  list.splice(index, 1);
  clearTimeout(arena.trimTimer);
  arena.trimTimer = undefined;
  // destroyed after the commands recorded with them
  arena.vertices.ref.value.destroy();
  arena.free.destroy();
  arena.pageIndex.ref.value.destroy();
  arena.tables.ref.value.destroy();
  arena.triangles.ref.value.destroy();
  arena.owner.exhausted = false;
}

function addReserved(arena: VertexArena, pages: number) {
  arena.reserved += pages;
  updateIdle(arena);
}

function removeReserved(arena: VertexArena, pages: number) {
  arena.reserved -= pages;
  // the triangles' trim, if it came due with an extraction pending: its count may fill its range, none freed after it
  if (arena.reserved === 0 && arena.trimTimer === undefined) scheduleTriangleTrim(arena.owner.compute, arena);
  updateIdle(arena);
}

/** `surface` (new, or moving) into `arena`, out of its previous one */
function setArena(surface: { arena?: VertexArena }, arena: VertexArena) {
  if (surface.arena === arena) return;
  if (surface.arena) {
    surface.arena.surfaces -= 1;
    updateIdle(surface.arena);
  }
  surface.arena = arena;
  arena.surfaces += 1;
  updateIdle(arena);
}

/**
 * Releases the arenas of `compute` without surfaces or reservations now, not once idle for `ArenaIdleMs`: what a
 * benchmark does between builds, so that the next pays for its arenas as a first one does (the first arena created
 * again by the next use)
 */
export function releaseIdleVertexArenas(compute: ComputeContext) {
  for (const arena of [...getArenas(compute).list]) {
    if (arena.surfaces > 0 || arena.reserved > 0 || arena.holds > 0) continue;
    clearTimeout(arena.releaseTimer);
    arena.releaseTimer = undefined;
    releaseArena(arena);
  }
}

/** The vertex arenas of `compute`: none before a surface is placed (`createFirstArena`), or once all were released */
export function getVertexArenas(compute: ComputeContext): readonly VertexArena[] {
  return getArenas(compute).list;
}

/** Free pages to expect: at the last readback, minus those reserved since */
export function getAvailablePages(arena: VertexArena) {
  return arena.freeRead - arena.reserved;
}

function pushPages(compute: ComputeContext, free: StorageBuffer, first: number, count: number) {
  const kernel = compute.createKernel(McArenaPushKernel, McArenaPushSchema, {
    uFirst: ValueCell.create(first),
    uCount: ValueCell.create(count),
    free: ValueCell.create(free),
  });
  compute.beginComputePass({ label: 'isosurface arena pages' });
  kernel.dispatch(1);
  compute.endComputePass();
  kernel.destroy();
}

/** The page buffers of an arena of `pages` (of `pageShift`), or none when the device ran out of memory */
async function createArenaBuffers(compute: ComputeContext, pages: number, pageShift: number) {
  // one out-of-memory check for the three (awaited once)
  const buffers = await compute.tryCreateBuffers([
    { byteLength: getPageByteCount(pages, pageShift), label: 'isosurface vertices' },
    { byteLength: (pages + 1) * 4, label: 'isosurface free pages' },
    { byteLength: pages * 4, label: 'isosurface page indices' },
  ]);
  if (!buffers) return;
  const [vertices, free, pageIndex] = buffers;
  return { vertices, free, pageIndex };
}

/**
 * Grows `arena` by at least `pages` (by `GrowthFactor` at least, up to its `maxPages`, to them where the next growth
 * would reach them), by `own` alone where the device has no memory for that: new buffers with the contents of the old
 * ones (page ids stay valid), the new pages pushed onto the free stack; returns whether it grew (not at its most pages,
 * the memory there)
 */
export async function growVertexArena(compute: ComputeContext, arena: VertexArena, pages: number, own = pages) {
  const old = arena.pageCount;
  let most = Math.min(arena.maxPages, Math.max(Math.ceil(old * GrowthFactor), old + pages));
  // its most where the next growth would reach it: not grown again for a few pages (its buffers allocated and copied)
  if (most * GrowthFactor >= arena.maxPages) most = arena.maxPages;
  if (most <= old) return false;
  const { made: buffers, size: count } = await createOfMost(most, old + Math.max(1, own), (size) =>
    createArenaBuffers(compute, size, arena.pageShift),
  );
  if (!buffers) return false;
  // grown meanwhile (callers reserve in turn, see `reserveVertexArenaPages`): kept as it is
  if (arena.pageCount !== old) {
    buffers.vertices.destroy();
    buffers.free.destroy();
    buffers.pageIndex.destroy();
    return true;
  }
  const { vertices, free, pageIndex } = buffers;
  arena.vertices.ref.value.copyTo(vertices);
  arena.free.copyTo(free);
  arena.pageIndex.ref.value.copyTo(pageIndex);
  pushPages(compute, free, old, count - old);
  // destroyed after the commands recorded with them
  arena.vertices.ref.value.destroy();
  arena.free.destroy();
  arena.pageIndex.ref.value.destroy();
  ValueCell.update(arena.vertices, vertices);
  ValueCell.update(arena.pageIndex, pageIndex);
  arena.free = free;
  arena.pageCount = count;
  arena.freeRead += count - old;
  for (const listener of getArenas(compute).listeners) listener();
  return true;
}

/**
 * An arena of `pages` (of `pageShift`) added to the arenas of `compute`, if the device has the memory; growing to
 * `maxPages`
 */
async function addVertexArena(compute: ComputeContext, pages: number, pageShift: number, maxPages = pages) {
  const buffers = await createArenaBuffers(compute, pages, pageShift);
  if (!buffers) return;
  pushPages(compute, buffers.free, 0, pages);
  const arenas = getArenas(compute);
  const arena: VertexArena = {
    vertices: ValueCell.create(buffers.vertices),
    pageShift,
    free: buffers.free,
    pageIndex: ValueCell.create(buffers.pageIndex),
    ...createRanges(compute),
    pageCount: pages,
    maxPages: Math.max(pages, maxPages),
    freeRead: pages,
    reserved: 0,
    surfaces: 0,
    holds: 0,
    owner: arenas,
  };
  arenas.list.push(arena);
  // reserved by the caller right after, see `reserveVertexArenaPages`
  return arena;
}

/**
 * Pages of an arena for a surface, reserved (`VertexArena.reserved`) until the extraction's count is read back, and
 * the range of its triangles where it needs another (taken by the extraction, else freed with the reservation)
 */
export interface VertexArenaReservation {
  readonly arena: VertexArena;
  readonly pages: number;
  /** whether `arena` is expected to have them; else the most it could give (the memory, or a surface of more pages than a storage buffer holds) */
  readonly fits: boolean;
  triangles?: { readonly base: number; readonly capacity: number };
}

/** The vertices and triangles (lines in their slots) of a surface, as an arena counts them */
export interface ArenaSize {
  readonly vertices: number;
  readonly triangles: number;
}

/** Vertex pages of `size` at the page size of `pageShift` (its triangles a range of the triangle buffer) */
export function getArenaSizePages(size: ArenaSize, pageShift = LargePageShift) {
  const vertexPages = pagesOf(size.vertices, pageShift);
  return { vertexPages, pages: vertexPages };
}

/** The page size of the arena a surface of `size` takes: small pages for a small surface (`SmallSurfaceItems`) */
export function getArenaPageShift(size: ArenaSize) {
  return size.vertices + size.triangles <= SmallSurfaceItems ? SmallPageShift : LargePageShift;
}

/**
 * The arena for a surface of `size` (`surface`, if given, moves only when its arena can't take it, or its page size is
 * another): of the page size for its size (`getArenaPageShift`, or `pageShift`), one with the free pages, else grown,
 * else a new one (created with the device's memory checked, so no command uses a buffer that failed); else any arena
 * with the room; pages beyond the surface's current ones reserved, see `extractArenaIsosurface`. `stay`: `surface`
 * kept in its arena where no arena has the room (not moved for the most another gives): an extraction again after its
 * visual's update, which regroups a merged object's members by arena, has ended (a member moved draws none until
 * another update), for a part of the surface
 */
export function reserveVertexArenaPages(
  compute: ComputeContext,
  size: ArenaSize,
  surface?: ArenaAllocation,
  // a surface's own page size: it stays in its arena where that can grow (a merged object binds one arena's buffers),
  // moving only where it can't
  pageShift = surface ? surface.arena.pageShift : getArenaPageShift(size),
  stay = false,
  /**
   * a first extraction's arena where it has the room or can grow to it, whatever the size's pages: a surface drawn
   * with others of one arena (a target's levels drawn by one member of a merged object); else as without
   */
  beside?: VertexArena,
) {
  const arenas = getArenas(compute);
  if (beside && !surface && arenas.list.includes(beside)) pageShift = beside.pageShift;
  else beside = undefined;
  const queued: QueuedReservation = { size, pageShift };
  arenas.queued.add(queued);
  if (!surface) takeExpected(compute, arenas, size, pageShift);
  const run = arenas.lock.then(() => {
    arenas.queued.delete(queued);
    return reserve(compute, arenas, size, pageShift, surface, stay, beside);
  });
  arenas.lock = run.catch(() => {});
  return run;
}

async function reserve(
  compute: ComputeContext,
  arenas: VertexArenas,
  size: ArenaSize,
  pageShift: number,
  surface?: ArenaAllocation,
  stay = false,
  beside?: VertexArena,
): Promise<VertexArenaReservation> {
  // in each arena's own pages
  const pagesIn = (arena: VertexArena) => getArenaSizePages(size, arena.pageShift).pages;
  const needed = (arena: VertexArena) => Math.max(0, pagesIn(arena) - (surface?.arena === arena ? surface.pages : 0));
  const headroom = (arena: VertexArena) => headroomPages(arena.pageShift);
  const triangles = getTriangleCapacity(compute, size);
  const triangleRoom = (arena: VertexArena) => hasTriangleRoom(compute, arena, triangles, surface);
  const fits = (arena: VertexArena) =>
    getAvailablePages(arena) >= needed(arena) + headroom(arena) && triangleRoom(arena);
  const take = async (arena: VertexArena, fit: boolean): Promise<VertexArenaReservation> => {
    const reserved = needed(arena);
    addReserved(arena, reserved);
    // its range kept where it has the room
    if (surface?.arena === arena && surface.triangleCapacity >= triangles) return { arena, pages: reserved, fits: fit };
    // grown for the queued surfaces' triangles too that the arena's pages are expected to take
    const queued = () => {
      const room = arena.maxPages - (arena.pageCount - getAvailablePages(arena)) - reserved;
      return getQueuedDemand(compute, arenas, arena.pageShift, Math.max(0, room)).triangles;
    };
    const range = await reserveTriangles(compute, arena, triangles, queued);
    if (!range) arenas.exhausted = true;
    return { arena, pages: reserved, fits: fit && !!range, triangles: range };
  };
  // the pages missing for it and, as many as the arena can take, for the queued surfaces: grown once for them, not again
  // by each
  const grow = (arena: VertexArena) => {
    const own = needed(arena) + headroom(arena);
    const room = arena.maxPages - (arena.pageCount - getAvailablePages(arena)) - own;
    const missing = own - getAvailablePages(arena);
    const queued = getQueuedDemand(compute, arenas, arena.pageShift, room).pages;
    return growVertexArena(compute, arena, missing + queued, missing);
  };
  // of its page size: its own arena, any with the free pages, one grown, a new one
  const all = surface ? [surface.arena, ...arenas.list.filter((a) => a !== surface.arena)] : arenas.list;
  const ordered = all.filter((a) => a.pageShift === pageShift);
  // `beside` first, grown for it before another is taken
  if (beside && ordered.includes(beside)) {
    if (fits(beside)) return take(beside, true);
    if (
      triangleRoom(beside) &&
      beside.pageCount < beside.maxPages &&
      beside.maxPages >= needed(beside) + headroom(beside) &&
      (await grow(beside)) &&
      fits(beside)
    ) {
      return take(beside, true);
    }
    // a size of other pages than its own in an arena of its own pages, as without
    const shift = getArenaPageShift(size);
    if (shift !== pageShift) return reserve(compute, arenas, size, shift);
  }
  for (const arena of ordered) if (fits(arena)) return take(arena, true);
  for (const arena of ordered) {
    // more pages don't give it the triangles' room
    if (!triangleRoom(arena)) continue;
    if (arena.pageCount >= arena.maxPages || arena.maxPages < needed(arena) + headroom(arena)) continue;
    if (await grow(arena)) {
      if (fits(arena)) return take(arena, true);
    } else {
      arenas.exhausted = true;
    }
  }
  const pages = getArenaSizePages(size, pageShift).pages;
  const extra = headroomPages(pageShift);
  if (!arenas.exhausted && pages + extra <= getMaxPages(compute, pageShift)) {
    // the first of its page size small (as the first arena), growing to an arena's size; others at that size
    const arenaPages = getArenaPages(compute, pageShift);
    // (the first sized for the queued surfaces too, as many as it can take)
    const queued = getQueuedDemand(compute, arenas, pageShift, arenaPages - pages - extra).pages;
    const least = Math.max(pagesOf(256 * 1024, pageShift), pages + extra);
    const initial = ordered.length === 0 ? Math.min(arenaPages, Math.max(least, pages + extra + queued)) : arenaPages;
    const { made: added } = await createOfMost(Math.max(initial, pages + extra), least, (size) =>
      addVertexArena(compute, size, pageShift, arenaPages),
    );
    if (added) return take(added, true);
    arenas.exhausted = true;
  }
  // an arena of the other page size with the room, else the most the arenas give (its own arena when it has the most;
  // staying, its own)
  for (const arena of all) if (fits(arena)) return take(arena, true);
  if (stay && surface) return take(surface.arena, false);
  // none made (the device without the memory for one): a first one, unchecked, as a placement without a reservation
  if (all.length === 0) return take(createFirstArena(compute, arenas), false);
  let best = all[0];
  for (const arena of all) if (getAvailablePages(arena) > getAvailablePages(best)) best = arena;
  return take(best, false);
}

/**
 * Whether `arena` has the room `reserveVertexArenaPages` asks of one for a new surface of `vertices` and a range of
 * `triangles`, or can grow to it (what is queued not counted, nor whether the device has the memory)
 */
export function hasVertexArenaRoom(compute: ComputeContext, arena: VertexArena, vertices: number, triangles: number) {
  if (!getArenas(compute).list.includes(arena)) return false;
  const pages = pagesOf(vertices, arena.pageShift) + headroomPages(arena.pageShift);
  const free = getAvailablePages(arena) + Math.max(0, arena.maxPages - arena.pageCount);
  return free >= pages && hasTriangleRoom(compute, arena, triangles);
}

/**
 * The pages and triangles of the reservations queued (`VertexArenas.queued`) of `pageShift`, in their order, as many as
 * fit in `room` pages: those an arena of that room is expected to take after the one reserving (the headroom of a
 * reservation, `headroomPages`, a margin of each in turn, not added up)
 */
function getQueuedDemand(compute: ComputeContext, arenas: VertexArenas, pageShift: number, room: number) {
  let pages = 0;
  let triangles = 0;
  for (const { size, pageShift: shift } of arenas.queued) {
    if (shift !== pageShift) continue;
    const p = getArenaSizePages(size, pageShift).pages;
    if (pages + p > room) break;
    pages += p;
    triangles += getTriangleCapacity(compute, size);
  }
  for (const expected of arenas.expected) {
    const shift = expected.shifts.get(pageShift);
    if (!shift || expected.remaining === 0) continue;
    // the remaining surfaces of this page size as the queued ones' share, of their size: their triangles as reserved,
    // their pages as counted (until counts are back, none: an arena's free pages hold the reservations' estimates until
    // their counts, the ones past them reused), estimated to fit them in `room`
    const surfaces = (expected.remaining * shift.queued) / expected.queued;
    const perSurface = shift.counted > 0 ? shift.pages / shift.counted : shift.estimated / shift.queued;
    const wanted = surfaces * perSurface;
    const fit = wanted > 0 ? Math.min(1, Math.max(0, room - pages) / wanted) : 1;
    if (shift.counted > 0) pages += Math.ceil(wanted * fit);
    triangles += Math.ceil((surfaces * fit * shift.triangles) / shift.queued);
  }
  return { pages, triangles };
}

/**
 * Announces `count` surfaces about to be reserved (an update's new surfaces, reserved a window at a time): a growth
 * sized for them too, by the reservations and counts of those before (`getQueuedDemand`), not grown again by each
 * window (a merged object of 10 k chains: its arena allocated and copied six times). Returns the release (the update
 * ended or cancelled: what is left dropped)
 */
export function expectVertexArenaSurfaces(compute: ComputeContext, count: number) {
  const arenas = getArenas(compute);
  const expected: ExpectedSurfaces = { remaining: count, queued: 0, shifts: new Map() };
  if (count > 0) arenas.expected.add(expected);
  return () => {
    arenas.expected.delete(expected);
  };
}

/** A reservation of `size` (of `pageShift`) taken off the first surfaces announced with any left */
function takeExpected(compute: ComputeContext, arenas: VertexArenas, size: ArenaSize, pageShift: number) {
  for (const expected of arenas.expected) {
    if (expected.remaining === 0) continue;
    expected.remaining -= 1;
    expected.queued += 1;
    let shift = expected.shifts.get(pageShift);
    if (!shift)
      expected.shifts.set(pageShift, (shift = { queued: 0, triangles: 0, estimated: 0, counted: 0, pages: 0 }));
    shift.queued += 1;
    shift.triangles += getTriangleCapacity(compute, size);
    shift.estimated += getArenaSizePages(size, pageShift).pages;
    return;
  }
}

/** The pages a surface of `pageShift` took, counted for the first surfaces announced with counts to come */
function countExpected(arenas: VertexArenas, pageShift: number, pages: number) {
  for (const expected of arenas.expected) {
    const shift = expected.shifts.get(pageShift);
    if (!shift || shift.counted >= shift.queued) continue;
    shift.counted += 1;
    shift.pages += pages;
    return;
  }
}

/** Returns the pages of `reservation` (an extraction that did not take place), and its range of triangles */
export function releaseVertexArenaPages(reservation: VertexArenaReservation) {
  removeReserved(reservation.arena, reservation.pages);
  const range = reservation.triangles;
  if (!range) return;
  reservation.triangles = undefined;
  reservation.arena.triangleRanges.free(range.base, range.capacity);
  scheduleTriangleTrim(reservation.arena.owner.compute, reservation.arena);
}

/** Whether the arenas of `compute` ran out of memory (an arena not grown or created, see `reserveVertexArenaPages`) */
export function isVertexArenaExhausted(compute: ComputeContext) {
  return !!contexts.get(compute)?.exhausted;
}

/** Calls `listener` whenever an arena of `compute` grew (e.g. to bind its new buffers); returns the unsubscribe */
export function onVertexArenaGrow(compute: ComputeContext, listener: () => void) {
  const { listeners } = getArenas(compute);
  listeners.add(listener);
  return () => {
    listeners.delete(listener);
  };
}

/**
 * Without a reservation: the surface's arena, else the first with the free pages and the room for `triangles` (of the
 * page size for `size` first), else the one with the most free pages
 */
function pickArena(
  compute: ComputeContext,
  arenas: VertexArenas,
  size: ArenaSize | undefined,
  triangles: number,
  surface?: ArenaAllocation,
) {
  if (surface) return surface.arena;
  if (arenas.list.length === 0) return createFirstArena(compute, arenas);
  const shift = size ? getArenaPageShift(size) : LargePageShift;
  const room = (arena: VertexArena) =>
    getAvailablePages(arena) >=
      (size ? getArenaSizePages(size, arena.pageShift).pages : 0) + headroomPages(arena.pageShift) &&
    hasTriangleRoom(compute, arena, triangles);
  for (const arena of arenas.list) if (arena.pageShift === shift && room(arena)) return arena;
  let best = arenas.list[0];
  for (const arena of arenas.list) {
    if (room(arena)) return arena;
    if (getAvailablePages(arena) > getAvailablePages(best)) best = arena;
  }
  return best;
}

/** A surface in an arena: its page table and draw arguments */
export interface ArenaAllocation {
  /** the arena of its pages; changed by an extraction with a reservation of another (its pages moved there) */
  arena: VertexArena;
  /**
   * its page table, a range of its arena's table buffer (`VertexArena.tables`) at `tableBase`, of `tableWords`: the
   * counts and the box of the positions (`TableHeader` words), then the ids of the vertex pages
   */
  readonly table: StorageBuffer;
  tableBase: number;
  tableWords: number;
  /** vertex pages of the table */
  vertexCapacity: number;
  /**
   * vertex pages of the data by its vertices (`ArenaSurface.vertexCapacity`): its estimate's (the table's beyond them
   * only room for a count above it), the count's once read back larger (`fitArenaDataPages`); at most the table's
   */
  dataPages: number;
  /** its triangles, a range of its arena's triangle buffer (`VertexArena.triangles`): its first and its capacity */
  triangleBase: number;
  triangleCapacity: number;
  /**
   * table and triangle ranges the surface grew out of (or of an arena it moved from): what draws the surface may still
   * read one, freed when it binds the current ones (`releaseRetiredTables`)
   */
  readonly retired: { readonly ranges: RangeAllocator; readonly base: number; readonly size: number }[];
  /** its draw arguments: of triangles indexed (5 words), of lines unindexed (4) */
  readonly drawArgs: StorageBuffer;
  /** vertex pages of the surface at its last readback */
  pages: number;
  /** its extraction's kernels, bound to its table and draw arguments: kept between extractions (a trajectory's frames) */
  readonly kernels: KeptKernels;
}

/**
 * An expected size of an isosurface: its count (3 per triangle, 6 per line, the vertices drawn), with the vertices of the
 * indexed surface when known (e.g. read back), else about `VerticesPerTriangle` a triangle
 */
export type IsosurfaceEstimate = number | { readonly count: number; readonly vertices: number };

/** The vertices and triangles of a surface of `estimate` (`ArenaSize`) */
export function getIsosurfaceSize(
  estimate: IsosurfaceEstimate,
  primitive: IsosurfacePrimitive = 'triangles',
): ArenaSize {
  const count = typeof estimate === 'number' ? estimate : estimate.count;
  // lines in the triangles' slots
  const triangles = Math.ceil(count / getPrimitiveVertices(primitive));
  const vertices = typeof estimate === 'number' ? Math.ceil(triangles * VerticesPerTriangle) : estimate.vertices;
  return { vertices, triangles };
}

/** The vertex pages of a surface of `estimate`, at the page size of `pageShift` */
export function getIsosurfacePages(
  estimate: IsosurfaceEstimate,
  primitive: IsosurfacePrimitive = 'triangles',
  pageShift = LargePageShift,
) {
  return getArenaSizePages(getIsosurfaceSize(estimate, primitive), pageShift);
}

/**
 * Grows the data pages of `surface` (`ArenaAllocation.dataPages`) to its `pages` read back, within its table: whether
 * they grew (its data by vertex then sized again and sampled again)
 */
export function fitArenaDataPages(surface: ArenaAllocation, pages: number) {
  const fitted = Math.min(surface.vertexCapacity, pages);
  if (fitted <= surface.dataPages) return false;
  surface.dataPages = fitted;
  return true;
}

/** Frees the table and triangle ranges `surface` grew out of, once what draws it binds the current ones */
export function releaseRetiredTables(surface: ArenaAllocation) {
  if (surface.retired.length === 0) return;
  const { owner } = surface.arena;
  for (const { ranges, base, size } of surface.retired) {
    ranges.free(base, size);
    // (of the arena it left, where it moved)
    const arena = owner.list.find((a) => a.triangleRanges === ranges);
    if (arena) scheduleTriangleTrim(owner.compute, arena);
  }
  surface.retired.length = 0;
}

/**
 * The range of `surface`'s triangles trimmed to its first `triangles` (its count read back: what draws it draws no
 * more), the rest freed for other surfaces
 */
export function trimArenaTriangles(surface: ArenaAllocation, triangles: number) {
  const keep = Math.max(1, Math.min(surface.triangleCapacity, triangles));
  if (keep >= surface.triangleCapacity) return;
  surface.arena.triangleRanges.free(surface.triangleBase + keep, surface.triangleCapacity - keep);
  surface.triangleCapacity = keep;
  scheduleTriangleTrim(surface.arena.owner.compute, surface.arena);
}

/** Bytes of a surface's range of triangles (or lines) */
export function getTriangleByteCount(surface: ArenaAllocation) {
  return surface.triangleCapacity * TriangleBytes;
}

/** The state of a surface after an extraction, read back */
export interface ArenaExtractionCount {
  /** the count of the surface, 3 per triangle or 6 per line (more than drawn when it did not get the pages it needed) */
  readonly count: number;
  /** the vertices of the indexed surface */
  readonly vertices: number;
  readonly drawn: number;
  /** of vertices */
  readonly pages: number;
  /** pages missing (and the triangles beyond the range, in pages), 0 if the surface got all it needed */
  readonly missingPages: number;
  /** bytes of a page of its arena (`missingPages` and `pages` in them) */
  readonly pageBytes: number;
  /**
   * pages were missing because the arena's free pages ran out, or triangles because its triangle buffer did (else the
   * table or the range was too small for the count)
   */
  readonly arenaFull: boolean;
  /** the input was incomplete (e.g. a field short of its storage, which knows the size it needs now): extract again */
  readonly inputIncomplete?: boolean;
}

export interface ArenaExtractionResult {
  readonly surface: ArenaAllocation;
  readonly drawIndirect: DrawIndirect;
  /** the state after the extraction, read back (not needed to draw it) */
  readonly count: Promise<ArenaExtractionCount>;
  /** `alsoRead`'s bytes, read back with the count */
  readonly alsoRead?: Promise<ArrayBuffer>;
}

/** Words of a table of `vertexPages` */
const getTableWords = (vertexPages: number) => TableHeader + vertexPages;

/** A surface placed for an extraction (`placeArenaSurface`) */
interface PlacedSurface {
  readonly surface: ArenaAllocation;
  /** its arena as extracted */
  readonly arena: VertexArena;
  /** pages reserved for it until its count is read back */
  readonly reserve: number;
  /** the triangles asked for (its range smaller where its arena's triangle buffer is at the storage buffer limit) */
  readonly triangleCapacity: number;
  readonly primitive: IsosurfacePrimitive;
  /** its table's vertex pages and its range's triangles as extracted (a later extraction may change them) */
  readonly vertexPageCapacity: number;
  readonly extractedTriangles: number;
  /** its arena's pages as extracted: those a growth added since are free beyond the count its readback copied */
  readonly arenaPages: number;
}

/**
 * `surface` (or a new one) placed for an extraction of a grid of `gridDim`: its arena (the reservation's, else its
 * own or one with the free pages), its table and its range of triangles for `estimate`, the pages reserved without a
 * reservation (see `extractArenaIsosurface`)
 */
function placeArenaSurface(
  compute: ComputeContext,
  gridDim: Vec3,
  primitive: IsosurfacePrimitive,
  surface?: ArenaAllocation,
  estimate?: IsosurfaceEstimate,
  reservation?: VertexArenaReservation,
): PlacedSurface {
  const arenas = getArenas(compute);
  const size = estimate !== undefined ? getIsosurfaceSize(estimate, primitive) : undefined;
  // a reservation of no pages doesn't hold its arena, which may have been released
  const reserved = reservation && arenas.list.includes(reservation.arena) ? reservation : undefined;
  const [dx, dy, dz] = gridDim;
  // without an estimate: the cells' most (5 triangles a cell, 16 lines), at most `UnestimatedTriangles`
  const cells = Math.max(0, dx - 1) * Math.max(0, dy - 1) * Math.max(0, dz - 1);
  const triangleCapacity = getTriangleCapacity(compute, size, cells * (primitive === 'lines' ? 16 : 5));
  const arena = reserved?.arena ?? pickArena(compute, arenas, size, triangleCapacity, surface);
  const { pageShift } = arena;
  // in the arena's pages
  const expected = size && getArenaSizePages(size, pageShift);
  const estimatePages = expected?.pages ?? 0;
  // the arena it leaves: its table there retired (a table is of its arena's table buffer)
  const left = surface && surface.arena !== arena ? surface.arena : undefined;
  // the reservation's range (another, for the room it needs), else one taken now
  const reservedTriangles = reserved?.triangles;
  if (reserved) reserved.triangles = undefined;
  // a reservation without a range: the triangle buffer could not grow (no memory), not grown here unchecked
  const short = !!reserved && !reservedTriangles;
  const takeTriangles = () => reservedTriangles ?? allocateTriangles(compute, arena, triangleCapacity, !short);
  // taken before anything else changes: where none is free within the storage buffer limit (`allocateTriangles`
  // throws), the surface and the arenas' counts are left as they were. Short of a range (the buffer not grown): the
  // largest free one larger than its own, else its own kept, drawn as far as it holds
  const triangles = !surface
    ? takeTriangles()
    : left || surface.triangleCapacity < triangleCapacity || reservedTriangles
      ? short && !left
        ? allocateLargerTriangles(arena, triangleCapacity, surface.triangleCapacity)
        : takeTriangles()
      : undefined;
  let reserve = reserved?.pages ?? 0;
  if (!reserved) {
    reserve = Math.max(0, estimatePages - (surface?.arena === arena ? surface.pages : 0));
    addReserved(arena, reserve);
  }
  if (surface && left) {
    // its pages returned to its arena, taken from the new one by `mc-arena-allocate`
    freePages(compute, surface);
    setArena(surface, arena);
  }

  const capacity = (pages: number) => Math.min(arena.maxPages, pages * TableHeadroom + tableSlackPages(pageShift));
  const vertexCapacity = expected ? capacity(expected.vertexPages) : arena.pageCount;
  const tableWords = getTableWords(vertexCapacity);
  if (!surface) {
    surface = {
      arena,
      get table() {
        return this.arena.tables.ref.value;
      },
      tableBase: allocateTable(compute, arena, tableWords),
      tableWords,
      vertexCapacity,
      dataPages: vertexCapacity,
      triangleBase: triangles!.base,
      triangleCapacity: triangles!.capacity,
      retired: [],
      drawArgs: compute.createBuffer(20, 'isosurface draw arguments'),
      pages: 0,
      kernels: new KeptKernels(),
    };
    arena.surfaces += 1;
    updateIdle(arena);
  } else {
    if (left || surface.vertexCapacity < vertexCapacity) {
      // the page ids at other offsets of a new table: the pages returned (in queue order, before they are taken
      // again), not copied (a surface moved: returned to the arena it left)
      // (in its arena: its reservation the pages beyond its own, which the extraction takes again)
      if (!left) freePages(compute, surface, false);
      // what draws the surface reads the old table until it rebinds (e.g. a re-extraction after the arena grew)
      const ranges = (left ?? arena).tableRanges;
      surface.retired.push({ ranges, base: surface.tableBase, size: surface.tableWords });
      surface.tableBase = allocateTable(compute, arena, tableWords);
      surface.tableWords = tableWords;
      surface.vertexCapacity = vertexCapacity;
    }
    if (triangles) {
      // another range: the old one drawn until what draws the surface rebinds
      const { triangleRanges: ranges, takenTriangles } = left ?? arena;
      takenTriangles.delete(surface.triangleBase);
      surface.retired.push({ ranges, base: surface.triangleBase, size: surface.triangleCapacity });
      surface.triangleBase = triangles.base;
      surface.triangleCapacity = triangles.capacity;
    }
  }
  if (triangles) arena.takenTriangles.set(triangles.base, triangles.capacity);
  // a vertex's index in the surface is its index in the extraction (its page's in the table): the data spans the pages
  // the vertices take, not the table's room beyond them
  surface.dataPages = expected
    ? Math.min(surface.vertexCapacity, Math.max(1, expected.vertexPages))
    : surface.vertexCapacity;
  return {
    surface,
    arena,
    reserve,
    triangleCapacity,
    primitive,
    vertexPageCapacity: surface.vertexCapacity,
    extractedTriangles: surface.triangleCapacity,
    arenaPages: arena.pageCount,
  };
}

/**
 * The box the positions of a grid of `gridDim` are quantized in (of the grid's vertices, as
 * `TextureMesh.getGridVertexBox`): its min, its extent per step and the steps per unit
 */
function getQuantizationBox(gridDim: Vec3, transform: Mat4) {
  const [dx, dy, dz] = gridDim;
  const box = Box3D.create(Vec3.create(0, 0, 0), Vec3.create(dx - 1, dy - 1, dz - 1));
  Box3D.transform(box, box, transform);
  const boxSize = Box3D.size(Vec3(), box);
  const step = Vec3.scale(Vec3(), boxSize, 1 / QuantizedSteps);
  const toSteps = (size: number) => (size > 0 ? QuantizedSteps / size : 0);
  const scale = Vec3.create(toSteps(boxSize[0]), toSteps(boxSize[1]), toSteps(boxSize[2]));
  return { min: box.min, step, scale };
}

/**
 * The state of `placed` after its extraction, from its table's `header` and its arena's free pages (`free`) read
 * back: the pages reserved for it returned
 */
function readExtractionCount(placed: PlacedSurface, header: Uint32Array, free: number): ArenaExtractionCount {
  const { surface, arena, reserve, triangleCapacity, primitive, vertexPageCapacity, extractedTriangles, arenaPages } =
    placed;
  const { pageShift } = arena;
  const [vertices, vertexPages, status, drawn] = header;
  const triangles = header[10];
  // with the pages a growth added after its commands (`growVertexArena`), not in the count they copied
  arena.freeRead = free + arena.pageCount - arenaPages;
  removeReserved(arena, reserve);
  // its pages in the arena it was extracted into: not where it moved since (that arena's count its own extraction's)
  if (surface.arena === arena) surface.pages = vertexPages;
  const neededVertices = getPageCount(vertices, pageShift);
  // the triangles beyond the range, in pages (of vertices: as many bytes)
  const beyond = getPageCount(Math.max(0, triangles - extractedTriangles), pageShift);
  const missing = neededVertices - vertexPages + beyond;
  // a range smaller than asked for: its arena's triangle buffer at the storage buffer limit (`allocateTriangles`)
  const shortRange = extractedTriangles < triangleCapacity;
  countExpected(arena.owner, pageShift, vertexPages);
  return {
    count: triangles * getPrimitiveVertices(primitive),
    vertices,
    drawn,
    pages: vertexPages,
    missingPages: status ? Math.max(1, missing) : 0,
    pageBytes: getPageByteCount(1, pageShift),
    arenaFull:
      !!status &&
      (vertexPages < Math.min(neededVertices, vertexPageCapacity) || (shortRange && triangles > extractedTriangles)),
  };
}

/**
 * Extracts the isosurface of `input` into an arena (`surface` reuses its pages and draw arguments): into the arena of
 * `reservation` (`reserveVertexArenaPages`, awaited before, so that this records its commands without awaiting),
 * else the surface's own or one with the free pages; `estimate`, the expected size, sizes the page table (without it,
 * the table spans the arena's pages for either) and the pages reserved without a reservation; `primitive` the
 * triangles, or the lines of the lines marching cubes (`IsosurfacePrimitive`)
 */
export async function extractArenaIsosurface(
  compute: ComputeContext,
  input: IsosurfaceInput,
  gridDim: Vec3,
  isoValue: number,
  transform: Mat4,
  invert: boolean,
  surface?: ArenaAllocation,
  estimate?: IsosurfaceEstimate,
  /** times the extraction's passes (timing mode) */
  timer?: GraphicsTimer,
  reservation?: VertexArenaReservation,
  primitive: IsosurfacePrimitive = 'triangles',
  /** bytes of another buffer (from `byteOffset`) read back with the count (one map, not two): e.g. a field's check */
  alsoRead?: { readonly buffer: StorageBuffer; readonly byteLength: number; readonly byteOffset?: number },
): Promise<ArenaExtractionResult> {
  // compiled in the background, not blocking the queue at the first dispatch; awaited only when not ready, the
  // extraction then records its commands without awaiting
  const kernels = getIsosurfaceKernels(input, primitive);
  if (!compute.hasKernels(kernels)) await compute.prepareKernels(kernels);
  const placed = placeArenaSurface(compute, gridDim, primitive, surface, estimate, reservation);
  return recordExtraction(compute, placed, input, gridDim, isoValue, transform, invert, timer, alsoRead);
}

/** The extraction of `placed` recorded, its counts (and `alsoRead`) read back afterwards */
function recordExtraction(
  compute: ComputeContext,
  placed: PlacedSurface,
  input: IsosurfaceInput,
  gridDim: Vec3,
  isoValue: number,
  transform: Mat4,
  invert: boolean,
  timer: GraphicsTimer | undefined,
  alsoRead: { readonly buffer: StorageBuffer; readonly byteLength: number; readonly byteOffset?: number } | undefined,
): ArenaExtractionResult {
  const { surface, arena, primitive } = placed;
  const { pageShift } = arena;
  const { table, tableBase, drawArgs } = surface;
  const uTableBase = ValueCell.create(tableBase);
  const [dx, dy, dz] = gridDim;

  // per grid point (its edges), the cells by their lower point; with bricks the kept bricks' points, 8 workgroups a
  // brick (`gridPoint` in the kernels)
  const groups = (n: number, size: number) => Math.max(1, Math.ceil(n / size));
  const brickWorkgroups = (IsosurfaceBrickSize / WorkgroupSize[0]) ** 3;
  const dispatch: [number, number, number] =
    input.kind === 'bricks'
      ? spread(Math.max(1, input.capacity * brickWorkgroups))
      : [groups(dx, WorkgroupSize[0]), groups(dy, WorkgroupSize[1]), groups(dz, WorkgroupSize[2])];
  // with bricks the bounds of the reserved bricks: the dispatch is indirect (`input.args`), the kept ones
  const workgroupCount = dispatch[0] * dispatch[1] * dispatch[2];
  const points = input.kind === 'bricks' ? Math.max(1, input.capacity) * IsosurfaceBrickSize ** 3 : dx * dy * dz;
  const run = (k: ComputeKernel) => {
    if (input.kind === 'bricks') k.dispatchIndirect(input.args, input.segment?.argsOffset ?? 0);
    else k.dispatch(...dispatch);
  };
  const shared = getShared(compute);
  const { triCounts, triTable } = primitive === 'lines' ? shared.lines : shared;
  const itemVertices = getPrimitiveVertices(primitive);
  const { schema: inputSchema, values: inputValues } = getInputValues(input, gridDim, isoValue);
  const box = getQuantizationBox(gridDim, transform);
  // kept between calls (see `getScratchBuffer`): nothing is awaited from here on
  const bases = getScratchBuffer(compute, 'mc arena bases', workgroupCount * 4);
  const pointBases = getScratchBuffer(compute, 'mc arena point bases', points * 4);

  const kept = surface.kernels;
  // a unit's bricks among a batch's another variant (its schema and define): kept apart, not updated from the other
  // and a surface's input of another kind than before (a target's Gaussian surface extracted with others, by
  // segments, then its molecular one alone in the same allocation): each its kernels
  const variant =
    input.kind === 'bricks'
      ? `${input.segments !== undefined ? ' segments' : ''}${input.segment ? ' segment' : ''}`
      : input.kind === 'texture'
        ? ` texture ${input.channel} ${input.packedGroup}`
        : ' buffer';
  const countKernel = kept.get(
    compute,
    `count${variant}`,
    McArenaCountKernel,
    { ...inputSchema, ...McArenaCountOutput },
    {
      ...inputValues,
      triCounts: ValueCell.create(triCounts),
      uTableBase,
      table: ValueCell.create(table),
      bases: ValueCell.create(bases),
      pointBases: ValueCell.create(pointBases),
      dPrimitive: ValueCell.create(primitive),
    } as never,
  );
  const allocateKernel = kept.get(compute, 'allocate', McArenaAllocateKernel, McArenaAllocateSchema, {
    uItemVertices: ValueCell.create(itemVertices),
    uBoxMin: ValueCell.create(box.min),
    uBoxStep: ValueCell.create(box.step),
    uVertexCapacity: ValueCell.create(surface.vertexCapacity),
    uTriangleBase: ValueCell.create(surface.triangleBase),
    uTriangleCapacity: ValueCell.create(surface.triangleCapacity),
    uPageShift: ValueCell.create(pageShift),
    uTableBase,
    table: ValueCell.create(table),
    free: ValueCell.create(arena.free),
    pageIndex: ValueCell.create(arena.pageIndex.ref.value),
    drawArgs: ValueCell.create(drawArgs),
  });
  const emitKernel = kept.get(compute, `emit${variant}`, McArenaEmitKernel, { ...inputSchema, ...McArenaEmitOutput }, {
    ...inputValues,
    uInvert: ValueCell.create(invert),
    uTransform: ValueCell.create(transform),
    // the normal matrix, as on WebGL
    uTransformAdjoint: ValueCell.create(Mat3.adjointFromMat4(Mat3(), transform)),
    uBoxMin: ValueCell.create(box.min),
    uBoxScale: ValueCell.create(box.scale),
    triTable: ValueCell.create(triTable),
    bases: ValueCell.create(bases),
    pointBases: ValueCell.create(pointBases),
    uTableBase,
    table: ValueCell.create(table),
    vertices: ValueCell.create(arena.vertices.ref.value),
    uTriangleCapacity: ValueCell.create(surface.triangleCapacity),
    triangles: ValueCell.create(arena.triangles.ref.value),
    dPrimitive: ValueCell.create(primitive),
  } as never);
  // the range past the count degenerate, for draws of an upper bound (triangles: merged objects' segments)
  const tailKernel =
    primitive === 'triangles'
      ? kept.get(compute, 'tail', McArenaTailKernel, McArenaTailSchema, {
          uTableBase,
          uTriangleCapacity: ValueCell.create(surface.triangleCapacity),
          table: ValueCell.create(table),
          triangles: ValueCell.create(arena.triangles.ref.value),
        })
      : undefined;

  timer?.group('extractArenaIsosurface');
  // the vertex and triangle counts from 0, the pages of the previous extraction kept (reused, or freed by
  // `mc-arena-allocate`)
  table.clear(tableBase * 4, 4);
  table.clear((tableBase + 10) * 4, 4);
  compute.beginComputePass({ label: 'marching cubes arena count' });
  run(countKernel);
  compute.endComputePass();
  compute.beginComputePass({ label: 'marching cubes arena allocate' });
  allocateKernel.dispatch(1);
  compute.endComputePass();
  compute.beginComputePass({ label: 'marching cubes arena emit' });
  run(emitKernel);
  compute.endComputePass();
  if (tailKernel) {
    compute.beginComputePass({ label: 'marching cubes arena tail' });
    tailKernel.dispatch(...spread(Math.ceil(surface.triangleCapacity / 64)));
    compute.endComputePass();
  }
  timer?.groupEnd('extractArenaIsosurface');

  // the table's header, the arena's free count and `alsoRead` in one read (a staging buffer, a submission and a map
  // each: most of a small surface's cost beside its kernels, a structure of many units)
  const countBytes = (TableHeader + 1) * 4;
  const alsoBytes = alsoRead ? Math.ceil(alsoRead.byteLength / 4) * 4 : 0;
  const counts = getScratchBuffer(compute, 'mc arena counts', countBytes + alsoBytes);
  table.copyTo(counts, tableBase * 4, 0, TableHeader * 4);
  arena.free.copyTo(counts, 0, TableHeader * 4, 4);
  if (alsoRead) alsoRead.buffer.copyTo(counts, alsoRead.byteOffset ?? 0, countBytes, alsoBytes);
  const countsRead = counts.readAsync(0, countBytes + alsoBytes);
  const count = countsRead.then((data) =>
    readExtractionCount(placed, new Uint32Array(data, 0, TableHeader), new Uint32Array(data, TableHeader * 4, 1)[0]),
  );
  const also = alsoRead && countsRead.then((data) => data.slice(countBytes, countBytes + alsoRead.byteLength));
  return { surface, drawIndirect: { buffer: drawArgs, byteOffset: 0 }, count, alsoRead: also };
}

/** A unit of a batch's bricks extracted together (`extractArenaIsosurfaces`) and where it goes */
export interface ArenaSegmentExtraction {
  /** its unit among the input's (`IsosurfaceBrickSegments`) */
  readonly segment: number;
  /** its grid, at `origin` (in bricks) of the bricks' grid */
  readonly gridDim: Vec3;
  readonly origin: Vec3;
  readonly transform: Mat4;
  readonly primitive?: IsosurfacePrimitive;
  readonly surface?: ArenaAllocation;
  readonly estimate?: IsosurfaceEstimate;
  readonly reservation?: VertexArenaReservation;
}

type SegmentsInput = Extract<IsosurfaceInput, { kind: 'bricks' }> & {
  readonly segments: NonNullable<Extract<IsosurfaceInput, { kind: 'bricks' }>['segments']>;
};

/** A unit of `extractArenaIsosurfaces` without a surface of its arena's batch */
const NoTable = IsosurfaceSegment.noTable;

/**
 * Extracts the isosurfaces of a batch's units from their bricks (`input`, its `segments`; its `args` the dispatch of
 * all kept bricks), each into an arena as `extractArenaIsosurface`: the units of one arena and primitive together,
 * each kernel once over all their bricks (a workgroup's unit that of its brick, its parameters in a range of the
 * arena's table buffer: `IsosurfaceSegment`), their pages allocated in turn by one invocation, each unit's draw
 * arguments copied from its record; a unit alone in its arena extracted alone (from `segmentArgs`, 3 words a unit).
 * Per unit its counts read back, with `records` (`stride` bytes a unit of `buffer`, its `alsoRead`): one map for all
 */
export async function extractArenaIsosurfaces(
  compute: ComputeContext,
  input: SegmentsInput,
  segmentArgs: StorageBuffer,
  isoValue: number,
  invert: boolean,
  items: readonly ArenaSegmentExtraction[],
  timer?: GraphicsTimer,
  records?: { readonly buffer: StorageBuffer; readonly stride: number },
): Promise<ArenaExtractionResult[]> {
  const primitives = new Set(items.map((item) => item.primitive ?? 'triangles'));
  // the input's variant (`segments`) and a unit's alone (`segment`), as the batched visuals prepare them
  const kernels = [...primitives].flatMap((primitive) => getBatchedIsosurfaceKernels(primitive));
  if (!compute.hasKernels(kernels)) await compute.prepareKernels(kernels);
  const placed = items.map((item) =>
    placeArenaSurface(
      compute,
      item.gridDim,
      item.primitive ?? 'triangles',
      item.surface,
      item.estimate,
      item.reservation,
    ),
  );
  // by arena and primitive: one vertex, triangle and table buffer, one variant of the kernels
  const groups = new Map<string, number[]>();
  const arenas = getArenas(compute).list;
  for (let i = 0; i < items.length; ++i) {
    const key = `${arenas.indexOf(placed[i].arena)} ${placed[i].primitive}`;
    const group = groups.get(key);
    if (group) group.push(i);
    else groups.set(key, [i]);
  }
  const results: ArenaExtractionResult[] = new Array(items.length);
  for (const group of groups.values()) {
    if (group.length === 1) {
      const i = group[0];
      const { segment, gridDim, origin, transform } = items[i];
      const alone = {
        ...input,
        segments: undefined,
        args: segmentArgs,
        segment: { metaWord: input.segments.metaWord + 2 * segment, origin, argsOffset: 12 * segment },
      };
      const alsoRead = records && {
        buffer: records.buffer,
        byteLength: records.stride,
        byteOffset: records.stride * segment,
      };
      results[i] = recordExtraction(compute, placed[i], alone, gridDim, isoValue, transform, invert, timer, alsoRead);
      continue;
    }
    const recorded = recordSegments(
      compute,
      input,
      isoValue,
      invert,
      group.map((i) => items[i]),
      group.map((i) => placed[i]),
      timer,
      records,
    );
    for (let k = 0; k < group.length; ++k) results[group[k]] = recorded[k];
  }
  return results;
}

/** The units `items` (`placed`, of one arena and primitive) extracted together, see `extractArenaIsosurfaces` */
function recordSegments(
  compute: ComputeContext,
  input: SegmentsInput,
  isoValue: number,
  invert: boolean,
  items: readonly ArenaSegmentExtraction[],
  placed: readonly PlacedSurface[],
  timer: GraphicsTimer | undefined,
  records: { readonly buffer: StorageBuffer; readonly stride: number } | undefined,
): ArenaExtractionResult[] {
  const S = IsosurfaceSegment;
  const { arena, primitive } = placed[0];
  const { pageShift } = arena;
  // per unit of the input its parameters (the others' without a table: their bricks skipped), then its record
  const count = input.segments.count;
  const words = count * (S.words + S.outWords);
  // the table buffer as grown by the range (its contents copied in command order, before the parameters)
  const base = allocateTableRange(compute, arena, words);
  const table = arena.tables.ref.value;
  const params = new Uint32Array(count * S.words);
  const floats = new Float32Array(params.buffer);
  for (let s = 0; s < count; ++s) params[s * S.words + S.table] = NoTable;
  let maxTriangles = 0;
  for (let k = 0; k < items.length; ++k) {
    const { segment, gridDim, origin, transform } = items[k];
    const { surface } = placed[k];
    const o = segment * S.words;
    params[o + S.table] = surface.tableBase;
    params[o + S.vertexCapacity] = surface.vertexCapacity;
    params[o + S.triangleBase] = surface.triangleBase;
    params[o + S.triangleCapacity] = surface.triangleCapacity;
    for (let i = 0; i < 3; ++i) {
      params[o + S.gridDim + i] = gridDim[i];
      params[o + S.origin + i] = origin[i];
    }
    const box = getQuantizationBox(gridDim, transform);
    floats.set(box.min, o + S.boxMin);
    floats.set(box.step, o + S.boxStep);
    floats.set(box.scale, o + S.boxScale);
    floats.set(transform, o + S.transform);
    // the normal matrix, as on WebGL
    floats.set(Mat3.adjointFromMat4(Mat3(), transform), o + S.adjoint);
    maxTriangles = Math.max(maxTriangles, surface.triangleCapacity);
  }
  // written into a buffer of their own, copied in command order (a write to the table buffer would come before the
  // commands recorded so far, which may still read a freed range there)
  const staging = compute.createBuffer(params.byteLength, 'mc arena segments');
  staging.write(params);
  staging.copyTo(table, 0, base * 4, params.byteLength);
  // destroyed after the commands recorded with it
  staging.destroy();

  const capacity = Math.max(1, input.capacity);
  const brickWorkgroups = (IsosurfaceBrickSize / WorkgroupSize[0]) ** 3;
  // as the dispatch's arguments round them, to rows of 65535 (the count kernel writes a base for each workgroup)
  const workgroupCount = spread(capacity * brickWorkgroups).reduce((a, b) => a * b);
  const shared = getShared(compute);
  const { triCounts, triTable } = primitive === 'lines' ? shared.lines : shared;
  const itemVertices = getPrimitiveVertices(primitive);
  // the grid's uniform unused: each unit's from its parameters
  const { schema: inputSchema, values: inputValues } = getInputValues(input, Vec3.create(1, 1, 1), isoValue);
  const bases = getScratchBuffer(compute, 'mc arena bases', workgroupCount * 4);
  const pointBases = getScratchBuffer(compute, 'mc arena point bases', capacity * IsosurfaceBrickSize ** 3 * 4);
  const uTableBase = ValueCell.create(base);
  const uSegments = ValueCell.create(count);
  const dSegments = ValueCell.create(true);
  const tableCell = ValueCell.create(table);
  const trianglesCell = ValueCell.create(arena.triangles.ref.value);
  const segmentValues = { uTableBase, uSegments, dSegments };

  const resetKernel = compute.createKernel(McArenaResetSegmentsKernel, McArenaResetSegmentsSchema, {
    ...segmentValues,
    table: tableCell,
  });
  const countKernel = compute.createKernel(McArenaCountKernel, { ...inputSchema, ...McArenaCountOutput }, {
    ...inputValues,
    triCounts: ValueCell.create(triCounts),
    uTableBase,
    table: tableCell,
    bases: ValueCell.create(bases),
    pointBases: ValueCell.create(pointBases),
    dPrimitive: ValueCell.create(primitive),
  } as never);
  const allocateKernel = compute.createKernel(McArenaAllocateSegmentsKernel, McArenaAllocateSegmentsSchema, {
    ...segmentValues,
    uItemVertices: ValueCell.create(itemVertices),
    uPageShift: ValueCell.create(pageShift),
    table: tableCell,
    free: ValueCell.create(arena.free),
    pageIndex: ValueCell.create(arena.pageIndex.ref.value),
  });
  // the transform, the box and the range of each unit from its parameters
  const emitKernel = compute.createKernel(McArenaEmitKernel, { ...inputSchema, ...McArenaEmitOutput }, {
    ...inputValues,
    uInvert: ValueCell.create(invert),
    uTransform: ValueCell.create(Mat4.identity()),
    uTransformAdjoint: ValueCell.create(Mat3.identity()),
    uBoxMin: ValueCell.create(Vec3()),
    uBoxScale: ValueCell.create(Vec3()),
    triTable: ValueCell.create(triTable),
    bases: ValueCell.create(bases),
    pointBases: ValueCell.create(pointBases),
    uTableBase,
    table: tableCell,
    vertices: ValueCell.create(arena.vertices.ref.value),
    uTriangleCapacity: ValueCell.create(0),
    triangles: trianglesCell,
    dPrimitive: ValueCell.create(primitive),
  } as never);
  const tailKernel =
    primitive === 'triangles'
      ? compute.createKernel(McArenaTailSegmentsKernel, McArenaTailSegmentsSchema, {
          ...segmentValues,
          table: tableCell,
          triangles: trianglesCell,
        })
      : undefined;

  timer?.group('extractArenaIsosurfaces');
  compute.beginComputePass({ label: 'marching cubes arena reset' });
  resetKernel.dispatch(Math.ceil(count / 64));
  compute.endComputePass();
  compute.beginComputePass({ label: 'marching cubes arena count' });
  countKernel.dispatchIndirect(input.args, 0);
  compute.endComputePass();
  compute.beginComputePass({ label: 'marching cubes arena allocate' });
  allocateKernel.dispatch(1);
  compute.endComputePass();
  compute.beginComputePass({ label: 'marching cubes arena emit' });
  emitKernel.dispatchIndirect(input.args, 0);
  compute.endComputePass();
  if (tailKernel) {
    compute.beginComputePass({ label: 'marching cubes arena tail' });
    tailKernel.dispatch(Math.min(65535, Math.max(1, Math.ceil(maxTriangles / 64))), count);
    compute.endComputePass();
  }
  timer?.groupEnd('extractArenaIsosurfaces');
  for (const kernel of [resetKernel, countKernel, allocateKernel, emitKernel, tailKernel]) kernel?.destroy();

  // each unit's draw arguments from its record: its drawn count and its first index (the instance count the render
  // item's, base vertex and first instance 0)
  const out = base + count * S.words;
  for (let k = 0; k < items.length; ++k) {
    const record = (out + items[k].segment * S.outWords) * 4;
    const { drawArgs } = placed[k].surface;
    table.copyTo(drawArgs, record + 3 * 4, 0, 4);
    table.copyTo(drawArgs, record + S.outFirstIndex * 4, 8, 4);
  }
  // the records, the arena's free count and `records` in one read
  const recordBytes = count * S.outWords * 4;
  const recordsBytes = records ? count * records.stride : 0;
  const read = getScratchBuffer(compute, 'mc arena segment counts', recordBytes + 4 + recordsBytes);
  table.copyTo(read, out * 4, 0, recordBytes);
  arena.free.copyTo(read, 0, recordBytes, 4);
  if (records) records.buffer.copyTo(read, 0, recordBytes + 4, recordsBytes);
  const counts = read.readAsync(0, recordBytes + 4 + recordsBytes);
  // freed after the commands recorded with it: a later range there written in command order
  arena.tableRanges.free(base, words);

  return items.map(({ segment }, k) => {
    const header = counts.then((data) => new Uint32Array(data, segment * S.outWords * 4, TableHeader));
    const free = counts.then((data) => new Uint32Array(data, recordBytes, 1)[0]);
    const count = Promise.all([header, free]).then(([h, f]) => readExtractionCount(placed[k], h, f));
    const alsoRead =
      records &&
      counts.then((data) =>
        data.slice(recordBytes + 4 + segment * records.stride, recordBytes + 4 + (segment + 1) * records.stride),
      );
    const { surface } = placed[k];
    return { surface, drawIndirect: { buffer: surface.drawArgs, byteOffset: 0 }, count, alsoRead };
  });
}

/** Returns the pages of `surface` to its arena (in queue order), its counts reset */
function freePages(compute: ComputeContext, surface: ArenaAllocation, credit = true) {
  const { arena } = surface;
  const kernel = compute.createKernel(McArenaFreeKernel, McArenaFreeSchema, {
    uTableBase: ValueCell.create(surface.tableBase),
    table: ValueCell.create(surface.table),
    free: ValueCell.create(arena.free),
  });
  compute.beginComputePass({ label: 'isosurface free pages' });
  kernel.dispatch(1);
  compute.endComputePass();
  kernel.destroy();
  // free from now on (in queue order); a readback of an earlier extraction may still report fewer, which only
  // grows the arena sooner. Not `credit`: taken again by the extraction they are freed for, which reserved only the
  // pages beyond them (`reserve`, `placeArenaSurface`)
  if (credit) arena.freeRead += surface.pages;
  surface.pages = 0;
  const arenas = contexts.get(compute);
  if (arenas) arenas.exhausted = false;
}

/** Returns the pages and the triangles of `surface` to its arena and destroys its buffers */
export function destroyArenaAllocation(compute: ComputeContext, surface: ArenaAllocation) {
  // the arenas of another context (before a restore or backend switch) are gone
  if (contexts.get(compute)?.list.includes(surface.arena)) {
    freePages(compute, surface);
    surface.arena.surfaces -= 1;
    updateIdle(surface.arena);
  }
  // its table's and triangles' ranges back (an arena of another context is gone with its buffers)
  surface.arena.tableRanges.free(surface.tableBase, surface.tableWords);
  surface.arena.triangleRanges.free(surface.triangleBase, surface.triangleCapacity);
  surface.arena.takenTriangles.delete(surface.triangleBase);
  if (contexts.get(compute)?.list.includes(surface.arena)) scheduleTriangleTrim(compute, surface.arena);
  releaseRetiredTables(surface);
  surface.drawArgs.destroy();
  surface.kernels.destroy();
}

/** The local index (`readArenaVertices`) of an item end whose slot is not in its surface's pages */
export const NoLocalIndex = 0xffffffff;

/**
 * The vertices of the first `count` drawn (3 per triangle, 6 per line) of the surface of `table`, gathered from its
 * pages and its range of triangles and read back: per item its ends (3 of a triangle, as the texture readback of a
 * texture mesh gives them; 2 of a line, start then end, as `Lines`' data vertices), positions (`w` 1), normals and
 * groups (packed rgba bytes), and its index in the surface (`localIndices`, `isoLocalIndex`: the data index of
 * texture meshes' vertices; `NoLocalIndex` for a foreign slot); `vertices` and `triangles` the arena's buffers, asked
 * for once the table is read: the
 * arena may grow meanwhile (another surface extracted), its buffers replaced and the old ones destroyed.
 * `foreignSlots`: the item ends whose slots are not in the surface's pages (read as in its first page): none, but
 * where its triangles are stale or not its own (a range not copied, drawn from another's)
 */
export async function readArenaVertices(
  compute: ComputeContext,
  source: {
    /**
     * the arena's table buffer, read at each use (a getter where it can grow: another surface's table range may
     * replace it between the header's read and the ids')
     */
    readonly table: StorageBuffer;
    /** the table's first word in it (`ArenaAllocation.tableBase`) */
    readonly tableBase: number;
    readonly vertices: () => StorageBuffer;
    readonly triangles: () => StorageBuffer;
  },
  count: number,
  primitive: IsosurfacePrimitive = 'triangles',
) {
  const { tableBase } = source;
  // its header, then its page ids: the table buffer as it is at each read
  const header = new Uint32Array(await source.table.readAsync(tableBase * 4, TableHeader * 4));
  const vertexPages = header[1];
  const idBytes = Math.max(1, vertexPages) * 4;
  const ids = new Uint32Array(await source.table.readAsync((tableBase + TableHeader) * 4, idBytes));
  const arenaVertices = source.vertices();
  const arenaTriangles = source.triangles();
  const drawnPerItem = getPrimitiveVertices(primitive);
  const ends = primitive === 'lines' ? 2 : 3;
  const itemCount = Math.min(Math.floor(count / drawnPerItem), Math.floor(header[3] / drawnPerItem));
  // the page size of its arena (`mc-arena-allocate` wrote it)
  const pageShift = header[IsosurfaceTablePageShift];
  const vertexIds = ids.subarray(0, vertexPages);
  const box = new Float32Array(header.buffer, 4 * 4, 6);
  const pageBytes = getPageByteCount(1, pageShift);
  const vertexBytes = Math.max(1, vertexPages) * pageBytes;
  const triangleBytes = itemCount * TriangleBytes;
  const gathered = compute.createBuffer(vertexBytes + triangleBytes, 'isosurface read vertices');
  try {
    for (let i = 0; i < vertexPages; ++i) {
      arenaVertices.copyTo(gathered, vertexIds[i] * pageBytes, i * pageBytes, pageBytes);
    }
    // its items' vertex slots after the vertices
    const triangleBase = header[IsosurfaceTableTriangleBase];
    if (triangleBytes > 0) arenaTriangles.copyTo(gathered, triangleBase * TriangleBytes, vertexBytes, triangleBytes);
    const words = new Uint32Array(await gathered.readAsync());
    const indexOffset = vertexBytes / 4;
    // an item's vertices by their arena slots: in the gathered pages by their pages' order
    const pageOf = new Map<number, number>();
    for (let i = 0; i < vertexPages; ++i) pageOf.set(vertexIds[i], i);
    const mask = 2 ** pageShift - 1;
    const vertexCount = itemCount * ends;
    const vertices = new Float32Array(vertexCount * 4);
    const normals = new Float32Array(vertexCount * 4);
    const groups = new Uint8Array(vertexCount * 4);
    const localIndices = new Uint32Array(vertexCount);
    const normal = Vec3();
    let foreignSlots = 0;
    for (let i = 0; i < vertexCount; ++i) {
      // an item's vertex slots in a triangle's slot (3 words; a line's third unused)
      const slot = words[indexOffset + Math.floor(i / ends) * 3 + (i % ends)];
      const page = pageOf.get(slot >>> pageShift);
      if (page === undefined) foreignSlots += 1;
      const v = (page ?? 0) * 2 ** pageShift + (slot & mask);
      localIndices[i] = page === undefined ? NoLocalIndex : v;
      const w0 = words[v * 3];
      const w1 = words[v * 3 + 1];
      const w2 = words[v * 3 + 2];
      vertices[i * 4] = box[0] + (w0 & 0xffff) * box[3];
      vertices[i * 4 + 1] = box[1] + (w0 >>> 16) * box[4];
      vertices[i * 4 + 2] = box[2] + (w1 & 0xffff) * box[5];
      vertices[i * 4 + 3] = 1;
      decodeOctahedral(normal, w1 >>> 16);
      normals[i * 4] = normal[0];
      normals[i * 4 + 1] = normal[1];
      normals[i * 4 + 2] = normal[2];
      // the group plus 1 as group textures hold it: its 24 low bits in rgb, the top byte in alpha (`packPickId`)
      groups[i * 4] = (w2 >>> 16) & 0xff;
      groups[i * 4 + 1] = (w2 >>> 8) & 0xff;
      groups[i * 4 + 2] = w2 & 0xff;
      groups[i * 4 + 3] = w2 >>> 24;
    }
    return { vertices, normals, groups, localIndices, vertexCount, foreignSlots };
  } finally {
    gathered.destroy();
  }
}

/** The unit vector of the 16-bit octahedral `bits` (8 per axis, as `iso_vertex_wgsl`) */
export function decodeOctahedral(out: Vec3, bits: number) {
  const x = ((bits & 0xff) / 255) * 2 - 1;
  const y = ((bits >>> 8) / 255) * 2 - 1;
  const z = 1 - Math.abs(x) - Math.abs(y);
  const t = Math.max(-z, 0);
  return Vec3.normalize(out, Vec3.set(out, x + (x >= 0 ? -t : t), y + (y >= 0 ? -t : t), z));
}

/** Bytes of `pages` pages at the page size of `pageShift` */
export function getPageByteCount(pages: number, pageShift = LargePageShift) {
  return pages * 2 ** pageShift * IsosurfaceVertexBytes;
}

/** The arenas of `compute`, if created: their pages, the free ones at the last readback, and their bytes */
export function getVertexArenaStats(compute: ComputeContext) {
  const arenas = contexts.get(compute);
  if (!arenas) return;
  let pages = 0;
  let used = 0;
  let byteCount = 0;
  let usedByteCount = 0;
  for (const arena of arenas.list) {
    pages += arena.pageCount;
    used += arena.pageCount - arena.freeRead;
    // its pages and its triangle buffer
    byteCount += getPageByteCount(arena.pageCount, arena.pageShift) + arena.triangles.ref.value.byteLength;
    usedByteCount +=
      getPageByteCount(arena.pageCount - arena.freeRead, arena.pageShift) + arena.triangleRanges.used * TriangleBytes;
  }
  return {
    arenas: arenas.list.length,
    /** of either page size */
    pages,
    usedPages: used,
    byteCount,
    usedByteCount,
    /** the bytes of the most pages a storage buffer allows */
    maxByteCount: getPageByteCount(getMaxPages(compute)),
    exhausted: arenas.exhausted,
  };
}

/** Pages of `count` vertices at the page size of `pageShift` */
export function getPageCount(count: number, pageShift = LargePageShift) {
  return pagesOf(count, pageShift);
}

/** `count` workgroups over x and y, within the 65535 a dimension allows */
function spread(count: number): [number, number, number] {
  const x = Math.min(count, 65535);
  return [x, Math.ceil(count / x), 1];
}

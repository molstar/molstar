/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author Alexander Rose <alexander.rose@weirdbyte.de>
 */

import type { Sphere3D } from '@molstar/core/math/geometry';
import type { Mat4, Vec3 } from '@molstar/core/math/linear-algebra';
import type { ComputeContext, StorageBuffer } from '@molstar/graphics/gl/compute';
import {
  type ArenaExtractionResult,
  type ArenaAllocation,
  extractArenaIsosurface,
  extractArenaIsosurfaces,
  getIsosurfaceSize,
  getTriangleByteCount,
  type IsosurfaceEstimate,
  getVertexArenaStats,
  isVertexArenaExhausted,
  MinTriangleCapacity,
  releaseVertexArenaPages,
  reserveVertexArenaPages,
  trimArenaTriangles,
  type VertexArena,
  type VertexArenaReservation,
} from '@molstar/graphics/gl/compute/marching-cubes/arena';
import {
  getPrimitiveVertices,
  type IsosurfaceInput,
  type IsosurfacePrimitive,
} from '@molstar/graphics/gl/compute/marching-cubes/compute';
import type { GraphicsContext } from '@molstar/graphics/gl/context';
import { TextureMesh } from './texture-mesh.js';
import { Lines } from '../lines/lines.js';
import type { ArenaSurface } from '../arena-surface.js';
import { isTimingMode } from '@molstar/core/util/debug';
// the compute marching cubes' WGSL, registered there: bundled with what extracts isosurfaces on the GPU, every vertex
// arena made by an extraction (`gl/compute/marching-cubes/arena.ts`, in every bundle, creates its kernels too)
import '@molstar/graphics/gl/extend/marching-cubes.wgsl-programs';

/**
 * Where an extraction writes: pages of a vertex arena, `surface` reused; `estimate`, the expected size, sizes
 * the page table; `reservation`, the arena and the pages reserved for it (`reserveVertexArenaPages`); `primitive`
 * what it emits (triangles by default)
 */
export type IsosurfaceTarget = {
  readonly primitive?: IsosurfacePrimitive;
  readonly surface?: ArenaAllocation;
  readonly estimate?: IsosurfaceEstimate;
  readonly reservation?: VertexArenaReservation;
  /**
   * of an extraction again: whether its surface is still the mesh's latest and not destroyed. An extraction that awaits
   * before recording (e.g. a queue of fields) checks it after, and resolves `undefined` where not (nothing recorded)
   */
  readonly isCurrent?: () => boolean;
};

/**
 * Extracts an isosurface into `target` (see `extractIsosurface`). Called after awaiting the reservation of its pages
 * and again when the surface did not get all its pages, so it must compute inputs others may change in between (e.g.
 * shared density textures) itself, and record its commands without awaiting after; `undefined` where it skipped an
 * extraction again no longer current (`IsosurfaceTarget.isCurrent`).
 */
export type IsosurfaceExtraction = (target: IsosurfaceTarget) => Promise<ArenaExtractionResult | undefined>;

/** `extractArenaIsosurface` into `target` */
export function extractIsosurface(
  graphics: GraphicsContext & { compute: ComputeContext },
  input: IsosurfaceInput,
  gridDim: Vec3,
  isoValue: number,
  transform: Mat4,
  invert: boolean,
  target: IsosurfaceTarget,
  /** bytes of another buffer read back with the count (`extractArenaIsosurface`) */
  alsoRead?: { readonly buffer: StorageBuffer; readonly byteLength: number; readonly byteOffset?: number },
): Promise<ArenaExtractionResult> {
  const { compute } = graphics;
  return extractArenaIsosurface(
    compute,
    input,
    gridDim,
    isoValue,
    transform,
    invert,
    target.surface,
    target.estimate,
    isTimingMode ? graphics.timer : undefined,
    target.reservation,
    target.primitive,
    alsoRead,
  );
}

/** A unit of a batch's bricks (`IsosurfaceBrickSegments`) and its target, see `extractIsosurfaces` */
export interface IsosurfaceSegmentTarget {
  /** its unit among the input's */
  readonly segment: number;
  /** its grid, at `origin` (in bricks) of the bricks' grid */
  readonly gridDim: Vec3;
  readonly origin: Vec3;
  readonly transform: Mat4;
  readonly target: IsosurfaceTarget;
}

/**
 * The isosurfaces of a batch's units extracted together into their targets (`extractArenaIsosurfaces`), from the
 * bricks `input` (its `segments`, its `args` the dispatch of all kept bricks); `segmentArgs` each unit's own (3 words
 * a unit, a unit extracted alone); per unit `records.stride` bytes of `records.buffer` read back with its count
 */
export function extractIsosurfaces(
  graphics: GraphicsContext & { compute: ComputeContext },
  input: Parameters<typeof extractArenaIsosurfaces>[1],
  segmentArgs: StorageBuffer,
  isoValue: number,
  invert: boolean,
  units: readonly IsosurfaceSegmentTarget[],
  records?: { readonly buffer: StorageBuffer; readonly stride: number },
): Promise<ArenaExtractionResult[]> {
  const items = units.map(({ segment, gridDim, origin, transform, target }) => ({
    segment,
    gridDim,
    origin,
    transform,
    primitive: target.primitive,
    surface: target.surface,
    estimate: target.estimate,
    reservation: target.reservation,
  }));
  const timer = isTimingMode ? graphics.timer : undefined;
  return extractArenaIsosurfaces(graphics.compute, input, segmentArgs, isoValue, invert, items, timer, records);
}

/** Headroom of the expected count over the last vertex count, so small changes fit */
const Headroom = 1.25;
/** Triangles or lines at least: within the range of an arena surface's triangles */
const MinCapacity = MinTriangleCapacity;

/**
 * The last count (3 per triangle, 6 per line) and vertices of a geometry, read back after its extraction, and the
 * caller's estimate of that extraction where it gave one as a value (`estimate`)
 */
const lastCounts = new WeakMap<
  object,
  { readonly count: number; readonly vertices: number; readonly estimate: number | undefined }
>();

/** The count of `estimate`, where given as a value (a function's is not called for it) */
const estimateCount = (estimate: IsosurfaceEstimate | (() => IsosurfaceEstimate) | undefined) =>
  estimate === undefined || typeof estimate === 'function'
    ? undefined
    : typeof estimate === 'object'
      ? estimate.count
      : estimate;
/** The latest extraction into a geometry, so that the read back of an earlier one isn't handled */
const latestExtractions = new WeakMap<object, number>();
let nextExtraction = 0;

/** Whole triangles or lines */
const toCapacity = (count: number, primitive: IsosurfacePrimitive) => {
  const n = getPrimitiveVertices(primitive);
  return Math.max(MinCapacity * n, Math.ceil(count / n) * n);
};

/**
 * The upper bound of `count` drawn from `surface`'s range of triangles: at most its capacity (a range halved at the
 * storage buffer limit, or left at the last count where the triangle buffer could not grow), a draw of more reading
 * the next range's triangles (another surface's) or past the index buffer
 */
const toBound = (count: number, primitive: IsosurfacePrimitive, surface: ArenaAllocation) =>
  Math.min(toCapacity(count, primitive), surface.triangleCapacity * getPrimitiveVertices(primitive));

/**
 * A geometry extracted into the vertex arena (`computeArenaIsosurface`), drawn from its `arena`: its counts are of the
 * drawn vertices (3 per triangle, 6 per line), the upper bound its draws without the GPU count draw
 */
interface ArenaGeometry<G extends { readonly arena: ArenaSurface }> {
  readonly primitive: IsosurfacePrimitive;
  /** the geometry drawn from `surface`, just extracted (indirectly, until the count is read back) */
  createFromArena(
    count: number,
    groupCount: number,
    surface: ArenaAllocation,
    compute: ComputeContext,
    boundingSphere: Sphere3D,
    geometry?: G,
  ): G;
  getCount(geometry: G): number;
  setCount(geometry: G, count: number): void;
}

const TextureMeshArena: ArenaGeometry<TextureMesh> = {
  primitive: 'triangles',
  createFromArena: TextureMesh.createFromArena,
  getCount: (mesh) => mesh.vertexCount,
  setCount: TextureMesh.setVertexCount,
};

const LinesArena: ArenaGeometry<Lines> = {
  primitive: 'lines',
  createFromArena: (count, groupCount, surface, compute, boundingSphere, lines) =>
    Lines.createFromArena(count / 6, groupCount, surface, compute, boundingSphere, lines),
  getCount: (lines) => lines.lineCount * 6,
  setCount: (lines, count) => Lines.setLineCount(lines, count / 6),
};

/** Extractions after the first, for a surface that did not get all its pages */
const MaxReextractions = 2;

/** How long after the last incomplete surface they are reported together */
const ReportDelayMs = 500;
const reports = new WeakMap<
  GraphicsContext,
  {
    surfaces: number;
    bytes: number;
    tooLarge: number;
    /** surfaces whose input (a field) was still short of a capacity after the extractions again */
    fields: number;
    timer?: ReturnType<typeof setTimeout>;
  }
>();

const formatBytes = (bytes: number) =>
  bytes >= 2 ** 30 ? `${(bytes / 2 ** 30).toFixed(1)} GiB` : `${Math.ceil(bytes / 2 ** 20)} MiB`;

/**
 * Reports surfaces drawn incomplete (`GraphicsResources.outOfMemory`), together once no more came for a while;
 * `tooLarge`: a surface of more vertices than a storage buffer holds (else the memory ran out); `inputIncomplete`: its
 * field short of a capacity after the extractions again (drawn with gaps), pages missing or not
 */
function reportIncompleteSurface(
  graphics: GraphicsContext & { compute: ComputeContext },
  /** of the pages missing (pages of either size, `ArenaExtractionCount.pageBytes`) */
  missingBytes: number,
  tooLarge: boolean,
  inputIncomplete = false,
) {
  const report = reports.get(graphics) ?? { surfaces: 0, bytes: 0, tooLarge: 0, fields: 0 };
  if (missingBytes > 0) {
    report.surfaces += 1;
    report.bytes += missingBytes;
    if (tooLarge) report.tooLarge += 1;
  }
  if (inputIncomplete) report.fields += 1;
  clearTimeout(report.timer);
  report.timer = setTimeout(() => {
    reports.delete(graphics);
    if (report.fields > 0) {
      const one = report.fields === 1;
      graphics.resources.outOfMemory.next(
        `${one ? '1 surface' : `${report.fields} surfaces`} drawn incomplete: ${one ? 'its field' : 'their fields'} ` +
          `still past the GPU buffers sized for ${one ? 'it' : 'them'} after ${MaxReextractions} extractions again. ` +
          'Use a coarser resolution or a lower quality.',
      );
    }
    if (report.surfaces === 0) return;
    const stats = getVertexArenaStats(graphics.compute);
    const missing = formatBytes(report.bytes);
    const surfaces = report.surfaces === 1 ? '1 surface' : `${report.surfaces} surfaces`;
    const reasons: string[] = [];
    if (report.tooLarge < report.surfaces) {
      reasons.push(`the GPU has no memory for more than the ${formatBytes(stats?.byteCount ?? 0)} of surface vertices`);
    }
    if (report.tooLarge > 0) {
      reasons.push(
        `${report.tooLarge} of them larger than a GPU storage buffer (${formatBytes(stats?.maxByteCount ?? 0)})`,
      );
    }
    graphics.resources.outOfMemory.next(
      `Not enough GPU memory: ${surfaces} drawn incomplete, about ${missing} of vertices missing; ` +
        `${reasons.join(', ')}. Use a coarser resolution or a lower quality.`,
    );
  }, ReportDelayMs);
  // not keeping Node (headless rendering, tests) alive: its timers are objects, browsers' numbers
  if (typeof report.timer === 'object') report.timer.unref();
  reports.set(graphics, report);
}

/** `extract` into `target`, its reservation returned when it fails (else when its count is read back) */
async function extractReserved(extract: IsosurfaceExtraction, target: IsosurfaceTarget) {
  try {
    return await extract(target);
  } catch (e) {
    if (target.reservation) releaseVertexArenaPages(target.reservation);
    throw e;
  }
}

/**
 * The isosurface in pages of a vertex arena, drawn indirectly with the count on the GPU: nothing is read back before
 * drawing (`computeArenaIsosurface`), into a texture mesh
 */
export function computeTextureMeshIsosurface(
  graphics: GraphicsContext & { compute: ComputeContext },
  extract: IsosurfaceExtraction,
  groupCount: number,
  boundingSphere: Sphere3D | (() => Sphere3D),
  textureMesh?: TextureMesh,
  estimate?: number | (() => number),
  /** the arena it is first made in where that has the room (`reserveVertexArenaPages`) */
  beside?: VertexArena,
): Promise<TextureMesh> {
  return computeArenaIsosurface(
    TextureMeshArena,
    graphics,
    extract,
    groupCount,
    boundingSphere,
    textureMesh,
    estimate,
    beside,
  );
}

/** `computeTextureMeshIsosurface` of surfaces made in the arena `beside` gives as each is made */
export function textureMeshIsosurfaceBeside(
  beside: (() => VertexArena | undefined) | undefined,
): typeof computeTextureMeshIsosurface {
  if (!beside) return computeTextureMeshIsosurface;
  return (graphics, extract, groupCount, boundingSphere, textureMesh, estimate) =>
    computeTextureMeshIsosurface(graphics, extract, groupCount, boundingSphere, textureMesh, estimate, beside());
}

/**
 * The lines of the lines marching cubes of an isosurface in pages of a vertex arena, drawn indirectly with the count
 * on the GPU (`computeArenaIsosurface`); `estimate` 6 per line
 */
export function computeLinesIsosurface(
  graphics: GraphicsContext & { compute: ComputeContext },
  extract: IsosurfaceExtraction,
  groupCount: number,
  boundingSphere: Sphere3D | (() => Sphere3D),
  lines?: Lines,
  estimate?: number | (() => number),
): Promise<Lines> {
  return computeArenaIsosurface(LinesArena, graphics, extract, groupCount, boundingSphere, lines, estimate);
}

/**
 * The isosurface in pages of a vertex arena, drawn indirectly with the count on the GPU: nothing is read back before
 * drawing. The count, read back afterwards, is drawn directly from then on (`ArenaSurface.setDrawnCount`), and keeps
 * the upper bound of the geometry (`ArenaGeometry.getCount`) and the position iterator's data right. The pages of the
 * expected count are reserved before (`reserveVertexArenaPages`: an arena grown or added, the memory checked); a
 * surface that did not get all its pages (its table too small, or its arena's free pages ran out), or whose input was
 * incomplete (`ArenaExtractionCount.inputIncomplete`), is extracted again
 * with its count, its pages reserved first, which sizes the table and may move it to another arena; one the arenas
 * can't hold (out of memory, or larger than a storage buffer) is drawn incomplete and reported
 * (`GraphicsResources.outOfMemory`). The re-extraction handlers of the geometry (`ArenaSurface.setReextractionHandler`)
 * run after either changed the vertices data derived from them saw. The expected count is the last count of
 * `geometry` (with headroom; scaled by the ratio of `estimate` to the last one, both given as values), else
 * `estimate` (a function: called only then, e.g. a pass over the grid, `estimateIsosurfaceVertexCount`).
 * `boundingSphere` as a function is called after the first extraction (e.g. of what the extraction computed).
 */
async function computeArenaIsosurface<G extends { readonly arena: ArenaSurface }>(
  arena: ArenaGeometry<G>,
  graphics: GraphicsContext & { compute: ComputeContext },
  extract: IsosurfaceExtraction,
  groupCount: number,
  boundingSphere: Sphere3D | (() => Sphere3D),
  geometry?: G,
  estimate?: number | (() => number),
  beside?: VertexArena,
): Promise<G> {
  const { compute } = graphics;
  const { primitive } = arena;
  // registered on the geometry it updates before anything is awaited: an older extraction again of it is stale from
  // now (`isCurrent`), not once this one has finished
  const extraction = nextExtraction++;
  if (geometry) latestExtractions.set(geometry, extraction);
  const surface = geometry?.arena.get(graphics);
  const last = geometry && lastCounts.get(geometry);
  // the last count scaled by the caller's estimates where they changed (another grid: a quality switch), not the last
  // surface's size reserved again (a finer one's, out of memory on a switch to a coarser)
  const given = estimateCount(estimate);
  const scale = last?.estimate && given !== undefined ? given / last.estimate : 1;
  const expected: IsosurfaceEstimate | undefined =
    last !== undefined
      ? {
          count: Math.ceil(last.count * scale * Headroom),
          vertices: Math.ceil(last.vertices * scale * Headroom),
        }
      : typeof estimate === 'function'
        ? estimate()
        : estimate;
  const expectedCount = typeof expected === 'object' ? expected.count : expected;
  const reservation =
    expected !== undefined
      ? await reserveVertexArenaPages(
          compute,
          getIsosurfaceSize(expected, primitive),
          surface,
          undefined,
          false,
          beside,
        )
      : undefined;
  const result = await extractReserved(extract, { primitive, surface, estimate: expected, reservation });
  if (!result) throw new Error('isosurface extraction skipped');
  const mesh = arena.createFromArena(
    toBound(expectedCount ?? 0, primitive, result.surface),
    groupCount,
    result.surface,
    compute,
    typeof boundingSphere === 'function' ? boundingSphere() : boundingSphere,
    geometry,
  );
  latestExtractions.set(mesh, extraction);

  // a newer extraction, or the mesh destroyed (which returns its pages)
  const isCurrent = () => latestExtractions.get(mesh) === extraction && mesh.arena.get(graphics) === result.surface;
  const checked = result.count.then(async (first) => {
    if (!isCurrent()) return;
    let state = first;
    // till it is extracted again: left so where that fails
    mesh.arena.incomplete = state.missingPages > 0 || !!state.inputIncomplete;
    let reextracted = false;
    let tooLarge = false;
    for (let i = 0; i < MaxReextractions && (state.missingPages > 0 || state.inputIncomplete); ++i) {
      const size = { count: state.count, vertices: state.vertices };
      // in its arena where none has the room: what draws it (a merged object, of one arena's buffers) regroups by arena
      // only in an update
      const again = await reserveVertexArenaPages(
        compute,
        getIsosurfaceSize(size, primitive),
        result.surface,
        undefined,
        true,
      );
      // pointless when no arena can take the pages (until surfaces are destroyed)
      if (!isCurrent() || (state.arenaFull && !again.fits)) {
        releaseVertexArenaPages(again);
        if (!isCurrent()) return;
        tooLarge = !isVertexArenaExhausted(compute);
        break;
      }
      if (isTimingMode) {
        const reason = state.inputIncomplete
          ? 'its input incomplete'
          : state.arenaFull
            ? 'the pages reserved first'
            : 'the page table sized to the count';
        console.log(`Isosurface extracted again: ${state.missingPages} pages missing, ${reason}`);
      }
      const extracted = await extractReserved(extract, {
        primitive,
        surface: result.surface,
        estimate: size,
        reservation: again,
        isCurrent,
      });
      // skipped, no longer current: its pages back
      if (!extracted) {
        releaseVertexArenaPages(again);
        return;
      }
      // the table grown, the arena changed; the bound at most its range again. The data's capacity kept: its data by
      // vertex made again once the count is read back (`reextracted`), drawn till then with the stride it was made with
      if (isCurrent()) {
        mesh.arena.rebind(extracted.surface, true);
        const bound = toBound(arena.getCount(mesh), primitive, extracted.surface);
        if (bound < arena.getCount(mesh)) arena.setCount(mesh, bound);
      }
      state = await extracted.count;
      if (!isCurrent()) return;
      reextracted = true;
    }
    mesh.arena.incomplete = state.missingPages > 0 || !!state.inputIncomplete;
    if (mesh.arena.incomplete) {
      reportIncompleteSurface(graphics, state.missingPages * state.pageBytes, tooLarge, state.inputIncomplete);
    }
    const { count, drawn, pages } = state;
    lastCounts.set(mesh, { count, vertices: state.vertices, estimate: given });
    // the upper bound, for draws without the GPU count and the samples of data derived from the vertices (e.g.
    // smoothing, which then left out the vertices beyond it)
    const beyondBound = drawn > arena.getCount(mesh);
    if (beyondBound) arena.setCount(mesh, toBound(drawn, primitive, result.surface));
    // the count known: drawn directly, not with the count on the GPU; the range of its triangles trimmed to it
    trimArenaTriangles(result.surface, Math.ceil(drawn / getPrimitiveVertices(primitive)));
    const byteCount = pages * state.pageBytes + result.surface.tableWords * 4 + getTriangleByteCount(result.surface);
    mesh.arena.setDrawnCount(drawn, byteCount);
    // more vertices than the data's pages (the estimate's) hold: its data sized to the count
    const dataGrown = mesh.arena.fitDataPages(pages);
    // data derived from incomplete vertices
    if (reextracted || beyondBound || dataGrown) mesh.arena.reextracted();
  });
  graphics.resources.pending.track(checked, 'isosurface vertex count');
  mesh.arena.extracted = checked.catch(() => {});
  return mesh;
}

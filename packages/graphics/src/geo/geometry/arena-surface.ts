/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author Alexander Rose <alexander.rose@weirdbyte.de>
 */

import { ValueCell } from '@molstar/core/util';
import type { ComputeContext, DrawIndirect, StorageBuffer } from '@molstar/graphics/gl/compute';
import {
  type ArenaAllocation,
  destroyArenaAllocation,
  fitArenaDataPages,
  NoLocalIndex,
  onVertexArenaGrow,
  readArenaVertices,
  releaseRetiredTables,
} from '@molstar/graphics/gl/compute/marching-cubes/arena';
import type { IsosurfacePrimitive } from '@molstar/graphics/gl/compute/marching-cubes/compute';
import type { GraphicsContext } from '@molstar/graphics/gl/context';

/**
 * Of the drawn items of an arena surface, per item end (3 a triangle, 2 a line: start, end), as `readArenaVertices`
 * reads them: positions (`w` 1), normals and groups (packed rgba bytes, as group textures hold them); `vertexCount`
 * the ends
 */
export type ArenaSurfaceData = Awaited<ReturnType<typeof readArenaVertices>>;

/** Of an arena surface, per vertex by its index in the surface (`ArenaSurface.localPositions`) */
export type ArenaSurfaceVertices = { vertices: Float32Array; normals: Float32Array; present: Uint8Array };

/**
 * An isosurface in pages of the vertex arena of a compute context (WebGPU, `extractArenaIsosurface`), of triangles
 * or lines (`primitive`), held by the geometry drawn from it (`TextureMesh`, `Lines`) beside its own data: the page
 * table and the arena's buffers as render values (`active` is `dIsoArena`), the surface kept for the next extraction
 * and its pages returned by `destroy`, the count read back, and the items' ends read back on request. Counts are of
 * the drawn vertices: 3 a triangle, 6 a line.
 */
export class ArenaSurface {
  /** whether the geometry is drawn from the arena (`dIsoArena`), else from its own data */
  readonly active = ValueCell.create(false);
  /** the table buffer of the surface's arena (`sIsoTable`), another buffer once it grew */
  readonly table = ValueCell.create<StorageBuffer | undefined>(undefined);
  /** the surface's page table's first word in `table` (`uIsoTableBase`) */
  readonly tableBase = ValueCell.create(0);
  /**
   * the vertices of its data pages (`uIsoVertexCapacity`: `ArenaAllocation.dataPages` times their size, its estimate's
   * when placed, grown to its count's once read back larger: `fitDataPages`): an upper bound of its vertex count, the
   * size of data by its vertices (`vertex`, `vertexInstance`), whose vertex index is its index in the surface
   * (`isoLocalIndex`)
   */
  readonly vertexCapacity = ValueCell.create(0);
  /** the vertices of the surface's arena (`sIsoVertices`), another buffer once the arena grew */
  readonly vertices = ValueCell.create<StorageBuffer | undefined>(undefined);
  /**
   * per page of the surface's arena its index in its surface's table (`sIsoPageIndex`): a vertex's index in the
   * surface from its slot (`isoLocalIndex`), the data index of its vertices; another buffer once the arena grew
   */
  readonly pageIndex = ValueCell.create<StorageBuffer | undefined>(undefined);
  /**
   * the triangles of the surface's arena (`isoIndices` of a texture mesh: its index buffer; `sIsoTriangles` of lines),
   * another buffer once grown; the surface's range in it from the table (`IsosurfaceTableTriangleBase`)
   */
  readonly triangles = ValueCell.create<StorageBuffer | undefined>(undefined);
  /**
   * the drawn count in the surface's draw arguments, until it is read back (`setDrawnCount`); triangles drawn indexed
   * from the first index of the surface's range (`DrawIndirect.firstIndex`)
   */
  readonly drawIndirect = ValueCell.create<DrawIndirect | undefined>(undefined);
  /** the groups of the surface */
  groupCount = 0;
  /** the exact drawn count, once read back after the extraction */
  readCount: number | undefined = undefined;
  /** bytes of the surface's pages and page table, once read back */
  byteCount: number | undefined = undefined;
  /** by its count read back: part of it left out, its field's or for want of room in the arenas (drawn as far as it holds) */
  incomplete = false;
  /** settles once the surface is final: after the count check and any re-extraction */
  extracted: Promise<void> | undefined = undefined;

  private allocation: { surface: ArenaAllocation; compute: ComputeContext; unsubscribe: () => void } | undefined;
  private readonly handlers = new Map<string, () => void>();
  /** the arena the cells were bound to last (`rebind`) */
  private boundArena: object | undefined;
  private data: ArenaSurfaceData | undefined;
  private local: ArenaSurfaceVertices | undefined;
  /** bumped by each extraction: a read back of an earlier one is not kept */
  private generation = 0;
  /** the readers holding it (`hold`), and whether it was destroyed meanwhile */
  private holds = 0;
  private destroyWanted = false;

  constructor(readonly primitive: IsosurfacePrimitive) {}

  /** Another number once extracted anew or again (`bind`, `reextracted`): what was derived from it is of an earlier one */
  get extraction() {
    return this.generation;
  }

  /** The vertex arena the surface's pages are in (a merged object's members are of one, its key) */
  get vertexArena(): object | undefined {
    return this.allocation?.surface.arena;
  }

  /**
   * Whether the geometry may be drawn with `graphics`: not from the vertex arena of another context (a restore or a
   * backend switch, its buffers that context's), see `GeometryUtils.isCompatible`
   */
  isCompatible(graphics: GraphicsContext) {
    return !this.active.ref.value || this.allocation?.compute === graphics.compute;
  }

  /** The surface in the vertex arena of `graphics` to reuse; one of another context is dropped, not destroyed */
  get(graphics: GraphicsContext) {
    if (this.allocation && this.allocation.compute !== graphics.compute) {
      this.allocation.unsubscribe();
      this.allocation = undefined;
    }
    return this.allocation?.surface;
  }

  /**
   * Draws from `surface`, just extracted into an arena of `compute` (indirectly, until the count is read back): the
   * count and the items read back before are dropped
   */
  bind(surface: ArenaAllocation, compute: ComputeContext, groupCount: number) {
    if (this.allocation?.compute !== compute) {
      this.allocation?.unsubscribe();
      // an arena's buffers replaced when it grew (its vertices, its table buffer)
      const unsubscribe = onVertexArenaGrow(compute, () => {
        if (!this.allocation) return;
        ValueCell.updateIfChanged(this.vertices, this.allocation.surface.arena.vertices.ref.value);
        ValueCell.updateIfChanged(this.pageIndex, this.allocation.surface.arena.pageIndex.ref.value);
        ValueCell.updateIfChanged(this.triangles, this.allocation.surface.arena.triangles.ref.value);
        ValueCell.updateIfChanged(this.table, this.allocation.surface.table);
      });
      this.allocation = { surface, compute, unsubscribe };
    } else {
      this.allocation.surface = surface;
    }
    this.generation += 1;
    this.destroyWanted = false;
    this.groupCount = groupCount;
    this.readCount = undefined;
    this.byteCount = undefined;
    this.incomplete = false;
    this.extracted = undefined;
    this.data = undefined;
    this.local = undefined;
    ValueCell.update(this.drawIndirect, {
      buffer: surface.drawArgs,
      byteOffset: 0,
      firstIndex: this.firstIndex(surface),
    });
    this.rebind(surface);
    ValueCell.updateIfChanged(this.active, true);
  }

  /** The first index of the range of `surface`'s triangles, drawn indexed; lines unindexed */
  private firstIndex(surface: ArenaAllocation) {
    return this.primitive === 'triangles' ? surface.triangleBase * 3 : undefined;
  }

  /**
   * Binds the current page table of `surface` (grown for a larger count, see `extractArenaIsosurface`), the vertices
   * and triangles of its arena (another after a move) and its range of triangles, and releases the ranges it grew out
   * of. `keepCapacity`: the data's vertex capacity kept (an extraction again, its count not read back: the data by
   * vertex laid out with the capacity as made, till `fitDataPages` before it is made again)
   */
  rebind(surface: ArenaAllocation, keepCapacity = false) {
    ValueCell.updateIfChanged(this.table, surface.table);
    ValueCell.updateIfChanged(this.tableBase, surface.tableBase);
    if (!keepCapacity) ValueCell.updateIfChanged(this.vertexCapacity, surface.dataPages << surface.arena.pageShift);
    ValueCell.updateIfChanged(this.vertices, surface.arena.vertices.ref.value);
    ValueCell.updateIfChanged(this.pageIndex, surface.arena.pageIndex.ref.value);
    ValueCell.updateIfChanged(this.triangles, surface.arena.triangles.ref.value);
    // in another arena its arguments advanced even where they are the same (its table base and first index those of
    // the old one): what draws it from one arena's buffers (a merged object) reads its arena again with them
    const moved = this.boundArena !== undefined && this.boundArena !== surface.arena;
    this.boundArena = surface.arena;
    const args = this.drawIndirect.ref.value;
    const firstIndex = this.firstIndex(surface);
    if (args && (moved || args.firstIndex !== firstIndex)) ValueCell.update(this.drawIndirect, { ...args, firstIndex });
    releaseRetiredTables(surface);
  }

  /**
   * The drawn count read back after the extraction, and the bytes of the surface: drawn directly with the count from
   * then on, until the next extraction draws indirectly again (`bind`). An indirect draw costs far more GPU time than a
   * direct one in Chrome; with hundreds of surfaces, several passes a frame, they took most of it (3j3q, 1356 surfaces:
   * 105–540 ms a frame against 25 ms drawn directly).
   */
  setDrawnCount(count: number, byteCount: number) {
    this.readCount = count;
    this.byteCount = byteCount;
    const args = this.drawIndirect.ref.value;
    if (args && args.count !== count) ValueCell.update(this.drawIndirect, { ...args, count });
  }

  /**
   * Grows the data pages (`vertexCapacity`) to the surface's `pages` read back where more than its estimate's, the
   * capacity an extraction again kept (`rebind`) set: whether it changed (the data derived from its vertices then to be
   * made again, `reextracted`)
   */
  fitDataPages(pages: number) {
    const surface = this.allocation?.surface;
    if (!surface) return false;
    fitArenaDataPages(surface, pages);
    const capacity = surface.dataPages << surface.arena.pageShift;
    if (capacity === this.vertexCapacity.ref.value) return false;
    ValueCell.update(this.vertexCapacity, capacity);
    return true;
  }

  /**
   * Stops drawing from the arena (the geometry drawn from its own data again, e.g. after a switch to WebGL): the
   * surface kept for reuse (`get`) or returned by `destroy`
   */
  deactivate() {
    this.data = undefined;
    this.local = undefined;
    if (!this.active.ref.value) return;
    ValueCell.update(this.active, false);
    ValueCell.update(this.table, undefined);
    ValueCell.update(this.vertices, undefined);
    ValueCell.update(this.pageIndex, undefined);
    ValueCell.update(this.triangles, undefined);
    ValueCell.update(this.drawIndirect, undefined);
  }

  /**
   * Keeps the surface's pages till the function returned is called, `destroy` meanwhile done then: for a reader of
   * many surfaces one after another, whose owner may let one go before its turn (a level of detail, geo-export)
   */
  hold() {
    this.holds += 1;
    let released = false;
    return () => {
      if (released) return;
      released = true;
      this.holds -= 1;
      if (this.holds === 0 && this.destroyWanted) this.destroy();
    };
  }

  /**
   * Returns the surface's pages to its arena (in queue order), once no reader holds it (`hold`); its draw arguments
   * are destroyed with it
   */
  destroy() {
    this.data = undefined;
    this.local = undefined;
    if (!this.allocation) return;
    this.destroyWanted = this.holds > 0;
    if (this.destroyWanted) return;
    destroyArenaAllocation(this.allocation.compute, this.allocation.surface);
    this.allocation.unsubscribe();
    this.allocation = undefined;
  }

  /** Sets the handler of `kind` called after the surface was extracted again (data derived from its vertices) */
  setReextractionHandler(kind: string, handler: () => void) {
    this.handlers.set(kind, handler);
  }

  /** The surface was extracted again into its pages: the items read back dropped, the handlers called */
  reextracted() {
    this.generation += 1;
    this.data = undefined;
    this.local = undefined;
    for (const handler of this.handlers.values()) handler();
  }

  /**
   * Reads the ends of the drawn items back: of the count read back, else of `upperBound` (3 a triangle, 6 a line);
   * undefined when not drawn from the arena
   */
  async read(compute: ComputeContext, upperBound: number): Promise<ArenaSurfaceData | undefined> {
    const surface = this.allocation?.surface;
    if (!this.active.ref.value || !this.table.ref.value || !this.vertices.ref.value || !surface) return;
    // the arena's buffers as they are at each read (`bind` subscribed to their growth): the table buffer too, which
    // another surface's table range may grow between the header's read and the ids'
    const table = this.table;
    const source = {
      get table() {
        return table.ref.value!;
      },
      tableBase: surface.tableBase,
      vertices: () => this.vertices.ref.value!,
      triangles: () => this.triangles.ref.value!,
    };
    return readArenaVertices(compute, source, this.readCount ?? upperBound, this.primitive);
  }

  /** The ends of the drawn items, once read back (`prepare`), for the position iterator */
  get positions() {
    return this.data;
  }

  /**
   * The vertices read back (`positions`) by their index in the surface (`isoLocalIndex`, the data index of a texture
   * mesh's vertices): `vertexCapacity` of them, `present` 0 where a slot is drawn by no item (unused, or past the count)
   */
  get localPositions(): ArenaSurfaceVertices | undefined {
    if (this.local || !this.data) return this.local;
    const { vertices, normals, localIndices, vertexCount } = this.data;
    const capacity = this.vertexCapacity.ref.value;
    const local = {
      vertices: new Float32Array(capacity * 4),
      normals: new Float32Array(capacity * 4),
      present: new Uint8Array(capacity),
    };
    for (let i = 0; i < vertexCount; ++i) {
      const v = localIndices[i];
      if (v === NoLocalIndex || v >= capacity || local.present[v]) continue;
      local.present[v] = 1;
      local.vertices.set(vertices.subarray(i * 4, i * 4 + 4), v * 4);
      local.normals.set(normals.subarray(i * 4, i * 4 + 4), v * 4);
    }
    return (this.local = local);
  }

  /**
   * Reads the ends of the drawn items back for the position iterator (`positions`), once the surface is final
   * (`extracted`); undefined when they are read or not drawn from the arena
   */
  prepare(graphics: GraphicsContext | undefined, upperBound: number): Promise<void> | undefined {
    const compute = graphics?.compute;
    if (!compute || !this.active.ref.value || this.data) return;
    const read = async () => {
      // of the latest extraction once final: one bound while an earlier settled waited for in turn (its count read
      // back, not read to the upper bound before it)
      for (let waited = this.extracted; waited; waited = this.extracted === waited ? undefined : this.extracted) {
        await waited;
      }
      // of the final surface: a re-extraction before it settled is not one meanwhile
      const generation = this.generation;
      const data = await this.read(compute, upperBound);
      // a newer extraction meanwhile: its own read back
      if (generation === this.generation) {
        this.data = data;
        this.local = undefined;
      }
    };
    return read();
  }

  /**
   * The arena surface of render values drawn from one (their `meta` the geometry's, holding it as `arena`), for what
   * reads them without the geometry (geo-export, color smoothing)
   */
  static fromValues(values: { readonly meta: ValueCell<unknown> }) {
    const arena = (values.meta.ref.value as { arena?: ArenaSurface } | undefined)?.arena;
    return arena?.active.ref.value ? arena : undefined;
  }
}

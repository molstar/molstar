/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 * @author Alexander Rose <alexander.rose@weirdbyte.de>
 */

import { setImmediate } from 'node:timers/promises';
import { Subject } from 'rxjs';
import { describe, expect, it, vi } from 'vitest';
import { Sphere3D } from '@molstar/core/math/geometry';
import type { ComputeContext, StorageBuffer } from '@molstar/graphics/gl/compute';
import { IsosurfacePageSize, IsosurfaceVertexBytes } from '@molstar/graphics/gl/compute/marching-cubes/page-size';
import {
  type ArenaAllocation,
  type ArenaExtractionCount,
  getVertexArenas,
} from '@molstar/graphics/gl/compute/marching-cubes/arena';
import type { GraphicsContext } from '@molstar/graphics/gl/context';
import { computeTextureMeshIsosurface, type IsosurfaceExtraction } from '../compute-isosurface.js';

function fakeBuffer(byteLength = 16): StorageBuffer {
  return {
    id: 0,
    byteLength,
    write: () => {},
    clear: () => {},
    copyTo: () => {},
    readAsync: async () => new ArrayBuffer(byteLength),
    getByteCount: () => byteLength,
    destroy: () => {},
  };
}

/**
 * A compute context for the vertex arena's bookkeeping: buffers and kernels that do nothing; `maxStorageBufferSize`
 * bounds the arena's pages (64, of a new arena, at 3 MiB)
 */
function fakeGraphics(maxStorageBufferSize = 1 << 30) {
  const compute = {
    maxStorageBufferSize,
    createBuffer: (byteLength: number) => fakeBuffer(byteLength),
    tryCreateBuffer: async (byteLength: number) => fakeBuffer(byteLength),
    tryCreateBuffers: async (specs: { byteLength: number }[]) => specs.map((s) => fakeBuffer(s.byteLength)),
    createKernel: () => ({ dispatch: () => {}, destroy: () => {} }),
    beginComputePass: () => {},
    endComputePass: () => {},
  } as unknown as ComputeContext;
  return {
    compute,
    resources: { pending: { track: () => {} }, outOfMemory: new Subject<string>() },
  } as unknown as GraphicsContext & { compute: ComputeContext };
}

/**
 * Extractions as `extractArenaIsosurface` does them: into the surface given (its table and draw arguments reused, as
 * for a mesh extracted again), else a new one of `triangleCapacity` triangles (by default one holding every count
 * here); each extraction's count is read back when `resolve` is called for it
 */
function fakeExtractions(compute: ComputeContext, triangleCapacity = 1 << 20) {
  const pending: ((count: ArenaExtractionCount) => void)[] = [];
  const extract: IsosurfaceExtraction = async ({ surface }) => {
    const [arena] = getVertexArenas(compute);
    const s = (surface ?? {
      arena,
      table: fakeBuffer(),
      triangleBase: 0,
      triangleCapacity,
      retired: [],
      drawArgs: fakeBuffer(),
      pages: 0,
      vertexCapacity: 1 << 30,
    }) as ArenaAllocation;
    // its data's pages a page more each extraction (an extraction again sized to the count read back)
    s.dataPages = (s.dataPages ?? 0) + 1;
    return {
      surface: s,
      drawIndirect: { buffer: s.drawArgs, byteOffset: 0 },
      count: new Promise<ArenaExtractionCount>((r) => pending.push(r)),
    };
  };
  /** the count of the `i`th extraction, `missingPages` of its pages not available (`arenaFull`: for want of free pages) */
  const resolve = async (i: number, drawn: number, missingPages = 0, arenaFull = false, inputIncomplete = false) => {
    const vertices = Math.ceil(drawn / 6);
    const pageBytes = IsosurfacePageSize * IsosurfaceVertexBytes;
    pending[i]({
      count: drawn,
      vertices,
      drawn: missingPages ? 0 : drawn,
      pages: 1,
      missingPages,
      pageBytes,
      arenaFull,
      inputIncomplete,
    });
    // the readback's handling: reservations in turn (a promise chain) before an extraction again
    await setImmediate(); // node's: the fake timers below never hold it
  };
  return { extract, resolve, calls: () => pending.length };
}

// GPU surfaces are drawn with the count on the GPU until it is read back, then directly with it: indirect draws cost
// much more GPU time in Chrome, over hundreds of surfaces most of a frame (`ArenaSurface.setDrawnCount`)
describe('compute isosurface draws', () => {
  it('draws indirectly until the vertex count is read back, then directly with it', async () => {
    const graphics = fakeGraphics();
    const x = fakeExtractions(graphics.compute);
    const mesh = await computeTextureMeshIsosurface(graphics, x.extract, 1, Sphere3D(), undefined, 9000);
    const args = mesh.arena.drawIndirect.ref.value!;
    expect(args.count).toBeUndefined();
    expect(mesh.vertexCount).toBe(9000);

    await x.resolve(0, 4242);
    expect(mesh.arena.drawIndirect.ref.value?.buffer).toBe(args.buffer);
    expect(mesh.arena.drawIndirect.ref.value?.count).toBe(4242);
    // the upper bound stays: the stride of vertex-instance data laid out with it
    expect(mesh.vertexCount).toBe(9000);
    expect(mesh.vertexCountCell.ref.value).toBe(9000);
  });

  it("draws an upper bound at most its range's triangles (a range halved at the limit or left short)", async () => {
    const graphics = fakeGraphics();
    const x = fakeExtractions(graphics.compute, 1000);
    const mesh = await computeTextureMeshIsosurface(graphics, x.extract, 1, Sphere3D(), undefined, 9000);
    // not the estimate's 9000 vertices: a draw of more reads the next range (another surface's triangles)
    expect(mesh.vertexCount).toBe(3000);
    await x.resolve(0, 2400);
    expect(mesh.arena.drawIndirect.ref.value?.count).toBe(2400);
    expect(mesh.vertexCount).toBe(3000);
  });

  it('draws indirectly again when the mesh is extracted again into the same draw arguments', async () => {
    const graphics = fakeGraphics();
    const x = fakeExtractions(graphics.compute);
    const mesh = await computeTextureMeshIsosurface(graphics, x.extract, 1, Sphere3D(), undefined, 9000);
    const buffer = mesh.arena.drawIndirect.ref.value!.buffer;
    await x.resolve(0, 4242);

    const again = await computeTextureMeshIsosurface(graphics, x.extract, 1, Sphere3D(), mesh);
    expect(again).toBe(mesh);
    // the same surface and arguments buffer, the count of the previous extraction dropped
    expect(mesh.arena.drawIndirect.ref.value?.buffer).toBe(buffer);
    expect(mesh.arena.drawIndirect.ref.value?.count).toBeUndefined();
    await x.resolve(1, 5001);
    expect(mesh.arena.drawIndirect.ref.value?.count).toBe(5001);
  });

  it('ignores the count of an extraction a newer one replaced', async () => {
    const graphics = fakeGraphics();
    const x = fakeExtractions(graphics.compute);
    const mesh = await computeTextureMeshIsosurface(graphics, x.extract, 1, Sphere3D(), undefined, 9000);
    await computeTextureMeshIsosurface(graphics, x.extract, 1, Sphere3D(), mesh, 9000);
    // the first count arrives after the second extraction started into the same surface: only the extraction is newer
    await x.resolve(0, 100);
    expect(mesh.arena.drawIndirect.ref.value?.count).toBeUndefined();
    await x.resolve(1, 300);
    expect(mesh.arena.drawIndirect.ref.value?.count).toBe(300);
  });

  it('draws the count of the extraction run again after the arena grew, not of the incomplete one', async () => {
    const graphics = fakeGraphics();
    const x = fakeExtractions(graphics.compute);
    const mesh = await computeTextureMeshIsosurface(graphics, x.extract, 1, Sphere3D(), undefined, 3000);
    await x.resolve(0, 12_000, 2);
    expect(x.calls()).toBe(2);
    expect(mesh.arena.drawIndirect.ref.value?.count).toBeUndefined();
    await x.resolve(1, 12_000);
    expect(mesh.arena.drawIndirect.ref.value?.count).toBe(12_000);
    // beyond the estimate: the upper bound grew to it
    expect(mesh.vertexCount).toBe(12_000);
  });

  it("keeps the data's vertex capacity of the extraction that made it till the data is made again", async () => {
    const graphics = fakeGraphics();
    const x = fakeExtractions(graphics.compute);
    const mesh = await computeTextureMeshIsosurface(graphics, x.extract, 1, Sphere3D(), undefined, 3000);
    const capacity = mesh.arena.vertexCapacity.ref.value;
    expect(capacity).toBeGreaterThan(0);
    const remade: number[] = [];
    mesh.arena.setReextractionHandler('test', () => remade.push(mesh.arena.vertexCapacity.ref.value));
    await x.resolve(0, 12_000, 2);
    expect(x.calls()).toBe(2);
    // extracted again into more pages, its count not read back yet: drawn with the data made for the first, its stride
    // (the instances' data) that one's
    expect(mesh.arena.vertexCapacity.ref.value).toBe(capacity);
    expect(remade).toEqual([]);
    await x.resolve(1, 12_000);
    // the capacity the new one's as its data is made again
    expect(remade).toEqual([2 * capacity]);
    expect(mesh.arena.vertexCapacity.ref.value).toBe(2 * capacity);
  });

  it('reads the vertices back once the latest extraction is final, not as an earlier one settles', async () => {
    const graphics = fakeGraphics();
    const x = fakeExtractions(graphics.compute);
    const mesh = await computeTextureMeshIsosurface(graphics, x.extract, 1, Sphere3D(), undefined, 9000);
    // the count each read is made with (the count read back, else the upper bound)
    const counts: (number | undefined)[] = [];
    vi.spyOn(mesh.arena, 'read').mockImplementation(async () => {
      counts.push(mesh.arena.readCount);
      return undefined;
    });
    const prepared = mesh.arena.prepare(graphics, 9000);
    // extracted again before the first settled: the read waits for this one
    await computeTextureMeshIsosurface(graphics, x.extract, 1, Sphere3D(), mesh, 9000);
    await x.resolve(0, 4242);
    expect(counts).toEqual([]);
    await x.resolve(1, 5001);
    await prepared;
    expect(counts).toEqual([5001]);
  });

  it('draws a surface the arena at its limit lacks pages for as far as it got, and reports it once', async () => {
    vi.useFakeTimers();
    // the 64 pages of a new arena, the most the storage buffer allows (of small pages 512: neither holds the surface)
    const graphics = fakeGraphics(64 * IsosurfacePageSize * IsosurfaceVertexBytes);
    const reports: string[] = [];
    graphics.resources.outOfMemory.subscribe((m) => reports.push(m));
    const x = fakeExtractions(graphics.compute);
    const a = await computeTextureMeshIsosurface(graphics, x.extract, 1, Sphere3D(), undefined, 3000);
    const b = await computeTextureMeshIsosurface(graphics, x.extract, 1, Sphere3D(), undefined, 3000);
    // 300 K vertices: 74 pages
    await x.resolve(0, 1_800_000, 100, true);
    await x.resolve(1, 1_800_000, 100, true);
    // not extracted again: the arena can't grow and has fewer free pages than missing
    expect(x.calls()).toBe(2);
    for (const mesh of [a, b]) expect(mesh.arena.drawIndirect.ref.value?.count).toBe(0);
    expect(reports).toEqual([]);
    await vi.runAllTimersAsync();
    expect(reports).toHaveLength(1);
    expect(reports[0]).toMatch(/^Not enough GPU memory: 2 surfaces drawn incomplete/);
  });

  it('reports a surface whose field stays incomplete after the extractions again', async () => {
    vi.useFakeTimers();
    const graphics = fakeGraphics();
    const reports: string[] = [];
    graphics.resources.outOfMemory.subscribe((m) => reports.push(m));
    const x = fakeExtractions(graphics.compute);
    await computeTextureMeshIsosurface(graphics, x.extract, 1, Sphere3D(), undefined, 3000);
    // its field short of a capacity each time: the first and two again
    for (let i = 0; i < 3; ++i) await x.resolve(i, 2400, 0, false, true);
    expect(x.calls()).toBe(3);
    await vi.runAllTimersAsync();
    expect(reports).toHaveLength(1);
    expect(reports[0]).toMatch(/^1 surface drawn incomplete: its field/);
  });

  it('tells a surface with parts missing from its first count on, also where extracting it again fails', async () => {
    const graphics = fakeGraphics();
    const x = fakeExtractions(graphics.compute);
    const extract: IsosurfaceExtraction = (request) => {
      if (x.calls() > 0) return Promise.reject(new Error('extraction failed'));
      return x.extract(request);
    };
    const mesh = await computeTextureMeshIsosurface(graphics, extract, 1, Sphere3D(), undefined, 3000);
    expect(mesh.arena.incomplete).toBe(false);
    await x.resolve(0, 12_000, 2);
    await mesh.arena.extracted;
    expect(mesh.arena.incomplete).toBe(true);
  });

  it('draws an empty surface directly, with no vertices', async () => {
    const graphics = fakeGraphics();
    const x = fakeExtractions(graphics.compute);
    const mesh = await computeTextureMeshIsosurface(graphics, x.extract, 1, Sphere3D(), undefined, 3000);
    await x.resolve(0, 0);
    expect(mesh.arena.drawIndirect.ref.value?.count).toBe(0);
  });
});

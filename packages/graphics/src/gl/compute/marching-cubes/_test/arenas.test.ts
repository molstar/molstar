/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author Alexander Rose <alexander.rose@weirdbyte.de>
 * @author David Sehnal <david.sehnal@gmail.com>
 */

import { describe, expect, it, vi } from 'vitest';
import { Mat4, Vec3 } from '@molstar/core/math/linear-algebra';
import type { ComputeContext, StorageBuffer } from '../../../compute.js';
import {
  extractArenaIsosurface,
  extractArenaIsosurfaces,
  destroyArenaAllocation,
  getArenaSizePages,
  getAvailablePages,
  getIsosurfaceSize,
  growVertexArena,
  hasVertexArenaRoom,
  isVertexArenaExhausted,
  expectVertexArenaSurfaces,
  getVertexArenas,
  holdVertexArena,
  LargePageShift,
  SmallPageShift,
  onVertexArenaGrow,
  releaseIdleVertexArenas,
  releaseRetiredTables,
  releaseVertexArenaPages,
  reserveVertexArenaPages,
  trimArenaTriangles,
  type ArenaAllocation,
} from '../arena.js';

function fakeBuffer(byteLength = 16): StorageBuffer & { destroyed: boolean } {
  const buffer = {
    id: 0,
    byteLength,
    destroyed: false,
    write: () => {},
    clear: () => {},
    copyTo: () => {},
    readAsync: async () => new ArrayBuffer(byteLength),
    getByteCount: () => byteLength,
    destroy: () => {
      buffer.destroyed = true;
    },
  };
  return buffer;
}

/** A compute context for the arenas' bookkeeping: buffers and kernels that do nothing, read back as zeros */
function fakeCompute() {
  return {
    maxStorageBufferSize: 1 << 30,
    createBuffer: (byteLength: number) => fakeBuffer(byteLength),
    tryCreateBuffer: async (byteLength: number) => fakeBuffer(byteLength),
    tryCreateBuffers: async (specs: { byteLength: number }[]) => specs.map((s) => fakeBuffer(s.byteLength)),
    createKernel: () => ({ dispatch: () => {}, dispatchIndirect: () => {}, destroy: () => {} }),
    hasKernels: () => true,
    beginComputePass: () => {},
    endComputePass: () => {},
  } as unknown as ComputeContext;
}

/** More than an arena of 256 MiB holds (6000 pages of 4 K vertices): an arena of its own */
const LargeSize = { vertices: 6000 * 2 ** LargePageShift, triangles: 0 };

const extract = (compute: ComputeContext, reservation: Awaited<ReturnType<typeof reserveVertexArenaPages>>) => {
  const input = { kind: 'buffer', volume: fakeBuffer(4), strides: Vec3.create(1, 1, 1) } as const;
  const dim = Vec3.create(2, 2, 2);
  return extractArenaIsosurface(compute, input, dim, 0, Mat4.identity(), false, undefined, 1, undefined, reservation);
};

/** The first arena of `compute`, as a surface placed without a reservation makes it, its surface destroyed: empty */
async function firstArena(compute: ComputeContext) {
  const result = await extract(compute, undefined as never);
  await result.count;
  destroyArenaAllocation(compute, result.surface);
  return result.surface.arena;
}

// Arenas beyond the first are 256 MiB or more: released once unused, but not between the frames of a trajectory
// played back, whose surfaces may be created again each frame
describe('vertex arenas', () => {
  it('releases an arena without reservations or surfaces after a while, keeps it when used again in between', async () => {
    vi.useFakeTimers({ toFake: ['setTimeout', 'clearTimeout'] });
    const compute = fakeCompute();
    const first = await reserveVertexArenaPages(compute, LargeSize);
    const { arena } = first;
    // an arena of its own: none made for reading the arenas, nor one of small large pages beside it
    expect(getVertexArenas(compute)).toEqual([arena]);
    releaseVertexArenaPages(first);
    vi.advanceTimersByTime(2900);
    expect(getVertexArenas(compute)).toContain(arena);

    // the next frame's surface takes the pages again
    const again = await reserveVertexArenaPages(compute, LargeSize);
    expect(again.arena).toBe(arena);
    vi.advanceTimersByTime(10_000);
    expect(getVertexArenas(compute)).toContain(arena);

    releaseVertexArenaPages(again);
    vi.advanceTimersByTime(3000);
    expect(getVertexArenas(compute)).not.toContain(arena);
    expect((arena.vertices.ref.value as ReturnType<typeof fakeBuffer>).destroyed).toBe(true);
  });

  it('keeps an arena while a surface has pages there, releases it after the surface is destroyed', async () => {
    vi.useFakeTimers({ toFake: ['setTimeout', 'clearTimeout'] });
    const compute = fakeCompute();
    const result = await extract(compute, await reserveVertexArenaPages(compute, LargeSize));
    const { arena } = result.surface;
    // the reservation returned with the count read back, the surface's pages still there
    await result.count;
    vi.advanceTimersByTime(10_000);
    expect(getVertexArenas(compute)).toContain(arena);

    destroyArenaAllocation(compute, result.surface);
    vi.advanceTimersByTime(3000);
    expect(getVertexArenas(compute)).not.toContain(arena);
  });

  it('keeps an arena held by an object binding its buffers after its surfaces left, releases it once let go', async () => {
    vi.useFakeTimers({ toFake: ['setTimeout', 'clearTimeout'] });
    const compute = fakeCompute();
    const result = await extract(compute, await reserveVertexArenaPages(compute, LargeSize));
    const { arena } = result.surface;
    await result.count;
    const release = holdVertexArena(arena);
    // its last surface gone (moved to another arena): the object still draws from its buffers
    destroyArenaAllocation(compute, result.surface);
    vi.advanceTimersByTime(10_000);
    releaseIdleVertexArenas(compute);
    expect(getVertexArenas(compute)).toContain(arena);
    expect((arena.vertices.ref.value as ReturnType<typeof fakeBuffer>).destroyed).toBe(false);

    release();
    // once: a second call does not let go of another's hold
    release();
    expect(arena.holds).toBe(0);
    vi.advanceTimersByTime(3000);
    expect(getVertexArenas(compute)).not.toContain(arena);
  });

  it('releases the idle arenas at once when asked, keeps those with surfaces or reservations', async () => {
    vi.useFakeTimers({ toFake: ['setTimeout', 'clearTimeout'] });
    const compute = fakeCompute();
    const used = await extract(compute, await reserveVertexArenaPages(compute, LargeSize));
    await used.count;
    const reserved = await reserveVertexArenaPages(compute, LargeSize);
    const idle = await reserveVertexArenaPages(compute, LargeSize);
    releaseVertexArenaPages(idle);
    expect(new Set([used.surface.arena, reserved.arena, idle.arena]).size).toBe(3);
    expect(getVertexArenas(compute)).toHaveLength(3);

    releaseIdleVertexArenas(compute);
    const arenas = getVertexArenas(compute);
    expect(arenas).toContain(used.surface.arena);
    expect(arenas).toContain(reserved.arena);
    expect(arenas).not.toContain(idle.arena);
    expect((idle.arena.vertices.ref.value as ReturnType<typeof fakeBuffer>).destroyed).toBe(true);
    // its timer cleared: nothing released later twice
    vi.advanceTimersByTime(10_000);
    expect(getVertexArenas(compute)).toContain(used.surface.arena);

    releaseVertexArenaPages(reserved);
    destroyArenaAllocation(compute, used.surface);
    releaseIdleVertexArenas(compute);
    // none kept (a first one made again by the next surface)
    expect(getVertexArenas(compute)).toHaveLength(0);
  });

  it('grows an arena once for the reservations queued together, not by each', async () => {
    // 20 surfaces of 100 large pages each (and their triangles): 2000 pages, in an arena of 256 MiB
    const size = { vertices: 100 * 2 ** LargePageShift, triangles: 600_000 };
    const grownBy = async (reserve: (compute: ComputeContext) => Promise<unknown>) => {
      const compute = fakeCompute();
      // the first arena there, small: grown for them
      const arena = await firstArena(compute);
      let grown = 0;
      onVertexArenaGrow(compute, () => {
        grown += 1;
      });
      await reserve(compute);
      expect(getVertexArenas(compute)).toEqual([arena]);
      return { grown, arena };
    };
    const together = await grownBy((compute) =>
      Promise.all(Array.from({ length: 20 }, () => reserveVertexArenaPages(compute, size))),
    );
    const inTurn = await grownBy(async (compute) => {
      for (let i = 0; i < 20; ++i) await reserveVertexArenaPages(compute, size);
    });
    // beside the surfaces of an arena
    const beside = await grownBy((compute) => {
      const [arena] = getVertexArenas(compute);
      return Promise.all(
        Array.from({ length: 20 }, () =>
          reserveVertexArenaPages(compute, size, undefined, undefined, undefined, arena),
        ),
      );
    });
    // its pages and its triangles once each
    expect(together.grown).toBe(2);
    expect(beside.grown).toBe(2);
    expect(inTurn.grown).toBeGreaterThan(4);
    expect(together.arena.pageCount).toBeGreaterThanOrEqual(2000);
    expect(together.arena.triangleRanges.capacity).toBeGreaterThanOrEqual(20 * 600_000);
  });

  it('grows the triangle buffer once for the surfaces announced, reserved a window at a time', async () => {
    // 20 surfaces of 600 k triangles each (900 k reserved with headroom), reserved 5 at a time
    const size = { vertices: 10 * 2 ** LargePageShift, triangles: 600_000 };
    const reserveInWindows = async (compute: ComputeContext) => {
      let grown = 0;
      const arena = await firstArena(compute);
      let capacity = arena.triangleRanges.capacity;
      for (let w = 0; w < 4; ++w) {
        await Promise.all(Array.from({ length: 5 }, () => reserveVertexArenaPages(compute, size)));
        if (arena.triangleRanges.capacity !== capacity) grown += 1;
        capacity = arena.triangleRanges.capacity;
      }
      return { grown, capacity };
    };
    const announced = fakeCompute();
    const release = expectVertexArenaSurfaces(announced, 20);
    const withDemand = await reserveInWindows(announced);
    release();
    const without = await reserveInWindows(fakeCompute());
    // the first window's growth for all 20; without, a growth each window
    expect(withDemand.grown).toBe(1);
    expect(withDemand.capacity).toBeGreaterThanOrEqual(20 * 900_000);
    expect(without.grown).toBe(4);

    // released: the next window's growth for its own queue alone
    const compute = fakeCompute();
    const arena = await firstArena(compute);
    expectVertexArenaSurfaces(compute, 20)();
    await Promise.all(Array.from({ length: 5 }, () => reserveVertexArenaPages(compute, size)));
    expect(arena.triangleRanges.capacity).toBeLessThan(10 * 900_000);
  });

  it('grows for the one reserving where the device has no memory for the announced ones too', async () => {
    const size = { vertices: 100 * 2 ** LargePageShift, triangles: 600_000 };
    const reserve = async (most: number) => {
      const compute = fakeCompute();
      const arena = await firstArena(compute);
      const refused: string[] = [];
      const create = (byteLength: number, label: string) => {
        if (byteLength <= most) return fakeBuffer(byteLength);
        refused.push(label);
      };
      compute.tryCreateBuffer = async (byteLength, label) => create(byteLength, label!);
      compute.tryCreateBuffers = async (specs) => {
        const made = specs.map((s) => create(s.byteLength, s.label!));
        return made.every((b) => b) ? (made as StorageBuffer[]) : undefined;
      };
      const release = expectVertexArenaSurfaces(compute, 100);
      const reservation = await reserveVertexArenaPages(compute, size);
      release();
      return { arena, reservation, refused, exhausted: isVertexArenaExhausted(compute) };
    };
    // room for one's pages (about 12 MB) and triangles (about 11 MB), not the others'
    const { arena, reservation, refused, exhausted } = await reserve(40 * 1024 * 1024);
    expect(refused).toContain('isosurface triangles');
    expect(reservation.arena).toBe(arena);
    expect(reservation.fits).toBe(true);
    expect(exhausted).toBe(false);
    // none for it alone
    expect((await reserve(1024 * 1024)).exhausted).toBe(true);
  });

  it('makes no arena of large pages for small surfaces alone, none kept once they are gone', async () => {
    vi.useFakeTimers({ toFake: ['setTimeout', 'clearTimeout'] });
    const compute = fakeCompute();
    // read before any surface (stats, a growth subscription): none made
    onVertexArenaGrow(compute, () => {})();
    expect(getVertexArenas(compute)).toHaveLength(0);
    const small = { vertices: 1000, triangles: 2000 };
    const result = await extract(compute, await reserveVertexArenaPages(compute, small));
    const { arena } = result.surface;
    expect(arena.pageShift).toBe(SmallPageShift);
    expect(getVertexArenas(compute)).toEqual([arena]);
    await result.count;
    destroyArenaAllocation(compute, result.surface);
    vi.advanceTimersByTime(3000);
    expect(getVertexArenas(compute)).toHaveLength(0);
  });

  it('keeps no arena once all were released, makes a first again for the next surface', async () => {
    vi.useFakeTimers({ toFake: ['setTimeout', 'clearTimeout'] });
    const compute = fakeCompute();
    // of the first arena's (large) pages
    const result = await extract(
      compute,
      await reserveVertexArenaPages(compute, { vertices: 1, triangles: 0 }, undefined, LargePageShift),
    );
    const [first] = getVertexArenas(compute);
    expect(result.surface.arena).toBe(first);
    await result.count;
    destroyArenaAllocation(compute, result.surface);
    vi.advanceTimersByTime(3000);
    // none kept: not created again by reading them
    expect(getVertexArenas(compute)).toHaveLength(0);
    expect(getVertexArenas(compute)).toHaveLength(0);
    const next = await extract(compute, undefined as never);
    const arenas = getVertexArenas(compute);
    expect(arenas).toEqual([next.surface.arena]);
    expect(arenas[0]).not.toBe(first);
    expect(arenas[0].pageCount).toBe(64);
    await next.count;
    destroyArenaAllocation(compute, next.surface);
  });

  it("grows an arena's table buffer when its surfaces' tables fill it: each table kept at its base", async () => {
    const compute = fakeCompute();
    const input = { kind: 'buffer', volume: fakeBuffer(4), strides: Vec3.create(1, 1, 1) } as const;
    const dim = Vec3.create(2, 2, 2);
    const arena = await firstArena(compute);
    const initial = arena.tables.ref.value;
    let grown = 0;
    const unsubscribe = onVertexArenaGrow(compute, () => (grown += 1));
    // tables of 32 words (an estimate of one vertex): more than the first 64 K words hold
    const surfaces = [];
    for (let i = 0; i < 2100; ++i) {
      const r = await extractArenaIsosurface(compute, input, dim, 0, Mat4.identity(), false, undefined, 1);
      surfaces.push(r.surface);
    }
    unsubscribe();
    expect(arena.tables.ref.value).not.toBe(initial);
    expect((initial as ReturnType<typeof fakeBuffer>).destroyed).toBe(true);
    expect(grown).toBeGreaterThan(0);
    // every surface reads the arena's current buffer, at its own range
    const ranges = surfaces.map((s) => [s.tableBase, s.tableWords] as const).sort((a, b) => a[0] - b[0]);
    for (const s of surfaces) expect(s.table).toBe(arena.tables.ref.value);
    for (let i = 1; i < ranges.length; ++i)
      expect(ranges[i][0]).toBeGreaterThanOrEqual(ranges[i - 1][0] + ranges[i - 1][1]);
    const last = ranges[ranges.length - 1];
    expect(last[0] + last[1]).toBeLessThanOrEqual(arena.tableRanges.capacity);
    // their ranges back once destroyed
    for (const s of surfaces) destroyArenaAllocation(compute, s);
    expect(arena.tableRanges.used).toBe(0);
    expect(arena.triangleRanges.used).toBe(0);
  });
});

describe('arena pages', () => {
  /** a compute context whose readbacks never arrive: the arenas' state as placing the surfaces left it */
  function heldCompute() {
    const compute = fakeCompute();
    compute.createBuffer = (byteLength: number) => ({
      ...fakeBuffer(byteLength),
      readAsync: () => new Promise(() => {}),
    });
    return compute;
  }
  const input = { kind: 'buffer', volume: fakeBuffer(4), strides: Vec3.create(1, 1, 1) } as const;
  const dim = Vec3.create(2, 2, 2);

  it("counts a surface's pages once where its table is made again in its arena for a larger estimate", async () => {
    const compute = heldCompute();
    const first = await extractArenaIsosurface(compute, input, dim, 0, Mat4.identity(), false, undefined, 1);
    const { surface } = first;
    const { arena } = surface;
    // its count read back (as `readExtractionCount` leaves the arena): 4 pages its own, the others free
    const p = 4;
    surface.pages = p;
    arena.freeRead = arena.pageCount - p;
    arena.reserved = 0;
    const before = getAvailablePages(arena);
    // larger: a new table, its pages returned and n taken again by the extraction
    const estimate = { count: 3 * 100_000, vertices: 100_000 };
    const n = getArenaSizePages(getIsosurfaceSize(estimate, 'triangles'), arena.pageShift).pages;
    expect(n).toBeGreaterThan(p);
    const again = await extractArenaIsosurface(compute, input, dim, 0, Mat4.identity(), false, surface, estimate);
    expect(again.surface).toBe(surface);
    expect(again.surface.arena).toBe(arena);
    expect(getAvailablePages(arena)).toBe(before + p - n);
  });

  it("leaves a moved surface's pages to its new arena's count, not an earlier extraction's read back late", async () => {
    const compute = fakeCompute();
    // the readbacks held till `arrive`: the header's vertex pages 5 (word 1), the free count 0
    const held: (() => void)[] = [];
    compute.createBuffer = (byteLength: number) => ({
      ...fakeBuffer(byteLength),
      readAsync: (_offset?: number, length = byteLength) =>
        new Promise<ArrayBuffer>((resolve) =>
          held.push(() => {
            const data = new ArrayBuffer(length);
            new Uint32Array(data)[1] = 5;
            resolve(data);
          }),
        ),
    });
    const first = await extractArenaIsosurface(compute, input, dim, 0, Mat4.identity(), false, undefined, 1);
    const { surface } = first;
    const a = surface.arena;
    // moved to another arena before the first count is read back
    const reservation = await reserveVertexArenaPages(compute, LargeSize);
    expect(reservation.arena).not.toBe(a);
    await extractArenaIsosurface(
      compute,
      input,
      dim,
      0,
      Mat4.identity(),
      false,
      surface,
      LargeSize,
      undefined,
      reservation,
    );
    expect(surface.arena).toBe(reservation.arena);
    expect(surface.pages).toBe(0);
    // the first count arrives: 5 pages in the arena it left, none of them in the one it is in
    const firstHeld = held.shift()!;
    firstHeld();
    await first.count;
    expect(surface.pages).toBe(0);
  });

  it('keeps the pages a growth added after an extraction whose count is read back later', async () => {
    const compute = fakeCompute();
    // the readbacks held till `arrive`, then read as zeros: no pages free when the extraction's commands ran
    const held: (() => void)[] = [];
    compute.createBuffer = (byteLength: number) => ({
      ...fakeBuffer(byteLength),
      readAsync: () => new Promise<ArrayBuffer>((resolve) => held.push(() => resolve(new ArrayBuffer(byteLength)))),
    });
    const arrive = async () => {
      for (const r of held.splice(0)) r();
      for (let k = 0; k < 10; ++k) await Promise.resolve();
    };
    const result = await extractArenaIsosurface(compute, input, dim, 0, Mat4.identity(), false, undefined, 1);
    const { arena } = result.surface;
    const pages = arena.pageCount;
    // grown after the extraction's commands: its pages free, not in the count its readback copied
    expect(await growVertexArena(compute, arena, pages)).toBe(true);
    const added = arena.pageCount - pages;
    expect(added).toBeGreaterThan(0);
    await arrive();
    await result.count;
    expect(arena.reserved).toBe(0);
    expect(getAvailablePages(arena)).toBe(added);
    destroyArenaAllocation(compute, result.surface);
  });
});

describe('arena triangles', () => {
  /** an arena with a surface at the start of its triangle buffer, the buffer grown for a range past it, let go */
  async function grownArena(compute: ComputeContext) {
    const { surface, count } = await extract(compute, undefined as never);
    await count;
    const { arena } = surface;
    const large = await reserveVertexArenaPages(compute, { vertices: 2 ** LargePageShift, triangles: 1_000_000 });
    expect(large.arena).toBe(arena);
    return { arena, large, surface, grown: arena.triangleRanges.capacity };
  }

  it('makes the triangle buffer smaller once idle, where an extraction was pending then too', async () => {
    vi.useFakeTimers({ toFake: ['setTimeout', 'clearTimeout'] });
    const compute = fakeCompute();
    const { arena, large, surface, grown } = await grownArena(compute);
    releaseVertexArenaPages(large);
    // pending as the wait ends, its count then the whole of its range: nothing of it trimmed
    const pending = await reserveVertexArenaPages(compute, { vertices: 2 ** LargePageShift, triangles: 100_000 });
    expect(pending.arena).toBe(arena);
    vi.advanceTimersByTime(4000);
    expect(arena.triangleRanges.capacity).toBe(grown);
    const result = await extract(compute, pending);
    await result.count;
    vi.advanceTimersByTime(4000);
    expect(arena.triangleRanges.capacity).toBeLessThan(grown / 2);
    expect(arena.triangleRanges.end).toBeGreaterThanOrEqual(surface.triangleBase + surface.triangleCapacity);
  });

  it('makes the triangle buffer smaller once a range a surface grew out of is let go', async () => {
    vi.useFakeTimers({ toFake: ['setTimeout', 'clearTimeout'] });
    const compute = fakeCompute();
    const { arena, large, surface, grown } = await grownArena(compute);
    const { base, capacity: size } = large.triangles!;
    large.triangles = undefined;
    releaseVertexArenaPages(large);
    surface.retired.push({ ranges: arena.triangleRanges, base, size });
    releaseRetiredTables(surface);
    vi.advanceTimersByTime(4000);
    expect(arena.triangleRanges.capacity).toBeLessThan(grown / 2);
  });

  it('settles the triangle buffer of a surface extracted again further apart than the wait', async () => {
    vi.useFakeTimers({ toFake: ['setTimeout', 'clearTimeout'] });
    const input = { kind: 'buffer', volume: fakeBuffer(4), strides: Vec3.create(1, 1, 1) } as const;
    // the counts the ranges are trimmed to: of the range asked for (300,000, with the headroom) a small to a large part
    for (const count of [30_000, 140_000, 290_000]) {
      const compute = fakeCompute();
      const size = { vertices: 2 ** LargePageShift, triangles: 200_000 };
      let surface: ArenaAllocation | undefined;
      const buffers: unknown[] = [];
      for (let k = 0; k < 40; ++k) {
        const reservation = await reserveVertexArenaPages(compute, size);
        const dim = Vec3.create(2, 2, 2);
        const result = await extractArenaIsosurface(
          ...([compute, input, dim, 0, Mat4.identity(), false, surface, size, undefined, reservation] as const),
        );
        surface = result.surface;
        await result.count;
        // the pages free (read back as none here: the arena would fill, the surface move to a new one)
        surface.arena.freeRead = surface.arena.pageCount;
        releaseRetiredTables(surface);
        trimArenaTriangles(surface, count);
        vi.advanceTimersByTime(3100);
        buffers.push(surface.arena.triangles.ref.value);
      }
      expect(new Set(buffers.slice(10)).size, `count ${count}`).toBe(1);
      destroyArenaAllocation(compute, surface!);
    }
  });

  it('leaves a surface in its arena where its move fails for want of a triangle range', async () => {
    const compute = fakeCompute();
    const input = { kind: 'buffer', volume: fakeBuffer(4), strides: Vec3.create(1, 1, 1) } as const;
    const dim = Vec3.create(2, 2, 2);
    const first = await extract(compute, undefined as never);
    const { surface } = first;
    const a = surface.arena;
    await first.count;
    // another arena, its triangle buffer full, the reservation without a range (as where it could not grow)
    const reservation = await reserveVertexArenaPages(compute, LargeSize);
    const b = reservation.arena;
    expect(b).not.toBe(a);
    if (reservation.triangles) b.triangleRanges.free(reservation.triangles.base, reservation.triangles.capacity);
    reservation.triangles = undefined;
    b.triangleRanges.allocate(b.triangleRanges.capacity - b.triangleRanges.used);
    const counts = { a: a.surfaces, b: b.surfaces, aTables: a.tableRanges.used, bTables: b.tableRanges.used };
    await expect(
      extractArenaIsosurface(
        compute,
        input,
        dim,
        0,
        Mat4.identity(),
        false,
        surface,
        LargeSize,
        undefined,
        reservation,
      ),
    ).rejects.toThrow(/no range free/);
    // nothing of the move done: its arena, its ranges and the arenas' counts as they were
    expect(surface.arena).toBe(a);
    expect([a.surfaces, b.surfaces, a.tableRanges.used, b.tableRanges.used]).toEqual([
      counts.a,
      counts.b,
      counts.aTables,
      counts.bTables,
    ]);
    releaseVertexArenaPages(reservation);
    destroyArenaAllocation(compute, surface);
  });

  it('takes another arena where the triangle buffer at the storage buffer limit has no range left, not exhausted', async () => {
    const compute = fakeCompute();
    // a storage buffer limit of 16 MiB: 1.4 M triangles a triangle buffer, 341 pages an arena
    (compute as { maxStorageBufferSize: number }).maxStorageBufferSize = 16 * 1024 * 1024;
    const max = Math.floor((16 * 1024 * 1024) / 12);
    const first = await firstArena(compute);
    const ranges = first.triangleRanges;
    // its triangle buffer at the limit (the allocator's: the fake's buffers hold nothing), half of it free in eighths
    ranges.grow(max);
    const eighth = Math.floor(max / 8);
    const bases = Array.from({ length: 8 }, () => ranges.allocate(eighth));
    for (let i = 0; i < 8; i += 2) ranges.free(bases[i], eighth);
    expect(max - ranges.used).toBeGreaterThan(3 * eighth);
    // 225 K triangles with headroom: more than an eighth, less than the free half
    const reservation = await reserveVertexArenaPages(compute, { vertices: 75_000, triangles: 150_000 });
    expect(reservation.arena).not.toBe(first);
    expect(reservation.triangles).toBeDefined();
    expect(reservation.fits).toBe(true);
    expect(isVertexArenaExhausted(compute)).toBe(false);
    releaseVertexArenaPages(reservation);
  });
});

describe('batched extraction', () => {
  it('tells an arena with the room for a surface, or that can grow to it, from a full one', async () => {
    const compute = fakeCompute();
    const reservation = await reserveVertexArenaPages(compute, { vertices: 1000, triangles: 100_000 });
    const { arena } = reservation;
    const pageVertices = 2 ** arena.pageShift;
    expect(hasVertexArenaRoom(compute, arena, 1000, 1000)).toBe(true);
    // more than it has, not than it grows to
    const free = getAvailablePages(arena);
    expect(arena.pageCount).toBeLessThan(arena.maxPages);
    expect(hasVertexArenaRoom(compute, arena, (free + 1) * pageVertices, 1000)).toBe(true);
    expect(hasVertexArenaRoom(compute, arena, arena.maxPages * pageVertices, 1000)).toBe(false);
    // the triangles a buffer's most
    expect(hasVertexArenaRoom(compute, arena, 1000, compute.maxStorageBufferSize)).toBe(false);
    // taken by others, and returned
    arena.reserved += arena.maxPages;
    expect(hasVertexArenaRoom(compute, arena, 1000, 1000)).toBe(false);
    arena.reserved -= arena.maxPages;
    expect(hasVertexArenaRoom(compute, arena, 1000, 1000)).toBe(true);
    // of another context
    expect(hasVertexArenaRoom(fakeCompute(), arena, 1000, 1000)).toBe(false);
  });

  it("sizes the workgroups' bases for the dispatch as rounded to rows of 65535 workgroups", async () => {
    const compute = fakeCompute();
    const sizes = new Map<string, number>();
    const create = compute.createBuffer;
    compute.createBuffer = (byteLength: number, label?: string) => {
      if (label) sizes.set(label, byteLength);
      return create(byteLength, label);
    };
    // 8 workgroups a brick: 8192 kept bricks dispatched as 2 rows of 65535 (65534 past the bricks' own)
    const capacity = 8192;
    const input = {
      kind: 'bricks',
      brickDim: Vec3.create(32, 16, 16),
      capacity,
      meta: fakeBuffer(),
      data: fakeBuffer(),
      args: fakeBuffer(),
      segments: { metaWord: 0, count: 2 },
    } as const;
    const item = (segment: number) => ({
      segment,
      gridDim: Vec3.create(8, 8, 8),
      origin: Vec3.create(16 * segment, 0, 0),
      transform: Mat4.identity(),
    });
    const results = await extractArenaIsosurfaces(compute, input, fakeBuffer(), 0, false, [item(0), item(1)]);
    // the two units of one arena extracted together
    expect(results[0].surface.arena).toBe(results[1].surface.arena);
    expect(sizes.get('mc arena bases')).toBeGreaterThanOrEqual(65535 * 2 * 4);
    for (const r of results) destroyArenaAllocation(compute, r.surface);
  });
});

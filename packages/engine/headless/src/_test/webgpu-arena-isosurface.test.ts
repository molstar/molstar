/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author Alexander Rose <alexander.rose@weirdbyte.de>
 * @author David Sehnal <david.sehnal@gmail.com>
 */

import { describe, expect, it } from 'vitest';
import { Mat4, Tensor, Vec3 } from '@molstar/core/math/linear-algebra';
import { computeMarchingCubesMesh } from '@molstar/graphics/geo/util/marching-cubes/algorithm';
import { estimateIsosurfaceVertexCount } from '@molstar/core/math/geometry/marching-cubes/estimate';
import type { ComputeContext, StorageBuffer } from '@molstar/graphics/gl/compute';
import {
  IsosurfacePageSize,
  IsosurfaceTableHeader,
  IsosurfaceTablePageShift,
  IsosurfaceVertexBytes,
} from '@molstar/graphics/gl/compute/marching-cubes/page-size';
import {
  type ArenaAllocation,
  type IsosurfaceEstimate,
  extractArenaIsosurface,
  destroyArenaAllocation,
  getPageCount,
  getIsosurfaceSize,
  getVertexArenas,
  growVertexArena,
  readArenaVertices,
  reserveVertexArenaPages,
} from '@molstar/graphics/gl/compute/marching-cubes/arena';
import type { IsosurfaceInput } from '@molstar/graphics/gl/compute/marching-cubes/compute';
import {
  computeTextureMeshIsosurface,
  extractIsosurface,
} from '@molstar/graphics/geo/geometry/texture-mesh/compute-isosurface';
import { Sphere3D } from '@molstar/core/math/geometry';
import type { GraphicsContext } from '@molstar/graphics/gl/context';
import { HeadlessPluginContext } from '@molstar/engine-headless/context';
import { DefaultPluginSpec } from '@molstar/engine/default-spec';
import { TextureMesh } from '@molstar/graphics/geo/geometry/texture-mesh/texture-mesh';
import { isNullTexture } from '@molstar/graphics/gl/texture';
import { createWrappedTensor } from '@molstar/graphics/repr/volume/util';
import { createTransform } from '@molstar/graphics/geo/geometry/transform-data';
import { isPositionLocation } from '@molstar/graphics/geo/util/location-iterator';
import { createWebGPUPlugin } from './webgpu-plugin.js';
import { WebGPU } from './webgpu-module.js';

/** A density falling off from the grid center, `n` minus the distance: a sphere of radius `r` at iso value `n - r` */
function sphereValues(n: number) {
  const values = new Float32Array(n * n * n);
  const c = (n - 1) / 2;
  for (let z = 0; z < n; ++z) {
    for (let y = 0; y < n; ++y) {
      for (let x = 0; x < n; ++x) values[x + y * n + z * n * n] = n - Math.hypot(x - c, y - c, z - c);
    }
  }
  return values;
}

/** A periodic density, `n` minus the distance to `c` across the faces: a sphere of radius `r` at iso value `n - r`, cut by
 * the faces near `c` and continued on the opposite ones */
function periodicSphereValues(n: number, c: number) {
  const values = new Float32Array(n * n * n);
  const d = (v: number) => Math.min(Math.abs(v - c), n - Math.abs(v - c));
  for (let z = 0; z < n; ++z) {
    for (let y = 0; y < n; ++y) {
      for (let x = 0; x < n; ++x) values[x + y * n + z * n * n] = n - Math.hypot(d(x), d(y), d(z));
    }
  }
  return values;
}

function sphereVolume(compute: ComputeContext, n: number): IsosurfaceInput {
  const values = sphereValues(n);
  const volume = compute.createBuffer(values.byteLength, 'test volume');
  volume.write(values);
  return { kind: 'buffer', volume, strides: Vec3.create(1, n, n * n) };
}

/** The positions, normals and groups of a surface's first `count` vertices, read through its page table */
async function readVertices(compute: ComputeContext, surface: ArenaAllocation, count: number) {
  const chunks = {
    table: surface.table,
    tableBase: surface.tableBase,
    vertices: () => surface.arena.vertices.ref.value,
    triangles: () => surface.arena.triangles.ref.value,
  };
  const { vertices, normals, groups, vertexCount, foreignSlots } = await readArenaVertices(compute, chunks, count);
  // its triangles its own: each slot in its pages
  expect(foreignSlots).toBe(0);
  const out: { p: Vec3; n: Vec3; group: number }[] = [];
  for (let i = 0; i < vertexCount; ++i) {
    out.push({
      p: Vec3.fromArray(Vec3(), vertices, i * 4),
      n: Vec3.fromArray(Vec3(), normals, i * 4),
      // as `unpackRGBToInt`
      group: (groups[i * 4] << 16) + (groups[i * 4 + 1] << 8) + groups[i * 4 + 2] - 1,
    });
  }
  return out;
}

/** The largest distance of the vertices from a sphere of radius `r` about `center` (one `expect`, not one a vertex) */
function sphereError(points: Iterable<{ p: Vec3 }>, center: Vec3, r: number) {
  let max = 0;
  for (const { p } of points) max = Math.max(max, Math.abs(Vec3.distance(p, center) - r));
  return max;
}

/** Per page of `surface`'s table its index there in its arena's page indices: a slot's local index from them */
async function expectPageIndices(surface: ArenaAllocation) {
  const header = new Uint32Array(await surface.table.readAsync(surface.tableBase * 4, IsosurfaceTableHeader * 4));
  // the table's pages (`TablePages`)
  const pages = header[1];
  expect(pages).toBeGreaterThan(0);
  const ids = new Uint32Array(
    await surface.table.readAsync((surface.tableBase + IsosurfaceTableHeader) * 4, pages * 4),
  );
  const indices = new Uint32Array(await surface.arena.pageIndex.ref.value.readAsync());
  expect(Array.from(ids, (id) => indices[id])).toEqual(Array.from({ length: pages }, (_, i) => i));
}

async function withCompute(fn: (graphics: GraphicsContext & { compute: ComputeContext }) => Promise<void>) {
  // a context of its own: its pages and bytes counted (`own`)
  const plugin = await createWebGPUPlugin(DefaultPluginSpec(), { width: 16, height: 16 }, { own: true });
  try {
    await plugin.init();
    const graphics = plugin.canvas3d!.graphics;
    if (!graphics.compute) throw new Error('no compute');
    await fn(graphics as GraphicsContext & { compute: ComputeContext });
    expect(graphics.takeErrors?.() ?? []).toEqual([]);
  } finally {
    plugin.dispose();
  }
}

describe.skipIf(!WebGPU.module)('chunked isosurfaces on WebGPU', () => {
  it('extracts into pages of the arena, as many vertices as the CPU marching cubes, on the surface', async () => {
    await withCompute(async (graphics) => {
      const { compute } = graphics;
      const n = 32;
      const r = 10;
      const input = sphereVolume(compute, n);
      const iso = n - r;
      // x fastest, as the strides of the storage buffer
      const scalarField = Tensor.create(
        Tensor.Space([n, n, n], [2, 1, 0], Float32Array),
        Tensor.Data1(sphereValues(n)),
      );
      const cpu = await computeMarchingCubesMesh({ isoLevel: iso, scalarField }).run();
      const { surface, count } = await extractArenaIsosurface(
        compute,
        input,
        Vec3.create(n, n, n),
        iso,
        Mat4.identity(),
        false,
      );
      const state = await count;
      expect(state.count).toBe(cpu.triangleCount * 3);
      expect(state.drawn).toBe(state.count);
      // indexed, a vertex per crossed edge as the CPU marching cubes
      expect(state.vertices).toBe(cpu.vertexCount);
      // its vertices' pages (its triangles a range of the arena's triangle buffer)
      expect(state.pages).toBe(getPageCount(state.vertices));
      expect(state.missingPages).toBe(0);
      const c = (n - 1) / 2;
      const vertices = await readVertices(compute, surface, state.count);
      // the worst of each, asserted once
      let [minGroup, maxGroup, normalError, minDot] = [Infinity, -Infinity, 0, Infinity];
      const radial = Vec3();
      for (const { p, n: normal, group } of vertices) {
        minGroup = Math.min(minGroup, group);
        maxGroup = Math.max(maxGroup, group);
        normalError = Math.max(normalError, Math.abs(Vec3.magnitude(normal) - 1));
        Vec3.normalize(radial, Vec3.sub(radial, p, Vec3.create(c, c, c)));
        minDot = Math.min(minDot, Vec3.dot(normal, radial));
      }
      // a cell of the grid (the cell index of buffer inputs)
      expect(minGroup).toBeGreaterThanOrEqual(0);
      expect(maxGroup).toBeLessThan(n * n * n);
      expect(sphereError(vertices, Vec3.create(c, c, c), r)).toBeLessThan(0.1);
      expect(normalError).toBeLessThan(0.01);
      // out of the sphere, against the density gradient (as the CPU normals): radial, within the 24-bit octahedral
      // encoding and the gradient's error
      expect(minDot).toBeGreaterThan(0.995);
    });
  });

  it('reads the ids of a table buffer replaced after its header was read (grown for another surface), not the old one', async () => {
    await withCompute(async (graphics) => {
      const { compute } = graphics;
      const n = 24;
      const input = sphereVolume(compute, n);
      const { surface, count } = await extractArenaIsosurface(
        compute,
        input,
        Vec3.create(n, n, n),
        n - 8,
        Mat4.identity(),
        false,
      );
      const state = await count;
      const source = {
        table: surface.table,
        tableBase: surface.tableBase,
        vertices: () => surface.arena.vertices.ref.value,
        triangles: () => surface.arena.triangles.ref.value,
      };
      const expected = await readArenaVertices(compute, source, state.count);
      // a copy of the table buffer (the test's), copied into a larger one and destroyed once the header's read
      // resolved, as a table range taken for another surface grows the arena's
      const old = compute.createBuffer(surface.table.byteLength, 'test page tables');
      surface.table.copyTo(old, 0, 0, old.byteLength);
      let current: StorageBuffer = old;
      let reads = 0;
      const first = {
        readAsync: async (offset: number, bytes: number) => {
          const data = await old.readAsync(offset, bytes);
          const grown = compute.createBuffer(old.byteLength * 2, 'test page tables');
          old.copyTo(grown, 0, 0, old.byteLength);
          old.destroy();
          current = grown;
          return data;
        },
      } as unknown as StorageBuffer;
      const read = await readArenaVertices(
        compute,
        {
          get table() {
            return reads++ === 0 ? first : current;
          },
          tableBase: surface.tableBase,
          vertices: () => surface.arena.vertices.ref.value,
          triangles: () => surface.arena.triangles.ref.value,
        },
        state.count,
      );
      expect(current).not.toBe(old);
      expect(read.foreignSlots).toBe(0);
      expect(read.vertices).toEqual(expected.vertices);
      expect(read.localIndices).toEqual(expected.localIndices);
      current.destroy();
      destroyArenaAllocation(compute, surface);
    });
  });

  it('wraps the grid of a periodic volume around its data, as the CPU marching cubes', async () => {
    await withCompute(async (graphics) => {
      const { compute } = graphics;
      const n = 24;
      const c = 1.5;
      const r = 6.25;
      const values = periodicSphereValues(n, c);
      const volume = compute.createBuffer(values.byteLength, 'test volume');
      volume.write(values);
      const dataDim = Vec3.create(n, n, n);
      const input: IsosurfaceInput = { kind: 'buffer', volume, strides: Vec3.create(1, n, n * n), dataDim };
      const tensor = Tensor.create(Tensor.Space([n, n, n], [2, 1, 0], Float32Array), Tensor.Data1(values));
      const cpu = await computeMarchingCubesMesh({ isoLevel: n - r, scalarField: createWrappedTensor(tensor) }).run();
      // a point more per axis: the cells across the faces
      const gridDim = Vec3.create(n + 1, n + 1, n + 1);
      const { surface, count } = await extractArenaIsosurface(compute, input, gridDim, n - r, Mat4.identity(), false);
      const state = await count;
      expect(state.count).toBe(cpu.triangleCount * 3);
      // on the sphere around `c` or one of its periodic images
      const d = (v: number) => Math.min(Math.abs(v - c), n - Math.abs(v - c));
      let error = 0;
      const vertices = await readVertices(compute, surface, state.count);
      // every drawn vertex checked
      expect(vertices).toHaveLength(state.count);
      for (const { p } of vertices) {
        error = Math.max(error, Math.abs(Math.hypot(d(p[0]), d(p[1]), d(p[2])) - r));
      }
      expect(error).toBeLessThan(0.1);
      volume.destroy();
    });
  });

  it('fills a texture mesh last filled into textures (another context) into the arena, without its textures', async () => {
    await withCompute(async (graphics) => {
      const { compute } = graphics;
      const n = 16;
      const texture = graphics.resources.texture('image-float32', 'rgba', 'float', 'nearest');
      texture.define(4, 4);
      const mesh = TextureMesh.create(3, 1, texture, texture, texture, Sphere3D(), undefined);
      const { surface, count } = await extractArenaIsosurface(
        compute,
        sphereVolume(compute, n),
        Vec3.create(n, n, n),
        n - 4,
        Mat4.identity(),
        false,
      );
      const state = await count;
      TextureMesh.createFromArena(state.count, 1, surface, compute, Sphere3D(), mesh);
      expect(isNullTexture(mesh.vertexTexture.ref.value)).toBe(true);
      expect(isNullTexture(mesh.groupTexture.ref.value)).toBe(true);
      expect(isNullTexture(mesh.normalTexture.ref.value)).toBe(true);
      expect(mesh.arena.active.ref.value).toBe(true);
      expect(mesh.doubleBuffer.get(graphics)).toBeUndefined();
      TextureMesh.destroy(mesh);
      texture.destroy();
    });
  });

  it('reuses its pages on updates and returns them when destroyed', async () => {
    await withCompute(async (graphics) => {
      const { compute } = graphics;
      const n = 40;
      const input = sphereVolume(compute, n);
      const dim = Vec3.create(n, n, n);
      const first = await extractArenaIsosurface(compute, input, dim, n - 15, Mat4.identity(), false);
      const { arena } = first.surface;
      const large = await first.count;
      const second = await extractArenaIsosurface(compute, input, dim, n - 6, Mat4.identity(), false, first.surface);
      const small = await second.count;
      expect(second.surface).toBe(first.surface);
      expect(small.pages).toBeLessThan(large.pages);
      expect(arena.freeRead).toBe(arena.pageCount - small.pages);
      destroyArenaAllocation(compute, second.surface);
      const free = new Uint32Array(await arena.free.readAsync(0, 4))[0];
      expect(free).toBe(arena.pageCount);
    });
  });

  it("gives a table in the range of a destroyed surface's table an empty header, not what that one held", async () => {
    await withCompute(async (graphics) => {
      const { compute } = graphics;
      const n = 40;
      const input = sphereVolume(compute, n);
      const dim = Vec3.create(n, n, n);
      const c = (n - 1) / 2;
      const extract = (r: number, estimate: IsosurfaceEstimate, surface?: ArenaAllocation) =>
        extractArenaIsosurface(compute, input, dim, n - r, Mat4.identity(), false, surface, estimate);
      // a table of many page ids (a large estimate)
      const large = await extract(15, 300_000);
      const { arena } = large.surface;
      expect(large.surface.tableBase).toBe(0);
      const largeWords = large.surface.tableWords;
      expect((await large.count).pages).toBeGreaterThan(0);
      // freed: its header zeroed (`mc-arena-free`), the rest left (here all of it as stale page ids: words of page ids
      // of more pages than this sphere has); two small tables take its range, the second's header over its page ids
      // (an allocate reading them as its pages: the free stack corrupted)
      destroyArenaAllocation(compute, large.surface);
      arena.tables.ref.value.write(new Uint32Array(largeWords).fill(7), IsosurfaceTableHeader * 4);
      const first = await extract(6, 1);
      const second = await extract(6, 1);
      expect([first.surface.tableBase, second.surface.tableBase]).toEqual([0, first.surface.tableWords]);
      expect(second.surface.tableBase + IsosurfaceTableHeader).toBeLessThan(largeWords);
      const states = [await first.count, await second.count];
      // each extracted again with its count where its table fell short (an estimate of one vertex): all of it drawn
      for (let i = 0; i < 2; ++i) {
        const result = [first, second][i];
        expect(states[i].count).toBeGreaterThan(0);
        if (states[i].missingPages > 0) {
          const { count, vertices } = states[i];
          states[i] = await (await extract(6, { count, vertices }, result.surface)).count;
        }
        expect(states[i].missingPages).toBe(0);
        const vertices = await readVertices(compute, result.surface, states[i].count);
        expect(vertices).toHaveLength(states[i].count);
        expect(sphereError(vertices, Vec3.create(c, c, c), 6)).toBeLessThan(0.1);
      }
      // the free stack as the surfaces' pages leave it: none pushed twice
      const free = new Uint32Array(await arena.free.readAsync(0, 4))[0];
      expect(free).toBe(arena.pageCount - states[0].pages - states[1].pages);
      destroyArenaAllocation(compute, first.surface);
      destroyArenaAllocation(compute, second.surface);
      expect(new Uint32Array(await arena.free.readAsync(0, 4))[0]).toBe(arena.pageCount);
    });
  });

  it('reports pages a surface did not get, and gets them after the arena grew', { tags: ['medium'] }, async () => {
    await withCompute(async (graphics) => {
      const { compute } = graphics;
      const n = 128;
      const input = sphereVolume(compute, n);
      const dim = Vec3.create(n, n, n);
      // without estimates or reservations, the arena isn't grown beforehand: of spheres of 12 pages (47 K vertices), the
      // sixth doesn't fit the 64 pages of the first arena
      const iso = n - 50;
      const extracted: Awaited<ReturnType<typeof extractArenaIsosurface>>[] = [];
      for (let i = 0; i < 6; ++i)
        extracted.push(await extractArenaIsosurface(compute, input, dim, iso, Mat4.identity(), false));
      const states = await Promise.all(extracted.map((e) => e.count));
      const [a, b] = [extracted[0], extracted[5]];
      const [stateA, stateB] = [states[0], states[5]];
      expect(states.slice(0, 5).map((s) => s.missingPages)).toEqual([0, 0, 0, 0, 0]);
      expect(stateB.missingPages).toBeGreaterThan(0);
      expect(stateB.drawn).toBeLessThan(stateB.count);
      expect(stateB.drawn % 3).toBe(0);
      // its triangles with a corner beyond its pages degenerate (its first vertex thrice), not slivers to that vertex
      // from their other corners: drawn so by an upper bound before the count is read back
      const header = new Uint32Array(
        await b.surface.table.readAsync(b.surface.tableBase * 4, IsosurfaceTableHeader * 4),
      );
      const firstId = new Uint32Array(
        await b.surface.table.readAsync((b.surface.tableBase + IsosurfaceTableHeader) * 4, 4),
      )[0];
      const firstSlot = firstId << header[IsosurfaceTablePageShift];
      const triangleCount = Math.min(stateB.count / 3, b.surface.triangleCapacity);
      const words = new Uint32Array(
        await b.surface.arena.triangles.ref.value.readAsync(b.surface.triangleBase * 12, triangleCount * 12),
      );
      let slivers = 0;
      let degenerate = 0;
      for (let t = 0; t < triangleCount; ++t) {
        const [i, j, k] = [words[t * 3], words[t * 3 + 1], words[t * 3 + 2]];
        if (i === j && j === k) degenerate++;
        else if (i === firstSlot || j === firstSlot || k === firstSlot) slivers++;
      }
      // the triangles at its first vertex itself alone (a few), the rest past its pages degenerate
      expect(slivers).toBeLessThanOrEqual(8);
      expect(degenerate).toBeGreaterThan(0);

      expect(b.surface.arena).toBe(getVertexArenas(compute)[0]);
      expect(await growVertexArena(compute, b.surface.arena, stateB.missingPages)).toBe(true);
      const again = await extractArenaIsosurface(compute, input, dim, iso, Mat4.identity(), false, b.surface);
      const stateAgain = await again.count;
      expect(stateAgain.missingPages).toBe(0);
      expect(stateAgain.drawn).toBe(stateA.count);
      // the first surface's vertices survived the growth (copied into the new buffers)
      const vertices = await readVertices(compute, a.surface, stateA.count);
      const c = (n - 1) / 2;
      expect(vertices.length).toBe(stateA.count);
      expect(sphereError(vertices, Vec3.create(c, c, c), 50)).toBeLessThan(0.1);
    });
  });

  it('reads a surface back from the arena as it is after its table was read: grown meanwhile', async () => {
    await withCompute(async (graphics) => {
      const { compute } = graphics;
      const n = 128;
      const input = sphereVolume(compute, n);
      const a = await extractArenaIsosurface(compute, input, Vec3.create(n, n, n), n - 50, Mat4.identity(), false);
      const { count } = await a.count;
      // the arena grows while the table is read (another surface extracted): its buffer replaced, the old destroyed
      const { arena, table } = a.surface;
      const grownTable = Object.create(table) as StorageBuffer;
      grownTable.readAsync = async (byteOffset?: number, length?: number) => {
        const header = await table.readAsync(byteOffset, length);
        expect(await growVertexArena(compute, arena, 64)).toBe(true);
        return header;
      };
      const chunks = {
        table: grownTable,
        tableBase: a.surface.tableBase,
        vertices: () => arena.vertices.ref.value,
        triangles: () => arena.triangles.ref.value,
      };
      const { vertices, vertexCount, foreignSlots } = await readArenaVertices(compute, chunks, count);
      expect(vertexCount).toBe(count);
      expect(foreignSlots).toBe(0);
      const c = (n - 1) / 2;
      const points = Array.from({ length: vertexCount }, (_, i) => ({ p: Vec3.fromArray(Vec3(), vertices, i * 4) }));
      expect(sphereError(points, Vec3.create(c, c, c), 50)).toBeLessThan(0.1);
    });
  });

  it('gets all pages at once with the pages of an estimate from the grid reserved', async () => {
    await withCompute(async (graphics) => {
      const { compute } = graphics;
      const n = 128;
      const input = sphereVolume(compute, n);
      const dim = Vec3.create(n, n, n);
      const iso = n - 50;
      // the two spheres of the case above, the arena grown beforehand by the estimate (sampled: at least the count)
      const estimate = estimateIsosurfaceVertexCount(sphereValues(n), dim, [1, n, n * n], iso);
      const extract = async () => {
        const reservation = await reserveVertexArenaPages(compute, getIsosurfaceSize(estimate));
        return extractArenaIsosurface(
          compute,
          input,
          dim,
          iso,
          Mat4.identity(),
          false,
          undefined,
          estimate,
          undefined,
          reservation,
        );
      };
      const a = await extract();
      const b = await extract();
      const [stateA, stateB] = await Promise.all([a.count, b.count]);
      expect(estimate).toBeGreaterThanOrEqual(stateA.count);
      expect(stateA.missingPages).toBe(0);
      expect(stateB.missingPages).toBe(0);
      expect(stateB.drawn).toBe(stateB.count);
    });
  });

  it("grows an arena's triangle buffer with ranges in use: their triangles copied, each surface's range kept", async () => {
    await withCompute(async (graphics) => {
      const { compute } = graphics;
      const n = 64;
      const input = sphereVolume(compute, n);
      const dim = Vec3.create(n, n, n);
      const iso = n - 20;
      // spheres of radius 20 (about 10 K triangles, ranges of 1.5 times the estimate): a few fill the arena's first
      // triangle buffer, the next grows it
      const estimate = estimateIsosurfaceVertexCount(sphereValues(n), dim, [1, n, n * n], iso);
      const extract = async () => {
        const reservation = await reserveVertexArenaPages(compute, getIsosurfaceSize(estimate));
        return extractArenaIsosurface(
          compute,
          input,
          dim,
          iso,
          Mat4.identity(),
          false,
          undefined,
          estimate,
          undefined,
          reservation,
        );
      };
      const first = await extract();
      // read before the growth: the same after it
      const firstCount = (await first.count).count;
      const before = await readVertices(compute, first.surface, firstCount);
      const arena = first.surface.arena;
      const buffer = arena.triangles.ref.value;
      const capacity = arena.triangleRanges.capacity;
      const extracted = [first];
      while (arena.triangleRanges.capacity === capacity && extracted.length < 16) extracted.push(await extract());
      const states = await Promise.all(extracted.map((e) => e.count));
      // grown: a new buffer, the surfaces before it in the ranges they had (their triangles copied)
      expect(arena.triangleRanges.capacity).toBeGreaterThan(capacity);
      expect(arena.triangles.ref.value).not.toBe(buffer);
      expect(extracted.length).toBeGreaterThan(2);
      expect(extracted.every((e) => e.surface.arena === arena)).toBe(true);
      const ranges = extracted
        .map(({ surface }) => [surface.triangleBase, surface.triangleBase + surface.triangleCapacity])
        .sort((a, b) => a[0] - b[0]);
      for (let i = 1; i < ranges.length; ++i) expect(ranges[i][0]).toBeGreaterThanOrEqual(ranges[i - 1][1]);
      // each read back from the grown buffer: all its triangles, on its sphere, of its own vertices (a triangle not
      // copied reads its slots 0: the surface's first vertex)
      const c = (n - 1) / 2;
      const key = (v: { p: Vec3 }) => `${v.p[0]},${v.p[1]},${v.p[2]}`;
      for (let i = 0; i < extracted.length; ++i) {
        expect(states[i].missingPages).toBe(0);
        expect(states[i].drawn).toBe(states[i].count);
        expect(states[i].count / 3).toBeLessThanOrEqual(extracted[i].surface.triangleCapacity);
        const vertices = await readVertices(compute, extracted[i].surface, states[i].count);
        expect(vertices.length).toBe(states[i].count);
        expect(sphereError(vertices, Vec3.create(c, c, c), 20)).toBeLessThan(0.1);
        // a closed surface's vertex in about 6 triangles
        expect(new Set(vertices.map(key)).size).toBeGreaterThan(states[i].count / 12);
      }
      expect((await readVertices(compute, first.surface, firstCount)).map(key)).toEqual(before.map(key));
      for (const { surface } of extracted) destroyArenaAllocation(compute, surface);
    });
  });

  it('extracts a surface its estimate fell short of again, with a table sized to its count', {
    tags: ['medium'],
  }, async () => {
    await withCompute(async (graphics) => {
      const { compute } = graphics;
      const n = 128;
      const input = sphereVolume(compute, n);
      const dim = Vec3.create(n, n, n);
      const extract = (target: Parameters<typeof extractIsosurface>[6]) =>
        extractIsosurface(graphics, input, dim, n - 50, Mat4.identity(), false, target);
      const sphere = Sphere3D.create(Vec3.create(n / 2, n / 2, n / 2), n);
      // a table of 18 pages and a range of 1024 triangles for the estimate of one vertex, the sphere about 6 pages and
      // 44 K triangles
      const mesh = await computeTextureMeshIsosurface(graphics, extract, 1, sphere, undefined, 1);
      const first = mesh.arena.get(graphics)!;
      const [firstWords, firstTriangles] = [first.tableWords, first.triangleCapacity];
      await mesh.arena.extracted;
      const { table, tableBase, triangleCapacity } = mesh.arena.get(graphics)!;
      expect(firstWords).toBe(IsosurfaceTableHeader + 18);
      expect(firstTriangles).toBe(1024);
      // extracted again into a range for its count, trimmed to it
      expect(triangleCapacity).toBe(mesh.arena.readCount! / 3);
      expect(mesh.arena.table.ref.value).toBe(table);
      expect(mesh.arena.tableBase.ref.value).toBe(tableBase);
      const header = new Uint32Array(await table.readAsync(tableBase * 4, 16));
      // no overflow, all drawn
      expect(header[2]).toBe(0);
      expect(mesh.arena.readCount).toBe(header[3]);
      TextureMesh.destroy(mesh);
    });
  });

  /**
   * `graphics` with arenas of at most the 64 pages of the first (its growth beyond them a new arena), their triangle
   * buffers of at most 3 MB (the storage buffer limit: about 2 such spheres), `oom`: no memory
   */
  function limitArenas(graphics: GraphicsContext & { compute: ComputeContext }, oom: boolean) {
    const compute = Object.create(graphics.compute, {
      maxStorageBufferSize: { value: 64 * IsosurfacePageSize * IsosurfaceVertexBytes },
      ...(oom
        ? { tryCreateBuffer: { value: async () => undefined }, tryCreateBuffers: { value: async () => undefined } }
        : {}),
    }) as ComputeContext;
    return Object.create(graphics, { compute: { value: compute } }) as typeof graphics;
  }

  it('moves a surface its arena lacks the room for into a new arena, without copying', {
    tags: ['medium'],
  }, async () => {
    await withCompute(async (graphics) => {
      const limited = limitArenas(graphics, false);
      const n = 128;
      const input = sphereVolume(limited.compute, n);
      const dim = Vec3.create(n, n, n);
      const extract = (target: Parameters<typeof extractIsosurface>[6]) =>
        extractIsosurface(limited, input, dim, n - 50, Mat4.identity(), false, target);
      const sphere = Sphere3D.create(Vec3.create(n / 2, n / 2, n / 2), n);
      // two spheres of 12 pages and 94 K triangles (1.1 MB, a range reserved at 1.5 times that): the second doesn't fit
      // the rest of the first arena's triangle buffer at the storage buffer limit (3 MB, of 64 pages), extracted again
      // in another arena
      const a = await computeTextureMeshIsosurface(limited, extract, 1, sphere);
      await a.arena.extracted;
      const b = await computeTextureMeshIsosurface(limited, extract, 1, sphere);
      await b.arena.extracted;
      const arenas = getVertexArenas(limited.compute);
      expect(arenas.length).toBe(2);
      const surfaceA = a.arena.get(limited)!;
      const surfaceB = b.arena.get(limited)!;
      expect(surfaceA.arena).toBe(arenas[0]);
      expect(surfaceB.arena).toBe(arenas[1]);
      // what draws it binds the new arena's vertices
      expect(b.arena.vertices.ref.value).toBe(arenas[1].vertices.ref.value);
      expect(b.arena.readCount).toBe(a.arena.readCount);
      // its pages returned to the first arena
      expect(new Uint32Array(await arenas[0].free.readAsync(0, 4))[0]).toBe(64 - surfaceA.pages);
      const c = (n - 1) / 2;
      const vertices = await readVertices(limited.compute, surfaceB, b.arena.readCount!);
      expect(vertices.length).toBe(b.arena.readCount);
      expect(sphereError(vertices, Vec3.create(c, c, c), 50)).toBeLessThan(0.1);
      TextureMesh.destroy(a);
      TextureMesh.destroy(b);
    });
  });

  it('keeps its arenas while a surface is created again every frame (a trajectory played back)', {
    tags: ['medium'],
  }, async () => {
    await withCompute(async (graphics) => {
      const limited = limitArenas(graphics, false);
      const n = 128;
      const input = sphereVolume(limited.compute, n);
      const dim = Vec3.create(n, n, n);
      const extract = (target: Parameters<typeof extractIsosurface>[6]) =>
        extractIsosurface(limited, input, dim, n - 50, Mat4.identity(), false, target);
      const sphere = Sphere3D.create(Vec3.create(n / 2, n / 2, n / 2), n);
      // the new frame's surface before the old one is destroyed: two at once, more than an arena of 64 pages holds
      let previous = await computeTextureMeshIsosurface(limited, extract, 1, sphere);
      await previous.arena.extracted;
      let arenas: readonly unknown[] | undefined;
      for (let frame = 0; frame < 5; ++frame) {
        const next = await computeTextureMeshIsosurface(limited, extract, 1, sphere);
        await next.arena.extracted;
        TextureMesh.destroy(previous);
        previous = next;
        expect(next.arena.readCount).toBeGreaterThan(0);
        // the same arenas from the first frame on: none released and created again
        const current = [...getVertexArenas(limited.compute)];
        if (arenas) expect(current).toEqual(arenas);
        arenas = current;
      }
      expect(arenas).toHaveLength(2);
      TextureMesh.destroy(previous);
    });
  });

  it('reports surfaces drawn incomplete when the device has no memory for another arena', {
    tags: ['medium'],
  }, async () => {
    await withCompute(async (graphics) => {
      const limited = limitArenas(graphics, true);
      const n = 128;
      const input = sphereVolume(limited.compute, n);
      const dim = Vec3.create(n, n, n);
      const extract = (target: Parameters<typeof extractIsosurface>[6]) =>
        extractIsosurface(limited, input, dim, n - 50, Mat4.identity(), false, target);
      const sphere = Sphere3D.create(Vec3.create(n / 2, n / 2, n / 2), n);
      // the reports until they count both surfaces: one, or one each where the second's extraction outlasts the
      // report's delay (a software Vulkan)
      const reported = new Promise<string[]>((resolve) => {
        const messages: string[] = [];
        let surfaces = 0;
        const sub = graphics.resources.outOfMemory.subscribe((m) => {
          messages.push(m);
          surfaces += Number(/^Not enough GPU memory: (\d+) surfaces? drawn incomplete/.exec(m)?.[1] ?? 0);
          if (surfaces < 2) return;
          sub.unsubscribe();
          resolve(messages);
        });
      });
      // two spheres of 94 K triangles: each extracted again into the largest range free of the triangle buffer at the
      // storage buffer limit (half of it, 64 K triangles), not grown (no memory): both drawn as far as it holds
      const a = await computeTextureMeshIsosurface(limited, extract, 1, sphere);
      await a.arena.extracted;
      const b = await computeTextureMeshIsosurface(limited, extract, 1, sphere);
      await b.arena.extracted;
      expect(getVertexArenas(limited.compute).length).toBe(1);
      for (const mesh of [a, b]) {
        expect(mesh.arena.get(limited)!.triangleCapacity).toBe(64 * 1024);
        expect(mesh.arena.readCount).toBe(3 * 64 * 1024);
      }
      for (const m of await reported)
        expect(m).toMatch(/^Not enough GPU memory: .* drawn incomplete.*the GPU has no memory/);
      TextureMesh.destroy(a);
      TextureMesh.destroy(b);
    });
  });

  it('binds the grown page table of a surface extracted again with its count', async () => {
    await withCompute(async (graphics) => {
      const { compute } = graphics;
      const n = 128;
      const input = sphereVolume(compute, n);
      const dim = Vec3.create(n, n, n);
      const extract = (target: Parameters<typeof extractIsosurface>[6]) =>
        extractIsosurface(graphics, input, dim, n - 50, Mat4.identity(), false, target);
      const sphere = Sphere3D.create(Vec3.create(n / 2, n / 2, n / 2), n);
      // without estimates the second mesh doesn't get all its pages, with an estimate of one vertex its table is too
      // small: extracted again with its count, after the arena grew, into a larger table
      const a = await computeTextureMeshIsosurface(graphics, extract, 1, sphere);
      const b = await computeTextureMeshIsosurface(graphics, extract, 1, sphere, undefined, 1);
      const firstBase = b.arena.tableBase.ref.value;
      await Promise.all([a.arena.extracted, b.arena.extracted]);
      expect(b.arena.get(graphics)!.tableBase).not.toBe(firstBase);
      // what draws the meshes binds their current tables (the tables grown out of are released), and the vertices
      // of their data pages: each surface's count within, within its table
      for (const mesh of [a, b]) {
        const surface = mesh.arena.get(graphics)!;
        expect(mesh.arena.table.ref.value).toBe(surface.table);
        expect(mesh.arena.tableBase.ref.value).toBe(surface.tableBase);
        expect(mesh.arena.vertexCapacity.ref.value).toBe(surface.dataPages << surface.arena.pageShift);
        expect(mesh.arena.vertexCapacity.ref.value).toBeGreaterThanOrEqual(surface.pages << surface.arena.pageShift);
        expect(surface.dataPages).toBeLessThanOrEqual(surface.vertexCapacity);
      }
      for (const mesh of [a, b]) expect(mesh.arena.get(graphics)!.retired).toEqual([]);
      TextureMesh.destroy(a);
      TextureMesh.destroy(b);
    });
  });

  it("sizes a surface's data by its estimate's pages, grown to its count's read back larger", async () => {
    await withCompute(async (graphics) => {
      const { compute } = graphics;
      const n = 128;
      const input = sphereVolume(compute, n);
      const dim = Vec3.create(n, n, n);
      const extract = (target: Parameters<typeof extractIsosurface>[6]) =>
        extractIsosurface(graphics, input, dim, n - 40, Mat4.identity(), false, target);
      const sphere = Sphere3D.create(Vec3.create(n / 2, n / 2, n / 2), n);
      const exact = await computeTextureMeshIsosurface(graphics, extract, 1, sphere);
      await exact.arena.extracted;
      const count = exact.arena.readCount!;
      TextureMesh.destroy(exact);
      // its triangles within the range of an estimate of 1/1.4 of its count (1.5 times that), its vertices (half its
      // triangles) more than the estimate's (0.6 a triangle) and within its table (twice those): not extracted again
      const mesh = await computeTextureMeshIsosurface(graphics, extract, 1, sphere, undefined, Math.round(count / 1.4));
      const placed = mesh.arena.get(graphics)!;
      const { tableBase } = placed;
      const estimated = mesh.arena.vertexCapacity.ref.value;
      // the estimate's pages, not the table's
      expect(estimated).toBe(placed.dataPages << placed.arena.pageShift);
      expect(placed.dataPages).toBeLessThan(placed.vertexCapacity);
      let sampledAgain = 0;
      mesh.arena.setReextractionHandler('test', () => sampledAgain++);
      await mesh.arena.extracted;
      const surface = mesh.arena.get(graphics)!;
      expect(surface.tableBase).toBe(tableBase);
      expect(mesh.arena.readCount).toBe(count);
      // grown to the pages counted: the data derived from the vertices made again
      expect(surface.pages << surface.arena.pageShift).toBeGreaterThan(estimated);
      expect(mesh.arena.vertexCapacity.ref.value).toBe(surface.pages << surface.arena.pageShift);
      expect(sampledAgain).toBe(1);
      TextureMesh.destroy(mesh);
    });
  });

  it("iterates a surface's positions by their index in the surface, as its data by vertex is read", async () => {
    await withCompute(async (graphics) => {
      const { compute } = graphics;
      const n = 64;
      const input = sphereVolume(compute, n);
      const dim = Vec3.create(n, n, n);
      const extract = (target: Parameters<typeof extractIsosurface>[6]) =>
        extractIsosurface(graphics, input, dim, n - 20, Mat4.identity(), false, target);
      const mesh = await computeTextureMeshIsosurface(
        graphics,
        extract,
        1,
        Sphere3D.create(Vec3.create(n / 2, n / 2, n / 2), n),
      );
      await mesh.arena.extracted;
      await TextureMesh.Utils.prepare!(mesh, { positions: true }, graphics);
      const surface = mesh.arena.get(graphics)!;
      const { pageShift } = surface.arena;
      const count = mesh.arena.readCount!;
      // each drawn vertex's index in the surface from its slot, as the shader's `isoLocalIndex`: its page's index
      const slots = new Uint32Array(
        await surface.arena.triangles.ref.value.readAsync(surface.triangleBase * 12, count * 4),
      );
      const pageIndex = new Uint32Array(await surface.arena.pageIndex.ref.value.readAsync());
      const local = (slot: number) => (pageIndex[slot >>> pageShift] << pageShift) + (slot & ((1 << pageShift) - 1));

      const transform = createTransform(Mat4.identity() as unknown as Float32Array, 1, mesh.boundingSphere, 0, 0);
      const it = TextureMesh.Utils.createPositionIterator(mesh, transform);
      // the data's vertices: its capacity, not the drawn items' ends
      expect(it.groupCount).toBe(mesh.arena.vertexCapacity.ref.value);
      const byIndex: (number[] | undefined)[] = [];
      while (it.hasNext) {
        const { location } = it.move();
        byIndex.push(isPositionLocation(location) ? Array.from(location.position) : undefined);
      }
      // each item end (as read back, in the triangles' order) at its index in the surface
      const { vertices } = mesh.arena.positions!;
      const drawn = new Set<number>();
      let misplaced = 0;
      for (let i = 0; i < count; ++i) {
        const v = local(slots[i]);
        drawn.add(v);
        const p = byIndex[v];
        if (!p || p.some((x, k) => x !== vertices[i * 4 + k])) misplaced += 1;
      }
      expect(misplaced).toBe(0);
      // the slots no item draws without a position
      expect(byIndex.filter((p) => p !== undefined).length).toBe(drawn.size);
      TextureMesh.destroy(mesh);
    });
  });

  it("writes each page's index in its surface's table: kept through a growth, the pages taken again written", async () => {
    await withCompute(async (graphics) => {
      const { compute } = graphics;
      const n = 128;
      const input = sphereVolume(compute, n);
      const dim = Vec3.create(n, n, n);
      const extract = (r: number, target?: ArenaAllocation) =>
        extractArenaIsosurface(compute, input, dim, n - r, Mat4.identity(), false, target);
      // two spheres of several pages, their pages interleaved by the second's update
      const a = await extract(40);
      const b = await extract(30);
      expect((await a.count).missingPages).toBe(0);
      expect((await b.count).missingPages).toBe(0);
      await expectPageIndices(a.surface);
      await expectPageIndices(b.surface);
      // the second smaller (its surplus pushed back), the first larger (those pages taken, after its own)
      expect((await (await extract(20, b.surface)).count).missingPages).toBe(0);
      expect((await (await extract(45, a.surface)).count).missingPages).toBe(0);
      await expectPageIndices(a.surface);
      await expectPageIndices(b.surface);
      // copied into the grown buffer: a slot's index still the same
      const { arena } = a.surface;
      const pageIndex = arena.pageIndex.ref.value;
      expect(await growVertexArena(compute, arena, arena.pageCount)).toBe(true);
      expect(arena.pageIndex.ref.value).not.toBe(pageIndex);
      await expectPageIndices(a.surface);
      await expectPageIndices(b.surface);
      destroyArenaAllocation(compute, a.surface);
      destroyArenaAllocation(compute, b.surface);
    });
  });
});

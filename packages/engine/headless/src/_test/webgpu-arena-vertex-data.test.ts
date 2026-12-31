/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author Alexander Rose <alexander.rose@weirdbyte.de>
 * @author David Sehnal <david.sehnal@gmail.com>
 */

// data by vertex of a texture mesh in the vertex arena (WebGPU): read by a vertex's index in its surface (its page's
// index in the surface's table), its data's stride the vertices of the surface's table; merged, each segment from its
// own first vertex
import { describe, expect, it } from 'vitest';
import { Sphere3D } from '@molstar/core/math/geometry';
import { Mat4, Vec3 } from '@molstar/core/math/linear-algebra';
import { Color } from '@molstar/core/util/color';
import { ValueCell } from '@molstar/core/util';
import { ParamDefinition as PD } from '@molstar/core/util/param-definition';
import { NullLocation } from '@molstar/model/model/location';
import { BaseGeometry } from '@molstar/graphics/geo/geometry/base';
import { setColorType } from '@molstar/graphics/geo/geometry/color-data';
import { applyTextureMeshColorSmoothing } from '@molstar/graphics/geo/geometry/texture-mesh/color-smoothing';
import { createTransform } from '@molstar/graphics/geo/geometry/transform-data';
import {
  computeTextureMeshIsosurface,
  extractIsosurface,
} from '@molstar/graphics/geo/geometry/texture-mesh/compute-isosurface';
import { TextureMesh } from '@molstar/graphics/geo/geometry/texture-mesh/texture-mesh';
import { LocationIterator } from '@molstar/graphics/geo/util/location-iterator';
import type { ComputeContext } from '@molstar/graphics/gl/compute';
import { IsosurfaceTableHeader } from '@molstar/graphics/gl/compute/marching-cubes/page-size';
import type { GraphicsContext } from '@molstar/graphics/gl/context';
import {
  canMergeRenderObjects,
  createMergedRenderObject,
  createRenderObject,
  type GraphicsRenderObject,
} from '@molstar/graphics/gl/render-object';
import { createFrame } from '@molstar/graphics/gl/renderable';
import { createDataArray, type DataArray, getSharedZeros } from '@molstar/graphics/gl/renderable/util';
import { Renderer } from '@molstar/graphics/gl/renderer';
import { Scene } from '@molstar/graphics/gl/scene';
import { Camera } from '@molstar/graphics/canvas3d/camera';
import { Viewport } from '@molstar/graphics/canvas3d/camera/util';
import { HeadlessPluginContext } from '@molstar/engine-headless/context';
import { DefaultPluginSpec } from '@molstar/engine/default-spec';
import { createWebGPUPlugin } from './webgpu-plugin.js';
import { WebGPU } from './webgpu-module.js';

const Size = 96;
const N = 48;
const Copies = 2;

/** A density falling off from the grid center, `N` minus the distance: a sphere of radius `r` at iso value `N - r` */
function sphereValues() {
  const values = new Float32Array(N * N * N);
  const c = (N - 1) / 2;
  for (let z = 0; z < N; ++z) {
    for (let y = 0; y < N; ++y) {
      for (let x = 0; x < N; ++x) values[x + y * N + z * N * N] = N - Math.hypot(x - c, y - c, z - c);
    }
  }
  return values;
}

/** a color a group and instance, neighbors' apart (a vertex's group its cell: a vertex read at another's shows) */
function colorOf(group: number, instance: number) {
  const g = group + instance * 7919;
  return [(g * 37) % 256, (g * 91 + 40) % 256, (g * 53 + 80) % 256, 255];
}

/** the group of each vertex of `mesh`'s surface by its index in the surface (its table's pages in order) */
async function readLocalGroups(graphics: GraphicsContext, mesh: TextureMesh) {
  const surface = mesh.arena.get(graphics)!;
  const header = new Uint32Array(await surface.table.readAsync(surface.tableBase * 4, IsosurfaceTableHeader * 4));
  const [count, pages, shift] = [header[0], header[1], header[13]];
  const ids = new Uint32Array(
    await surface.table.readAsync((surface.tableBase + IsosurfaceTableHeader) * 4, pages * 4),
  );
  const words = new Uint32Array(await surface.arena.vertices.ref.value.readAsync());
  const groups = new Int32Array(count);
  for (let v = 0; v < count; ++v) {
    const slot = (ids[v >>> shift] << shift) | (v & ((1 << shift) - 1));
    groups[v] = words[slot * 3 + 2] - 1;
  }
  return { groups, pages };
}

type Mode = 'vertex' | 'vertexInstance';

/**
 * A render object of `mesh` as `Copies` instances along x from `offset`: colored by group and instance (`groupInstance`,
 * the reference of `mode`: the instances alike for `vertex`) or by its vertices (`mode`: the same colors by each
 * vertex's group, at its index in the surface); with `gpu` its data by vertex written on the GPU (`DataArray.gpu`, its
 * array zeros on the CPU), as data sampled per vertex is
 */
function createObject(
  mesh: TextureMesh,
  groups: Int32Array,
  offset: Vec3,
  data: Mode | { reference: Mode },
  gpu?: ComputeContext,
): GraphicsRenderObject {
  const transforms = new Float32Array(Copies * 16);
  for (let i = 0; i < Copies; ++i) {
    const at = Vec3.add(Vec3(), offset, Vec3.create(i * N * 1.1, 0, 0));
    Mat4.toArray(Mat4.fromTranslation(Mat4(), at), transforms, i * 16);
  }
  const props = PD.getDefaultValues(TextureMesh.Params);
  const transform = createTransform(transforms, Copies, mesh.boundingSphere, props.cellSize, props.batchSize);
  const simple = BaseGeometry.createSimple(Color(0xffffff), 1, transform);
  const groupCount = N * N * N;
  const locationIt = LocationIterator(groupCount, Copies, 1, () => NullLocation);
  const values = TextureMesh.Utils.createValues(mesh, transform, locationIt, simple.theme, props);
  if (typeof data === 'object') {
    const colors = createDataArray(groupCount * Copies, 4, Uint8Array);
    for (let i = 0; i < Copies; ++i) {
      const instance = data.reference === 'vertexInstance' ? i : 0;
      for (let g = 0; g < groupCount; ++g) colors.array.set(colorOf(g, instance), (i * groupCount + g) * 4);
    }
    setColorType(values, 'groupInstance');
    ValueCell.update(values.tColor, colors);
  } else {
    const capacity = values.uIsoVertexCapacity.ref.value;
    const instances = data === 'vertexInstance' ? Copies : 1;
    const colors = createDataArray(capacity * instances, 4, Uint8Array);
    for (let i = 0; i < instances; ++i) {
      for (let v = 0; v < groups.length; ++v) colors.array.set(colorOf(groups[v], i), (i * capacity + v) * 4);
    }
    setColorType(values, data);
    ValueCell.update(values.tColor, gpu ? writtenOnGpu(gpu, colors) : colors);
  }
  return createRenderObject('texture-mesh', values, TextureMesh.Utils.createRenderableState(props), -1);
}

/** `data` as data written on the GPU: its array the shared zeros, its bytes written by its writer */
function writtenOnGpu(compute: ComputeContext, data: DataArray<Uint8Array>): DataArray<Uint8Array> {
  const bytes = data.array.slice(0, data.count * 4);
  return {
    array: getSharedZeros(Uint8Array, bytes.length),
    count: data.count,
    gpu: {
      compute,
      elementBytes: 4,
      // copied on the GPU, as a kernel writes it (a storage page's view is not written from the CPU)
      write: (buffer, byteOffset) => {
        const staging = compute.createBuffer(bytes.length, 'test gpu data');
        staging.write(bytes);
        staging.copyTo(buffer, 0, byteOffset, bytes.length);
        staging.destroy();
      },
      read: async () => bytes,
      dispose: () => {},
    },
  };
}

async function draw(graphics: GraphicsContext, objects: GraphicsRenderObject[], bounds: Sphere3D) {
  const scene = Scene.create(graphics);
  for (const o of objects) scene.add(o);
  scene.commit();
  const camera = new Camera();
  Viewport.set(camera.viewport, 0, 0, Size, Size);
  camera.setState(camera.getFocus(bounds.center, bounds.radius), 0);
  camera.update();
  const renderer = Renderer.create(graphics);
  const target = graphics.createRenderTarget(Size, Size, 'depth-stencil');
  await graphics.resources.preparePipelines(
    renderer.collect({ name: 'opaque' }, scene, graphics.describeTarget(target)),
  );
  let pixels: number[] = [];
  // the second frame (the first clears the background otherwise)
  for (let i = 0; i < 2; ++i) {
    renderer.update(camera, scene, createFrame());
    renderer.prepareCull(scene);
    graphics.beginRenderPass(target);
    renderer.setViewport(0, 0, Size, Size);
    renderer.clear(true);
    renderer.renderOpaque(scene, camera);
    graphics.flush();
    pixels = Array.from(await graphics.readRenderTarget(target, 0, 0, Size, Size));
    await graphics.resources.pending.whenReady();
  }
  target.destroy();
  return pixels;
}

describe.skipIf(!WebGPU.module)('data by vertex of arena surfaces (WebGPU)', () => {
  it('reads a vertex by its index in its surface: drawn as by its group, alone and merged, written on the GPU too', {
    tags: ['medium'],
    timeout: 60_000,
  }, async () => {
    const plugin = await createWebGPUPlugin(DefaultPluginSpec(), { width: Size, height: Size }, { own: true });
    try {
      await plugin.init();
      const graphics = plugin.canvas3d!.graphics as GraphicsContext & { compute: ComputeContext };
      const values = sphereValues();
      const volume = graphics.compute.createBuffer(values.byteLength, 'test volume');
      volume.write(values);
      const input = { kind: 'buffer', volume, strides: Vec3.create(1, N, N * N) } as const;
      const dim = Vec3.create(N, N, N);
      const sphere = Sphere3D.create(Vec3.create(N / 2, N / 2, N / 2), N);
      // two surfaces of other sizes: each over several pages, the second's data after the first's
      const meshes: TextureMesh[] = [];
      for (const r of [20, 14]) {
        const extract = (target: Parameters<typeof extractIsosurface>[6]) =>
          extractIsosurface(graphics, input, dim, N - r, Mat4.identity(), false, target);
        const mesh = await computeTextureMeshIsosurface(graphics, extract, N * N * N, sphere);
        await mesh.arena.extracted;
        meshes.push(mesh);
      }
      const locals = await Promise.all(meshes.map((m) => readLocalGroups(graphics, m)));
      expect(locals[0].pages).toBeGreaterThanOrEqual(2);
      const offsets = [Vec3.create(0, 0, 0), Vec3.create(0, N * 1.1, 0)];
      const objects = (data: Mode | { reference: Mode }, gpu?: ComputeContext) =>
        meshes.map((m, i) => createObject(m, locals[i].groups, offsets[i], data, gpu));
      const bounds = Sphere3D.create(Vec3.create(N * 1.05, N * 1.05, N / 2), N * 1.6);

      for (const mode of ['vertex', 'vertexInstance'] as const) {
        const expected = await draw(graphics, objects({ reference: mode }), bounds);
        // many colors: the groups' (a vertex read at another's would show another)
        const colors = new Set<number>();
        for (let i = 0; i < expected.length; i += 4) {
          colors.add((expected[i] << 16) | (expected[i + 1] << 8) | expected[i + 2]);
        }
        expect(colors.size).toBeGreaterThan(256);
        expect(await draw(graphics, objects(mode), bounds)).toEqual(expected);
        const merging = objects(mode);
        expect(canMergeRenderObjects(merging)).toBe(true);
        expect(await draw(graphics, [createMergedRenderObject(merging)], bounds)).toEqual(expected);
        // written on the GPU: alone (the whole layer) and merged (a part each)
        expect(await draw(graphics, objects(mode, graphics.compute), bounds)).toEqual(expected);
        expect(await draw(graphics, [createMergedRenderObject(objects(mode, graphics.compute))], bounds)).toEqual(
          expected,
        );
      }
      for (const mesh of meshes) TextureMesh.destroy(mesh);
      volume.destroy();
      expect(graphics.takeErrors?.() ?? []).toEqual([]);
    } finally {
      plugin.dispose();
    }
  });

  it('samples smoothed colors again where the surface is extracted again, at its larger capacity', {
    tags: ['medium'],
    timeout: 60_000,
  }, async () => {
    const plugin = await createWebGPUPlugin(DefaultPluginSpec(), { width: Size, height: Size }, { own: true });
    try {
      await plugin.init();
      const graphics = plugin.canvas3d!.graphics as GraphicsContext & { compute: ComputeContext };
      const values = sphereValues();
      const volume = graphics.compute.createBuffer(values.byteLength, 'test volume');
      volume.write(values);
      const input = { kind: 'buffer', volume, strides: Vec3.create(1, N, N * N) } as const;
      const dim = Vec3.create(N, N, N);
      const sphere = Sphere3D.create(Vec3.create(N / 2, N / 2, N / 2), N);
      const extract = (target: Parameters<typeof extractIsosurface>[6]) =>
        extractIsosurface(graphics, input, dim, N - 23, Mat4.identity(), false, target);
      // far fewer vertices expected than it has (more than its first pages hold): its pages run out, it is extracted
      // again with its count
      const mesh = await computeTextureMeshIsosurface(graphics, extract, N * N * N, sphere, undefined, 300);
      const props = PD.getDefaultValues(TextureMesh.Params);
      const transform = createTransform(new Float32Array(Mat4.id), 1, mesh.boundingSphere, props.cellSize, 1);
      const simple = BaseGeometry.createSimple(Color(0xffffff), 1, transform);
      const groupCount = N * N * N;
      const locationIt = LocationIterator(groupCount, 1, 1, () => NullLocation);
      const object = TextureMesh.Utils.createValues(mesh, transform, locationIt, simple.theme, props);
      const colors = createDataArray(groupCount, 4, Uint8Array);
      for (let g = 0; g < groupCount; ++g) colors.array.set(colorOf(g, 0), g * 4);
      setColorType(object, 'group');
      ValueCell.update(object.tColor, colors);
      // smoothed before its count is known: sampled per vertex, sized by its first, too small, capacity
      applyTextureMeshColorSmoothing(object, { resolution: 2, stride: 3 }, graphics);
      const first = object.tColor.ref.value;
      const firstCapacity = object.uIsoVertexCapacity.ref.value;
      expect(object.colorType.ref.value).toBe('vertex');
      expect(first.count).toBe(firstCapacity);

      await mesh.arena.extracted;
      await graphics.resources.pending.whenReady();
      // extracted again into more pages: sampled again, its data of the new capacity, the first's writer released
      const capacity = object.uIsoVertexCapacity.ref.value;
      const data = object.tColor.ref.value;
      expect(capacity).toBeGreaterThan(firstCapacity);
      expect(data).not.toBe(first);
      expect(data.count).toBe(capacity);
      expect(object.colorType.ref.value).toBe('vertex');
      expect(await first.gpu!.read()).toEqual(new Uint8Array(first.count * 4));
      // every vertex sampled (within the grid: its alpha the colors'), beyond the first capacity too; none past its
      // count
      const { groups } = await readLocalGroups(graphics, mesh);
      expect(groups.length).toBeGreaterThan(firstCapacity);
      const bytes = await data.gpu!.read();
      let unsampled = 0;
      for (let v = 0; v < groups.length; ++v) if (bytes[v * 4 + 3] === 0) unsampled++;
      expect(unsampled).toBe(0);
      for (let v = groups.length; v < capacity; ++v) expect(bytes[v * 4 + 3]).toBe(0);
      data.gpu!.dispose();
      TextureMesh.destroy(mesh);
      volume.destroy();
      expect(graphics.takeErrors?.() ?? []).toEqual([]);
    } finally {
      plugin.dispose();
    }
  });

  it('keeps no grid: the data of a surface never drawn read with its grid made again, as at first', async () => {
    const plugin = await createWebGPUPlugin(DefaultPluginSpec(), { width: Size, height: Size }, { own: true });
    try {
      await plugin.init();
      const graphics = plugin.canvas3d!.graphics as GraphicsContext & { compute: ComputeContext };
      const values = sphereValues();
      const volume = graphics.compute.createBuffer(values.byteLength, 'test volume');
      volume.write(values);
      const input = { kind: 'buffer', volume, strides: Vec3.create(1, N, N * N) } as const;
      const dim = Vec3.create(N, N, N);
      const sphere = Sphere3D.create(Vec3.create(N / 2, N / 2, N / 2), N);
      const extract = (target: Parameters<typeof extractIsosurface>[6]) =>
        extractIsosurface(graphics, input, dim, N - 20, Mat4.identity(), false, target);
      // more vertices expected than it has: extracted once
      const mesh = await computeTextureMeshIsosurface(graphics, extract, N * N * N, sphere, undefined, 20_000);
      await mesh.arena.extracted;
      const props = PD.getDefaultValues(TextureMesh.Params);
      const transform = createTransform(new Float32Array(Mat4.id), 1, mesh.boundingSphere, props.cellSize, 1);
      const simple = BaseGeometry.createSimple(Color(0xffffff), 1, transform);
      const groupCount = N * N * N;
      const locationIt = LocationIterator(groupCount, 1, 1, () => NullLocation);
      const object = TextureMesh.Utils.createValues(mesh, transform, locationIt, simple.theme, props);
      const colors = createDataArray(groupCount, 4, Uint8Array);
      for (let g = 0; g < groupCount; ++g) colors.array.set(colorOf(g, 0), g * 4);
      setColorType(object, 'group');
      ValueCell.update(object.tColor, colors);
      const textures = graphics.stats.resourceCounts.texture;
      applyTextureMeshColorSmoothing(object, { resolution: 2, stride: 3 }, graphics);
      const data = object.tColor.ref.value;
      expect(object.colorType.ref.value).toBe('vertex');
      // no texture: the colors and the grid in buffers, the splat recorded at each write or read
      expect(graphics.stats.resourceCounts.texture).toBe(textures);
      const first = await data.gpu!.read();
      expect(graphics.stats.resourceCounts.texture).toBe(textures);
      // made again: the same splat (its sums fixed-point)
      const again = await data.gpu!.read();
      expect(graphics.stats.resourceCounts.texture).toBe(textures);
      expect(again).toEqual(first);
      const { groups } = await readLocalGroups(graphics, mesh);
      expect(groups.length).toBeGreaterThan(0);
      let unsampled = 0;
      for (let v = 0; v < groups.length; ++v) if (first[v * 4 + 3] === 0) unsampled++;
      expect(unsampled).toBe(0);
      data.gpu!.dispose();
      // nothing held: no grid kept by the writer
      expect(graphics.stats.resourceCounts.texture).toBe(textures);
      TextureMesh.destroy(mesh);
      volume.destroy();
      expect(graphics.takeErrors?.() ?? []).toEqual([]);
    } finally {
      plugin.dispose();
    }
  }, 60_000);
});

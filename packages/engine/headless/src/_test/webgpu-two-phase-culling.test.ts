/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author Alexander Rose <alexander.rose@weirdbyte.de>
 * @author David Sehnal <david.sehnal@gmail.com>
 */

import { until } from '@molstar/test-harness/wait';
import { describe, expect, it, onTestFinished, vi } from 'vitest';
import { ColorNames } from '@molstar/core/util/color/names';
import { ParamDefinition as PD } from '@molstar/core/util/param-definition';
import { InstanceTransforms } from '@molstar/core/math/geometry/instance-transforms';
import { Mat4, Vec3 } from '@molstar/core/math/linear-algebra';
import { Sphere3D } from '@molstar/core/math/geometry/primitives/sphere3d';
import { Mesh } from '@molstar/graphics/geo/geometry/mesh/mesh';
import { MeshBuilder } from '@molstar/graphics/geo/geometry/mesh/mesh-builder';
import { addSphere } from '@molstar/graphics/geo/geometry/mesh/builder/sphere';
import { Spheres } from '@molstar/graphics/geo/geometry/spheres/spheres';
import { createPosesTransform, createTransform } from '@molstar/graphics/geo/geometry/transform-data';
import { BaseGeometry } from '@molstar/graphics/geo/geometry/base';
import type { OcclusionPyramid } from '@molstar/graphics/gl/compute/cell-cull';
import { Renderer, type RendererProps } from '@molstar/graphics/gl/renderer';
import { createFrame } from '@molstar/graphics/gl/renderable';
import { MergedCullerLimits } from '@molstar/graphics/gl/renderable/merged-culler';
import type { GraphicsContext } from '@molstar/graphics/gl/context';
import { createMergedRenderObject, createRenderObject } from '@molstar/graphics/gl/render-object';
import { Scene } from '@molstar/graphics/gl/scene';
import { Camera } from '@molstar/graphics/canvas3d/camera';
import { Viewport } from '@molstar/graphics/canvas3d/camera/util';
import { HeadlessPluginContext } from '@molstar/engine-headless/context';
import { DefaultPluginSpec } from '@molstar/engine/default-spec';
import { now } from '@molstar/core/util/now';
import { HiZPass } from '@molstar/graphics/canvas3d/passes/hi-z';
import { cullByGroups } from './instance-groups.js';
import { watchPoseSets } from './pose-set-stats.js';
import { watchRasterPixels } from './raster-pixels.js';
import { createWebGPUPlugin } from './webgpu-plugin.js';
import { WebGPU } from './webgpu-module.js';

const Size = 96;

/**
 * Instances of five spheres in a grid of three columns; `single`: of one sphere (the raster's rows of their own) in
 * fifteen, more rows than a workgroup's
 */
function createMember(offset: Vec3, color: number, single: boolean, extra: object = {}, radius = 2.5) {
  const centers = new Float32Array(single ? [0, 0, 0] : [0, 0, 0, 1.2, 0, 0, 0, 1.2, 0, -1.2, 0, 0, 0, -1.2, 0]);
  const count = single ? 1 : 5;
  const spheres = Spheres.create(centers, new Float32Array(Array.from({ length: count }, (_, i) => i)), count);
  const columns = single ? 15 : 3;
  const instances = columns * 12;
  const transforms = new Float32Array(instances * 16);
  for (let i = 0; i < instances; ++i) {
    const t = Vec3.add(
      Vec3(),
      offset,
      Vec3.create((((i % columns) - (columns - 1) / 2) * 80) / columns, 0, -Math.floor(i / columns) * 8),
    );
    Mat4.toArray(Mat4.fromTranslation(Mat4(), t), transforms, i * 16);
  }
  const props = {
    ...PD.getDefaultValues(Spheres.Params),
    cellSize: 8,
    batchSize: 32,
    ...extra,
  } as PD.Values<Spheres.Params>;
  const transform = createTransform(
    transforms,
    instances,
    Sphere3D.create(Vec3(), radius),
    props.cellSize,
    props.batchSize,
  );
  const simple = BaseGeometry.createSimple(color as never, 1, transform);
  const values = Spheres.Utils.createValues(spheres, simple.transform, simple.locationIterator, simple.theme, props);
  return createRenderObject('spheres', values, Spheres.Utils.createRenderableState(props), -1);
}

/**
 * levels of `camera`'s view as it is now, by default at the near plane: hiding all behind it; `depth`: of the texel at
 * `x` of a level's size; `now` another number where another is shown since
 */
function createHidingPyramid(graphics: GraphicsContext, camera: Camera, depth: (x: number) => number = () => 1) {
  const levelSize = 64;
  const width = 2 * levelSize - 1;
  const array = new Float32Array(width * levelSize);
  for (let size = levelSize, offset = 0; size >= 1; offset += size, size /= 2) {
    for (let y = 0; y < size; ++y) {
      for (let x = 0; x < size; ++x) array[y * width + offset + x] = depth(x / size);
    }
  }
  const texture = graphics.resources.texture('image-float32', 'r', 'float', 'nearest');
  texture.load({ array, width, height: levelSize });
  const view = Mat4.clone(camera.view);
  const projection = Mat4.clone(camera.projection);
  return (version: number, now = 0, isSettled = false): OcclusionPyramid => ({
    texture,
    levelCount: Math.log2(levelSize) + 1,
    minLevel: 0,
    width: levelSize,
    height: levelSize,
    view,
    projection,
    near: camera.near,
    far: camera.far,
    version,
    now,
    of: 0,
    isSettled,
  });
}

// the second phase's inputs by hand: a pyramid hiding all stands for a previous frame's depth that hid what is visible
// now, one at the far plane for the frame's depth so far hiding nothing
describe.skipIf(!WebGPU.module)('two-phase GPU culling on WebGPU', () => {
  it('draws in the second phase what the first left out, once, by impostors and by the raster', {
    tags: ['medium'],
  }, async () => {
    const plugin = await createWebGPUPlugin(DefaultPluginSpec(), { width: Size, height: Size });
    try {
      await plugin.init();
      const graphics = plugin.canvas3d!.graphics;
      const scene = Scene.create(graphics);
      scene.add(
        createMergedRenderObject(
          [
            createMember(Vec3.create(0, 0, 0), ColorNames.orange, false),
            createMember(Vec3.create(0, 4, -3), ColorNames.green, true),
          ],
          { gpuCulling: true },
        ),
      );
      scene.commit();

      // all instances well on screen and behind the near plane: tested for occlusion
      const camera = new Camera();
      Viewport.set(camera.viewport, 0, 0, Size, Size);
      camera.setState({ ...camera.getFocus(Vec3.create(0, 2, -44), 90), radius: 120, radiusMax: 120 }, 0);
      camera.update();

      const levelSize = 64;
      const levelCount = Math.log2(levelSize) + 1;
      let version = 0;
      /** `depth` of each level's texel at `x` of its size, the levels side by side */
      const createPyramid = (depth: (x: number) => number) => {
        const texture = graphics.resources.texture('image-float32', 'r', 'float', 'nearest');
        const width = 2 * levelSize - 1;
        const array = new Float32Array(width * levelSize);
        for (let i = 0, offset = 0; i < levelCount; offset += levelSize >> i, ++i) {
          const size = levelSize >> i;
          for (let y = 0; y < size; ++y) {
            for (let x = 0; x < size; ++x) array[y * width + offset + x] = depth(x / size);
          }
        }
        texture.load({ array, width, height: levelSize });
        return {
          texture,
          get: (): OcclusionPyramid => ({
            texture,
            levelCount,
            minLevel: 0,
            width: levelSize,
            height: levelSize,
            view: camera.view,
            projection: camera.projection,
            near: camera.near,
            far: camera.far,
            version: ++version,
            now: 0,
            of: 0,
            isSettled: false,
          }),
        };
      };
      const hiding = createPyramid(() => 1);
      const clear = createPyramid(() => 0);
      const half = createPyramid((x) => (x < 0.5 ? 1 : 0));
      const target = graphics.createRenderTarget(Size, Size, 'depth-stencil');
      const read = async () => {
        graphics.flush();
        return Array.from(await graphics.readRenderTarget(target, 0, 0, Size, Size));
      };

      // the raster's input of its last view
      const renderable = scene.renderables[0];
      const getRasterInput = renderable.getRasterInput!;
      let input: ReturnType<typeof getRasterInput>;
      renderable.getRasterInput = (...args) => {
        input = getRasterInput(...args) ?? input;
        return input;
      };

      for (const props of [{ sphereRaster: 'off' }, { sphereRaster: 'auto', sphereRasterRadius: 8 }] as const) {
        if (props.sphereRaster !== 'off' && !graphics.capabilities.atomicMinMax64) continue;
        const renderer = Renderer.create(graphics, props as Partial<RendererProps>);
        renderer.setViewport(0, 0, Size, Size);
        await graphics.resources.preparePipelines(
          renderer.collect({ name: 'opaque' }, scene, graphics.describeTarget(target)),
        );
        const first = (frame = createFrame()) => {
          renderer.update(camera, scene, frame);
          renderer.prepareCull(scene, true);
          renderer.prepareSphereRaster(scene, camera);
          graphics.beginRenderPass(target);
          renderer.clear(true);
          renderer.renderOpaque(scene, camera);
          return frame;
        };
        const whole = async () => {
          renderer.setOcclusionPyramid(null);
          first();
          return read();
        };
        // the kernels and the resolve compile in the background
        let reference: number[] = [];
        for (let i = 0; i < 30; ++i) {
          reference = await whole();
          await graphics.resources.pending.whenReady();
          if (i > 5 && (await whole()).every((v, k) => v === reference[k])) break;
        }
        expect(new Set(reference).size).toBeGreaterThan(4);

        // no pyramid: the first phase left out nothing, no second
        expect(renderer.cullSecondPending).toBe(0);

        // all hidden by the previous frame's: nothing drawn yet
        renderer.setOcclusionPyramid(hiding.get);
        first();
        expect(renderer.cullSecondPending).toBe(1);
        const firstPart = await read();
        expect(firstPart).not.toEqual(reference);
        expect(new Set(firstPart).size).toBeLessThanOrEqual(2);
        // nothing hidden by the frame's own: all drawn by the second part, the image the same; the second's lists
        // (levels: a draw block each) watched
        const renderItem = (scene.renderables[0] as unknown as { renderItem: { render: (...a: unknown[]) => void } })
          .renderItem;
        const draws = vi.spyOn(renderItem, 'render');
        renderer.prepareCullSecond(scene, clear.get());
        graphics.beginRenderPass(target);
        renderer.renderOpaqueSecond(scene, camera);
        expect(await read()).toEqual(reference);
        const secondLists = draws.mock.calls.map((c) => c[2]).filter(Array.isArray);

        // the left hidden by the previous frame's: the first part the right, the second the left after it
        await whole();
        renderer.setOcclusionPyramid(half.get);
        const frame = first();
        const rightOnly = await read();
        expect(new Set(rightOnly).size).toBeGreaterThan(2);
        expect(rightOnly).not.toEqual(reference);
        renderer.prepareCullSecond(scene, clear.get());
        graphics.beginRenderPass(target);
        draws.mockClear();
        renderer.renderOpaqueSecond(scene, camera);
        expect(await read()).toEqual(reference);
        // the next frame's second: the same level objects (no draw block made again each frame)
        const nextLists = draws.mock.calls.map((c) => c[2]).filter(Array.isArray);
        expect(secondLists.length).toBeGreaterThan(0);
        expect(nextLists.flat()).toEqual(secondLists.flat());
        for (let i = 0; i < secondLists.flat().length; ++i) expect(nextLists.flat()[i]).toBe(secondLists.flat()[i]);
        draws.mockRestore();
        if (props.sphereRaster !== 'off') {
          // each phase with instances of chunks and of single spheres in the raster's regions, the second's after the
          // first's: else the above does not test drawing the new ones only
          const all = new Uint32Array(await input!.records.readAsync());
          const second = new Uint32Array(await input!.secondRecords.readAsync());
          for (let s = 0; s < 2; ++s) {
            const o = (input!.recordBase + s) * input!.recordWords + 1;
            expect(second[o]).toBeGreaterThan(0);
            expect(all[o]).toBeGreaterThan(second[o]);
          }
        }

        // the frame's later views: all from the lists, no second phase again
        first(frame);
        expect(renderer.cullSecondPending).toBe(0);
        expect(await read()).toEqual(reference);

        // the view at rest, the draws without instances left out: not those of what the second phase alone found
        await whole();
        renderer.setOcclusionPyramid(hiding.get);
        const resting = first();
        renderer.prepareCullSecond(scene, clear.get());
        graphics.beginRenderPass(target);
        renderer.renderOpaqueSecond(scene, camera);
        expect(await read()).toEqual(reference);
        await until(() => !!renderable.recordsCompact);
        first(resting);
        expect(renderer.cullSecondPending).toBe(0);
        expect(await read()).toEqual(reference);

        // hidden by the frame's own too: stays out
        await whole();
        renderer.setOcclusionPyramid(hiding.get);
        first();
        renderer.prepareCullSecond(scene, hiding.get());
        graphics.beginRenderPass(target);
        renderer.renderOpaqueSecond(scene, camera);
        expect(await read()).toEqual(firstPart);

        // drawn by the first, not again by the second: only the first part draws
        await whole();
        renderer.setOcclusionPyramid(clear.get);
        first();
        const drawnFirst = await read();
        expect(drawnFirst).toEqual(reference);
        const item = scene.renderables[0].renderItem;
        renderer.prepareCullSecond(scene, clear.get());
        graphics.beginRenderPass(target);
        renderer.clear(true);
        const resolve = item.renderFullscreen;
        item.renderFullscreen = () => true;
        renderer.renderOpaqueSecond(scene, camera);
        item.renderFullscreen = resolve;
        expect(new Set(await read()).size).toBeLessThanOrEqual(2);
        // the chunk counts being read back: their buffer goes with the renderer
        await graphics.resources.pending.whenReady();
        renderer.dispose();
      }
      target.destroy();
      expect(graphics.takeErrors?.() ?? []).toEqual([]);
    } finally {
      plugin.dispose();
    }
  });

  // the frame of a jump without levels of its own (a draw compiling, so no second phase): the next frame culls again
  it('culls again after a view moved with no new levels', async () => {
    const plugin = await createWebGPUPlugin(DefaultPluginSpec(), { width: Size, height: Size });
    try {
      await plugin.init();
      const graphics = plugin.canvas3d!.graphics;
      const scene = Scene.create(graphics);
      scene.add(
        createMergedRenderObject([createMember(Vec3.create(0, 0, 0), ColorNames.orange, false)], { gpuCulling: true }),
      );
      scene.commit();
      const camera = new Camera();
      Viewport.set(camera.viewport, 0, 0, Size, Size);
      camera.setState({ ...camera.getFocus(Vec3.create(0, 2, -44), 90), radius: 120, radiusMax: 120 }, 0);
      camera.update();
      const getPyramid = createHidingPyramid(graphics, camera);
      const target = graphics.createRenderTarget(Size, Size, 'depth-stencil');
      const renderer = Renderer.create(graphics, { sphereRaster: 'off' });
      renderer.setViewport(0, 0, Size, Size);
      await graphics.resources.preparePipelines(
        renderer.collect({ name: 'opaque' }, scene, graphics.describeTarget(target)),
      );
      let version = 0;
      const frame = (pyramid: OcclusionPyramid) => {
        renderer.setOcclusionPyramid(() => pyramid);
        renderer.update(camera, scene, createFrame());
        renderer.prepareCull(scene, true);
        renderer.prepareSphereRaster(scene, camera);
        graphics.beginRenderPass(target);
        renderer.clear(true);
        renderer.renderOpaque(scene, camera);
        graphics.flush();
        return renderer.cullSecondPending;
      };
      // at rest: the levels settled, nothing culled again
      // (the kernels compile in the background)
      for (let i = 0; i < 12; ++i) {
        frame(getPyramid(++version));
        await graphics.resources.pending.whenReady();
      }
      expect(frame(getPyramid(version, 0, true))).toBe(1);
      expect(frame(getPyramid(version, 0, true))).toBe(0);
      // a jump, the same levels: culled, its second phase not run
      camera.setState({ ...camera.getFocus(Vec3.create(0, 3, -44), 90), radius: 120, radiusMax: 120 }, 0);
      camera.update();
      expect(frame(getPyramid(version, 1))).toBe(1);
      // the frame after: culled again, so it has a second phase
      expect(frame(getPyramid(version, 1))).toBe(1);
      await graphics.resources.pending.whenReady();
      renderer.dispose();
      target.destroy();
      expect(graphics.takeErrors?.() ?? []).toEqual([]);
    } finally {
      plugin.dispose();
    }
  });

  // its last lists of the GPU's lack what was hidden then, whatever is in front since: not drawn for a view they are of
  // what a first phase drew is told in the word of a copy's cell, held once with the poses of a list's objects
  it.each([false, true])(
    'draws in the second phase what the first left out of each of two objects of the same poses (by groups: %s)',
    async (grouped) => {
      if (grouped) cullByGroups();
      const plugin = await createWebGPUPlugin(DefaultPluginSpec(), { width: Size, height: Size });
      try {
        await plugin.init();
        const graphics = plugin.canvas3d!.graphics;
        const getPoseSets = watchPoseSets(graphics.compute!);
        const columns = 12;
        const count = columns * columns;
        const positions = Float32Array.from({ length: count * 3 }, (_, k) =>
          k % 3 === 2
            ? 0
            : ((k % 3 ? Math.floor(k / 3 / columns) : Math.floor(k / 3) % columns) - (columns - 1) / 2) * 6,
        );
        const rotations = Float32Array.from({ length: count * 4 }, (_, k) => (k % 4 === 3 ? 1 : 0));
        const poses = InstanceTransforms.ofPoses({ positions, rotations, count, first: 0, center: Vec3() });
        // the one's spheres beside the other's: at the edge of what is hidden the one's copy is, the other's not
        const objects = [-2, 2].map((x, i) => {
          const sphere = Sphere3D.create(Vec3.create(x, 0, 0), 1);
          const props = { ...PD.getDefaultValues(Spheres.Params), cellSize: 8, batchSize: 32 };
          const spheres = Spheres.create(new Float32Array([x, 0, 0]), new Float32Array(1), 1);
          const simple = BaseGeometry.createSimple(
            [ColorNames.orange, ColorNames.blue][i],
            1,
            createPosesTransform(poses, sphere, 8, 32, undefined, true),
          );
          const values = Spheres.Utils.createValues(
            spheres,
            simple.transform,
            simple.locationIterator,
            simple.theme,
            props,
          );
          const member = createRenderObject('spheres', values, Spheres.Utils.createRenderableState(props), -1);
          return createMergedRenderObject([member], { gpuCulling: true });
        });
        const target = graphics.createRenderTarget(Size, Size, 'depth-stencil');
        const camera = new Camera();
        Viewport.set(camera.viewport, 0, 0, Size, Size);
        camera.setState({ ...camera.getFocus(Vec3(), 45), radius: 60, radiusMax: 60 }, 0);
        camera.update();
        const half = createHidingPyramid(graphics, camera, (x) => (x < 0.5 ? 1 : 0));
        const clear = createHidingPyramid(graphics, camera, () => 0);

        for (const order of [objects, [...objects].reverse()]) {
          const scene = Scene.create(graphics);
          for (const o of order) scene.add(o);
          scene.commit();
          const renderer = Renderer.create(graphics, { sphereRaster: 'off' });
          renderer.setViewport(0, 0, Size, Size);
          await graphics.resources.preparePipelines(
            renderer.collect({ name: 'opaque' }, scene, graphics.describeTarget(target)),
          );
          let version = 0;
          const read = async () => {
            graphics.flush();
            return Array.from(await graphics.readRenderTarget(target, 0, 0, Size, Size));
          };
          const draw = async (pyramid?: OcclusionPyramid) => {
            renderer.setOcclusionPyramid(pyramid ? () => pyramid : null);
            renderer.update(camera, scene, createFrame());
            renderer.prepareCull(scene, true);
            graphics.beginRenderPass(target);
            renderer.clear(true);
            renderer.renderOpaque(scene, camera);
            return read();
          };
          // (the kernels compile in the background)
          for (let i = 0; i < 8; ++i) {
            await draw();
            await graphics.resources.pending.whenReady();
          }
          expect(getPoseSets()).toMatchObject([{ holders: 2, parts: 1 }]);
          const all = await draw();
          for (let i = 0; i < 2; ++i) {
            expect(await draw(half(++version))).not.toEqual(all);
            expect(renderer.cullSecondPending).toBe(2);
            renderer.prepareCullSecond(scene, clear(++version));
            graphics.beginRenderPass(target);
            renderer.renderOpaqueSecond(scene, camera);
            expect(await read()).toEqual(all);
          }
          await graphics.resources.pending.whenReady();
          renderer.dispose();
          scene.clear();
        }
        target.destroy();
        expect(graphics.takeErrors?.() ?? []).toEqual([]);
      } finally {
        plugin.dispose();
      }
    },
  );

  it('draws whole an object left to the CPU culling, what hid it as the GPU last culled it gone', async () => {
    const plugin = await createWebGPUPlugin(DefaultPluginSpec(), { width: Size, height: Size });
    try {
      await plugin.init();
      const graphics = plugin.canvas3d!.graphics;
      if (!graphics.capabilities.atomicMinMax64) return;
      const scene = Scene.create(graphics);
      // culled on the GPU for the sphere raster alone
      scene.add(
        createMergedRenderObject([createMember(Vec3.create(0, 0, 0), ColorNames.orange, false)], {
          gpuCulling: true,
          rasterOnly: true,
        }),
      );
      scene.commit();
      const camera = new Camera();
      Viewport.set(camera.viewport, 0, 0, Size, Size);
      camera.setState({ ...camera.getFocus(Vec3.create(0, 2, -44), 90), radius: 120, radiusMax: 120 }, 0);
      camera.update();
      const target = graphics.createRenderTarget(Size, Size, 'depth-stencil');
      const renderer = Renderer.create(graphics, { sphereRaster: 'on', sphereRasterRadius: 8 });
      renderer.setViewport(0, 0, Size, Size);
      await graphics.resources.preparePipelines(
        renderer.collect({ name: 'opaque' }, scene, graphics.describeTarget(target)),
      );
      /** the colors of a frame */
      const draw = async () => {
        renderer.update(camera, scene, createFrame());
        renderer.prepareCull(scene);
        renderer.prepareSphereRaster(scene, camera);
        graphics.beginRenderPass(target);
        renderer.clear(true);
        renderer.renderOpaque(scene, camera);
        graphics.flush();
        const pixels = await graphics.readRenderTarget(target, 0, 0, Size, Size);
        await graphics.resources.pending.whenReady();
        return new Set(pixels).size;
      };
      const getPyramid = createHidingPyramid(graphics, camera);
      renderer.setOcclusionPyramid(() => getPyramid(1));
      // (the kernels compile in the background)
      let colors = 0;
      for (let i = 0; i < 20 && (i === 0 || colors > 2); ++i) colors = await draw();
      expect(colors).toBeLessThanOrEqual(2);
      renderer.setOcclusionPyramid(null);
      renderer.setProps({ sphereRaster: 'off' });
      expect(await draw()).toBeGreaterThan(2);
      renderer.dispose();
      target.destroy();
      expect(graphics.takeErrors?.() ?? []).toEqual([]);
    } finally {
      plugin.dispose();
    }
  });

  it("draws by impostors an object whose resolve isn't ready, also where the raster draws all its spheres", {
    tags: ['medium'],
  }, async () => {
    const plugin = await createWebGPUPlugin(DefaultPluginSpec(), { width: Size, height: Size });
    try {
      await plugin.init();
      const graphics = plugin.canvas3d!.graphics;
      if (!graphics.capabilities.atomicMinMax64) return;
      const scene = Scene.create(graphics);
      scene.add(
        createMergedRenderObject([createMember(Vec3.create(0, 0, 0), ColorNames.orange, false)], { gpuCulling: true }),
      );
      scene.commit();
      const camera = new Camera();
      Viewport.set(camera.viewport, 0, 0, Size, Size);
      camera.setState({ ...camera.getFocus(Vec3.create(0, 2, -44), 90), radius: 120, radiusMax: 120 }, 0);
      camera.update();
      const target = graphics.createRenderTarget(Size, Size, 'depth-stencil');
      const pixels = watchRasterPixels(graphics);
      onTestFinished(() => pixels.stop());
      const renderer = Renderer.create(graphics, { sphereRaster: 'only', sphereRasterRadius: 8 });
      renderer.setViewport(0, 0, Size, Size);
      await graphics.resources.preparePipelines(
        renderer.collect({ name: 'opaque' }, scene, graphics.describeTarget(target)),
      );
      const draw = async () => {
        renderer.update(camera, scene, createFrame());
        renderer.prepareCull(scene, true);
        renderer.prepareSphereRaster(scene, camera);
        graphics.beginRenderPass(target);
        renderer.clear(true);
        renderer.renderOpaque(scene, camera);
        graphics.flush();
        return Array.from(await graphics.readRenderTarget(target, 0, 0, Size, Size));
      };
      for (let i = 0; i < 8; ++i) {
        await draw();
        await graphics.resources.pending.whenReady();
      }
      expect(await pixels.count()).toBeGreaterThan(0);
      const item = scene.renderables[0].renderItem;
      const resolve = item.renderFullscreen;
      item.renderFullscreen = () => false;
      expect(new Set(await draw()).size).toBeGreaterThan(4);
      item.renderFullscreen = resolve;
      await graphics.resources.pending.whenReady();
      renderer.dispose();
      target.destroy();
      expect(graphics.takeErrors?.() ?? []).toEqual([]);
    } finally {
      plugin.dispose();
    }
  });

  // the levels are of the main camera: built from the eyes' depth they could hide what the next mono frame sees
  it('builds one pyramid of both eyes from the depth of a stereo frame', async () => {
    const plugin = await createWebGPUPlugin(DefaultPluginSpec(), { width: Size, height: Size });
    try {
      await plugin.init();
      const canvas = plugin.canvas3d!;
      const frame = async () => {
        canvas.commit(true);
        canvas.requestDraw();
        canvas.tick(now(), { isSynchronous: true });
        await canvas.graphics.resources.pending.whenReady();
      };
      // the levels built without objects culled on the GPU (an empty scene)
      canvas.setProps({ hiZ: { enabled: true } } as never);
      await frame();
      const render = vi.spyOn(HiZPass.prototype, 'render');
      const clear = vi.spyOn(HiZPass.prototype, 'clear');
      await frame();
      expect(render).toHaveBeenCalled();
      const pass = render.mock.contexts[0];
      expect(pass.gpuPyramid).toBeDefined();
      expect(pass.gpuPyramid?.second).toBeUndefined();
      // the CPU test's levels as read back of a frame before (an empty scene reads none back)
      const cpu = pass as unknown as { ready: boolean };
      const cpuReady = () => cpu.ready;
      cpu.ready = true;

      canvas.setProps({ camera: { stereo: { name: 'on', params: {} } } } as never);
      render.mockClear();
      clear.mockClear();
      // the eyes side by side: the left's levels, then the right's (`OcclusionPyramid.second`), once the stereo frame's
      // draws are ready (no levels of a frame with draws skipped)
      for (let i = 0; i < 10 && !pass.gpuPyramid?.second; ++i) await frame();
      expect(render).toHaveBeenCalled();
      expect(clear).not.toHaveBeenCalled();
      const second = pass.gpuPyramid?.second;
      expect(second).toBeDefined();
      expect(second!.split).toBeCloseTo(0.5, 2);
      // the CPU test's levels the main camera's of before: let go (stereo off, they would test the view of then)
      expect(cpuReady()).toBe(false);

      render.mockRestore();
      clear.mockRestore();
    } finally {
      plugin.dispose();
    }
  });

  // a mesh's caps are of the copies cut that each phase draws, those of the second with the second part
  it('draws clipped objects with their solid interiors as without occlusion', { tags: ['medium'] }, async () => {
    const plugin = await createWebGPUPlugin(DefaultPluginSpec(), { width: Size, height: Size });
    const { cutLeast } = MergedCullerLimits;
    try {
      await plugin.init();
      const graphics = plugin.canvas3d!.graphics;
      const camera = new Camera();
      Viewport.set(camera.viewport, 0, 0, Size, Size);
      camera.setState({ ...camera.getFocus(Vec3.create(0, 0, -44), 45), radius: 120, radiusMax: 120 }, 0);
      camera.update();

      const levelSize = 64;
      const createPyramid = (depth: (x: number) => number) => {
        const texture = graphics.resources.texture('image-float32', 'r', 'float', 'nearest');
        const width = 2 * levelSize - 1;
        const array = new Float32Array(width * levelSize);
        for (let i = 0, offset = 0; levelSize >> i > 0; offset += levelSize >> i, ++i) {
          const size = levelSize >> i;
          for (let y = 0; y < size; ++y) {
            for (let x = 0; x < size; ++x) array[y * width + offset + x] = depth(x / size);
          }
        }
        texture.load({ array, width, height: levelSize });
        let version = 0;
        return (): OcclusionPyramid => ({
          texture,
          levelCount: Math.log2(levelSize) + 1,
          minLevel: 0,
          width: levelSize,
          height: levelSize,
          view: camera.view,
          projection: camera.projection,
          near: camera.near,
          far: camera.far,
          version: ++version,
          now: 0,
          of: 0,
          isSettled: false,
        });
      };
      const half = createPyramid((x) => (x < 0.5 ? 1 : 0));
      const clear = createPyramid(() => 0);
      const target = graphics.createRenderTarget(Size, Size, 'depth-stencil');
      const read = async () => {
        graphics.flush();
        return Array.from(await graphics.readRenderTarget(target, 0, 0, Size, Size));
      };

      const variants: [string, boolean, Partial<RendererProps>, number?][] = [
        ['spheres', true, { sphereRaster: 'off' }],
        ['spheres', true, { sphereRaster: 'auto', sphereRasterRadius: 8 }],
        ['mesh', true, { sphereRaster: 'off' }],
        ['mesh', false, { sphereRaster: 'off' }],
        // the cut copies' regions short of room: in the second phase, in both
        ['mesh', true, { sphereRaster: 'off' }, 6],
        ['mesh', true, { sphereRaster: 'off' }, 1],
      ];
      const images = new Map<string, number[]>();
      const pixels = watchRasterPixels(graphics);
      onTestFinished(() => pixels.stop());
      for (const [geometry, solidInterior, props, least = cutLeast] of variants) {
        MergedCullerLimits.cutLeast = least;
        if (props.sphereRaster !== 'off' && !graphics.capabilities.atomicMinMax64) continue;
        const clip = { clip: ClipPlane, solidInterior };
        const scene = Scene.create(graphics);
        scene.add(
          createMergedRenderObject(
            geometry === 'mesh'
              ? [createMeshMember(Vec3.create(0, 0, 0), ColorNames.orange, clip)]
              : [createMember(Vec3.create(0, 0, 0), ColorNames.orange, false, { ...clip, sizeFactor: 6 }, 8)],
            { gpuCulling: true },
          ),
        );
        scene.commit();
        const renderer = Renderer.create(graphics, props);
        renderer.setViewport(0, 0, Size, Size);
        await graphics.resources.preparePipelines(
          renderer.collect({ name: 'opaque' }, scene, graphics.describeTarget(target)),
        );
        const first = () => {
          renderer.update(camera, scene, createFrame());
          renderer.prepareCull(scene, true);
          renderer.prepareSphereRaster(scene, camera);
          graphics.beginRenderPass(target);
          renderer.clear(true);
          renderer.renderOpaque(scene, camera);
        };
        const whole = async () => {
          renderer.setOcclusionPyramid(null);
          first();
          return read();
        };
        let reference: number[] = [];
        for (let i = 0; i < 30; ++i) {
          reference = await whole();
          await graphics.resources.pending.whenReady();
          if (i > 5 && (await whole()).every((v, k) => v === reference[k])) break;
        }
        expect(new Set(reference).size).toBeGreaterThan(4);
        expect((await pixels.count()) > 0).toBe(props.sphereRaster !== 'off');

        renderer.setOcclusionPyramid(half);
        first();
        expect(renderer.cullSecondPending).toBe(1);
        expect(await read()).not.toEqual(reference);
        renderer.prepareCullSecond(scene, clear());
        graphics.beginRenderPass(target);
        renderer.renderOpaqueSecond(scene, camera);
        expect(await read()).toEqual(reference);
        images.set(`${geometry} ${solidInterior}`, reference);
        // the chunk counts being read back: their buffer goes with the renderer
        await graphics.resources.pending.whenReady();
        renderer.dispose();
      }
      // the mesh's caps were drawn: else the above does not test them
      expect(images.get('mesh true')).not.toEqual(images.get('mesh false'));
      target.destroy();
      expect(graphics.takeErrors?.() ?? []).toEqual([]);
    } finally {
      MergedCullerLimits.cutLeast = cutLeast;
      plugin.dispose();
    }
  });
});

const ClipPlane = {
  variant: 'pixel',
  objects: [
    {
      type: 'plane',
      invert: false,
      position: Vec3.create(0, 0, -48),
      rotation: { axis: Vec3.create(1, 0, 0), angle: 70 },
      scale: Vec3.create(1, 1, 1),
      transform: Mat4.identity(),
    },
  ],
};

/** The grid of three columns of `createMember`, of a mesh sphere */
function createMeshMember(offset: Vec3, color: number, extra: object) {
  const state = MeshBuilder.createState();
  addSphere(state, Vec3.origin, 6, 2);
  const mesh = MeshBuilder.getMesh(state);
  const instances = 3 * 12;
  const transforms = new Float32Array(instances * 16);
  for (let i = 0; i < instances; ++i) {
    const t = Vec3.add(Vec3(), offset, Vec3.create(((i % 3) - 1) * 26, 0, -Math.floor(i / 3) * 8));
    Mat4.toArray(Mat4.fromTranslation(Mat4(), t), transforms, i * 16);
  }
  const props = { ...PD.getDefaultValues(Mesh.Params), cellSize: 8, batchSize: 32, ...extra } as PD.Values<Mesh.Params>;
  const transform = createTransform(transforms, instances, Sphere3D.create(Vec3(), 8), props.cellSize, props.batchSize);
  const simple = BaseGeometry.createSimple(color as never, 1, transform);
  const values = Mesh.Utils.createValues(mesh, simple.transform, simple.locationIterator, simple.theme, props);
  return createRenderObject('mesh', values, Mesh.Utils.createRenderableState(props), -1);
}

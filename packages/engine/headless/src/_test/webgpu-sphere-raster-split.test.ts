/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author Alexander Rose <alexander.rose@weirdbyte.de>
 * @author David Sehnal <david.sehnal@gmail.com>
 */

import { afterAll, describe, expect, it, onTestFinished, vi } from 'vitest';
import { ColorNames } from '@molstar/core/util/color/names';
import { ValueCell } from '@molstar/core/util';
import { ParamDefinition as PD } from '@molstar/core/util/param-definition';
import { Mat4, Vec3, Vec4 } from '@molstar/core/math/linear-algebra';
import { Sphere3D } from '@molstar/core/math/geometry/primitives/sphere3d';
import { Spheres } from '@molstar/graphics/geo/geometry/spheres/spheres';
import { createTransform } from '@molstar/graphics/geo/geometry/transform-data';
import { AutoGpuCullingMinRasterSpheres, BaseGeometry } from '@molstar/graphics/geo/geometry/base';
import { setLodLevelsByDistance } from './lod-levels-by-distance.js';
import { Renderer, type RendererProps } from '@molstar/graphics/gl/renderer';
import { createFrame, type MultiDrawBaseData } from '@molstar/graphics/gl/renderable';
import type { ComputeContext, StorageBuffer } from '@molstar/graphics/gl/compute';
import { createMergedRenderObject, createRenderObject, hasForeignResources } from '@molstar/graphics/gl/render-object';
import type { GraphicsContext } from '@molstar/graphics/gl/context';
import { MergedCullerCounts, MergedCullerLimits } from '@molstar/graphics/gl/renderable/merged-culler';
import type { SpheresValues } from '@molstar/graphics/gl/renderable/spheres';
import { AutoItemClass } from '@molstar/graphics/gl/compute/cell-cull';
import { StoreClasses } from '@molstar/graphics/gl/compute/paged-stages';
import { CulledRegionAnyLevel } from '@molstar/graphics/gl/culled-data';
import { Scene } from '@molstar/graphics/gl/scene';
import { Camera } from '@molstar/graphics/canvas3d/camera';
import { Viewport } from '@molstar/graphics/canvas3d/camera/util';
import {
  ParticleTargetRepresentationParams,
  type ParticleTargetRepresentationProps,
} from '@molstar/graphics/repr/particles/representation/target/common';
import { createTargetPagedObject } from '@molstar/graphics/repr/particles/representation/target/paged';
import { Theme } from '@molstar/graphics/theme/theme';
import { SyncRuntimeContext } from '@molstar/core/task/execution/synchronous';
import { CustomProperties } from '@molstar/model/model/custom-property';
import type { ParticleList, ParticleSites, ParticleSiteTrace } from '@molstar/model/model/particles/particle-list';
import { ParticleSlots } from '@molstar/model/model/particles/particle-slots';
import type { MergedWants } from '@molstar/graphics/gl/renderable/merged-wants';
import { HeadlessPluginContext } from '@molstar/engine-headless/context';
import { DefaultPluginSpec } from '@molstar/engine/default-spec';
import { cullByGroups } from './instance-groups.js';
import { watchRasterPixels } from './raster-pixels.js';
import { createWebGPUPlugin } from './webgpu-plugin.js';
import { WebGPU } from './webgpu-module.js';

const Size = 96;

/**
 * Five spheres (`stride`: at a level keeping every so many, 5 one of them, as far instances draw whole units), as
 * instances in three columns receding from the camera, the grid's origin at `offset`
 */
function createMember(
  offset: Vec3,
  color: number,
  stride?: number,
  levels?: Parameters<typeof setLodLevelsByDistance>[1],
  size = 5,
) {
  const of = [0, 0, 0, 1.2, 0, 0, 0, 1.2, 0, -1.2, 0, 0, 0, -1.2, 0];
  // more than five each a little beside one of those
  const centers = Float32Array.from({ length: size * 3 }, (_, i) => of[i % 15] + Math.floor(i / 15) * 0.05);
  const spheres = Spheres.create(
    centers,
    Float32Array.from({ length: size }, (_, i) => i),
    size,
  );
  const count = 3 * 12;
  const transforms = new Float32Array(count * 16);
  for (let i = 0; i < count; ++i) {
    const t = Vec3.add(Vec3(), offset, Vec3.create(((i % 3) - 1) * 6, 0, -Math.floor(i / 3) * 8));
    Mat4.toArray(Mat4.fromTranslation(Mat4(), t), transforms, i * 16);
  }
  const props = {
    ...PD.getDefaultValues(Spheres.Params),
    cellSize: 8,
    batchSize: 32,
  };
  const transform = createTransform(transforms, count, Sphere3D.create(Vec3(), 2.5), props.cellSize, props.batchSize);
  const simple = BaseGeometry.createSimple(color as never, 1, transform);
  const values = Spheres.Utils.createValues(spheres, simple.transform, simple.locationIterator, simple.theme, props);
  if (stride) setLodLevelsByDistance(values, [{ minDistance: 0, maxDistance: 1e7, stride, scaleBias: 1 }], 1);
  if (levels) setLodLevelsByDistance(values, levels, 1);
  return createRenderObject('spheres', values, Spheres.Utils.createRenderableState(props), -1);
}

// merged objects culled on the GPU: the culler puts the instances the raster draws into regions of their own, the
// impostors draw the others (the split per instance)
describe.skipIf(!WebGPU.module)('sphere raster split per instance on WebGPU', () => {
  // one plugin for the file, its kernels and pipelines compiled once: each test draws its own scene with its own renderer
  let context: HeadlessPluginContext | undefined;
  const shared = async () => {
    if (!context) {
      context = await createWebGPUPlugin(DefaultPluginSpec(), { width: Size, height: Size });
      await context.init();
    }
    return context;
  };
  afterAll(() => context?.dispose());

  // orthographic: every instance the same size on screen, so the raster takes the near ones too at its radius
  it.each([
    ['perspective', false],
    ['orthographic', false],
    ['orthographic', true],
  ] as const)(
    'draws the near instances as impostors, the far ones by the raster, as the impostors draw all (%s, by groups: %s)',
    async (mode, grouped) => {
      if (grouped) cullByGroups();
      const plugin = await shared();
      const graphics = plugin.canvas3d!.graphics;
      if (!graphics.capabilities.atomicMinMax64) return;
      const members = [
        createMember(Vec3.create(0, 0, 0), ColorNames.orange),
        createMember(Vec3.create(0, 4, -3), ColorNames.green),
      ];
      const scene = Scene.create(graphics);
      const merged = createMergedRenderObject(members, { gpuCulling: true });
      scene.add(merged);
      scene.commit();
      const renderable = scene.renderables[0];

      // along the columns, from just in front of the first instances
      const camera = new Camera();
      Viewport.set(camera.viewport, 0, 0, Size, Size);
      camera.setState(
        { ...camera.getFocus(Vec3.create(0, 2, -40), 50), position: Vec3.create(0, 6, 14), radiusMax: 120, mode },
        0,
      );
      camera.update();

      const target = graphics.createRenderTarget(Size, Size, 'depth-stencil');
      const render = async (props: Partial<RendererProps>) => {
        const renderer = Renderer.create(graphics, props);
        await graphics.resources.preparePipelines(
          renderer.collect({ name: 'opaque' }, scene, graphics.describeTarget(target)),
        );
        let resolved = 0;
        const item = renderable.renderItem;
        const renderFullscreen = item.renderFullscreen!;
        item.renderFullscreen = (...args) => {
          const drawn = renderFullscreen(...args);
          if (drawn) resolved += 1;
          return drawn;
        };
        const frame = async () => {
          resolved = 0;
          renderer.setViewport(0, 0, Size, Size);
          renderer.update(camera, scene, createFrame());
          renderer.prepareCull(scene);
          renderer.prepareSphereRaster(scene, camera);
          graphics.beginRenderPass(target);
          renderer.clear(true);
          renderer.renderOpaque(scene, camera);
          graphics.flush();
          return Array.from(await graphics.readRenderTarget(target, 0, 0, Size, Size));
        };
        let pixels: number[] = [];
        // the culling and raster kernels and the resolve compile in the background
        for (let i = 0; i < 30; ++i) {
          pixels = await frame();
          await graphics.resources.pending.whenReady();
          if (props.sphereRaster === 'off' ? i > 3 : resolved > 0 && i > 3) break;
        }
        // the same view again: the opaque pass replays its recording (`drawLists`), with the raster on too
        for (let i = 0; i < 4; ++i) await frame();
        const { drawLists } = graphics.stats;
        const replayed = drawLists.replayed;
        const direct = drawLists.chunksDirect;
        const recorded = drawLists.recorded;
        expect(await frame()).toEqual(pixels);
        expect(drawLists.replayed).toBe(replayed + 1);
        expect(drawLists.chunksDirect).toBe(direct);
        expect(drawLists.recorded).toBe(recorded);
        if (props.sphereRaster !== 'off') expect(resolved).toBe(1);
        item.renderFullscreen = renderFullscreen;
        // a context without compute (a switch to WebGL): the raster's buffers leave the object with its renderer, else
        // it counts as holding resources of the previous context and is dropped from the scene for good
        const noCompute = () => ({ resources: { ownsTexture: () => true } }) as unknown as GraphicsContext;
        if (props.sphereRaster !== 'off') expect(hasForeignResources(merged, noCompute())).toBe(true);
        renderer.dispose();
        expect(hasForeignResources(merged, noCompute())).toBe(false);
        return { pixels, resolved };
      };

      // the raster's input of its last view
      const getRasterInput = renderable.getRasterInput!;
      let input: ReturnType<typeof getRasterInput>;
      renderable.getRasterInput = (...args) => {
        input = getRasterInput(...args) ?? input;
        return input;
      };
      const impostors = await render({ sphereRaster: 'off' });
      expect(new Set(impostors.pixels).size).toBeGreaterThan(4);
      // orthographic the spheres about 2.2 px in radius at every distance: all of them the raster's at 4
      const sphereRasterRadius = mode === 'perspective' ? 2 : 4;
      const split = await render({ sphereRaster: 'on', sphereRasterRadius });
      expect(split.resolved).toBeGreaterThan(0);
      // `auto` draws objects culled on the GPU as `on`
      const auto = await render({ sphereRaster: 'auto', sphereRasterRadius });
      expect(auto.resolved).toBeGreaterThan(0);
      expect(auto.pixels).toEqual(split.pixels);

      // both kinds of region hold instances: the impostors' (near) and the raster's (far); orthographic the raster's
      renderable.getRasterInput = getRasterInput;
      expect(input).toBeDefined();
      const records = new Uint32Array(await input!.records.readAsync());
      const counts = (from: number, to: number) => {
        let n = 0;
        for (let r = from; r < to; ++r) n += records[r * input!.recordWords + 1];
        return n;
      };
      if (mode === 'perspective') expect(counts(0, input!.recordBase)).toBeGreaterThan(0);
      expect(counts(input!.recordBase, 2 * input!.recordBase)).toBeGreaterThan(0);

      // the same image, but where the raster's and the fragment stage's arithmetic decide an edge differently
      let differ = 0;
      for (let i = 0; i < impostors.pixels.length; i += 4) {
        const d = Math.max(
          Math.abs(impostors.pixels[i] - split.pixels[i]),
          Math.abs(impostors.pixels[i + 1] - split.pixels[i + 1]),
          Math.abs(impostors.pixels[i + 2] - split.pixels[i + 2]),
        );
        if (d > 8) differ += 1;
      }
      expect(differ).toBeLessThanOrEqual(Size * Size * 0.02);

      scene.clear();
      target.destroy();
      expect(graphics.takeErrors?.() ?? []).toEqual([]);
    },
  );

  // drawn by class (`getItemClassSizes`), a member's levels changed alone: its spheres of another class at a level, no new
  // layout (`takeLevelsChange`), the regions with room for every copy and not
  it.each([false, true])(
    'draws spheres of another class where the levels change alone (regions packed %s)',
    { tags: ['medium'] },
    async (packed) => {
      const plugin = await shared();
      const graphics = plugin.canvas3d!.graphics;
      const camera = new Camera();
      Viewport.set(camera.viewport, 0, 0, Size, Size);
      camera.setState(
        { ...camera.getFocus(Vec3.create(0, 2, -40), 50), position: Vec3.create(0, 6, 14), radiusMax: 120 },
        0,
      );
      camera.update();
      const target = graphics.createRenderTarget(Size, Size, 'depth-stencil');
      // 100 spheres by the stride: 100 and 13, or 5 and 34 of them
      const levels = (a: number, b: number) => [
        { minDistance: 0, maxDistance: 45, stride: a, scaleBias: 1 },
        { minDistance: 45, maxDistance: 1e7, stride: b, scaleBias: 1 },
      ];
      const createObject = (of: ReturnType<typeof levels>) => {
        const members = [
          createMember(Vec3.create(0, 0, 0), ColorNames.orange, undefined, of, 100),
          createMember(Vec3.create(0, 4, -3), ColorNames.green, undefined, of, 100),
        ];
        return { members, merged: createMergedRenderObject(members, { gpuCulling: true }) };
      };
      const draw = async (scene: Scene) => {
        const renderer = Renderer.create(graphics, { sphereRaster: 'off' });
        await graphics.resources.preparePipelines(
          renderer.collect({ name: 'opaque' }, scene, graphics.describeTarget(target)),
        );
        let pixels: number[] = [];
        for (let i = 0; i < 10; ++i) {
          renderer.setViewport(0, 0, Size, Size);
          renderer.update(camera, scene, createFrame());
          renderer.prepareCull(scene);
          graphics.beginRenderPass(target);
          renderer.clear(true);
          renderer.renderOpaque(scene, camera);
          graphics.flush();
          pixels = Array.from(await graphics.readRenderTarget(target, 0, 0, Size, Size));
          await graphics.resources.pending.whenReady();
        }
        renderer.dispose();
        return pixels;
      };
      const { regionSlots, regionLeast } = MergedCullerLimits;
      const itemClass = AutoItemClass.members;
      try {
        const plain = Scene.create(graphics);
        plain.add(createObject(levels(20, 3)).merged);
        plain.commit();
        const expected = await draw(plain);
        expect(new Set(expected).size).toBeGreaterThan(4);
        plain.clear();

        AutoItemClass.members = 1;
        if (packed) {
          MergedCullerLimits.regionSlots = 0;
          MergedCullerLimits.regionLeast = 1;
        }
        MergedCullerCounts.classes = 0;
        const scene = Scene.create(graphics);
        const { members, merged } = createObject(levels(1, 8));
        scene.add(merged);
        scene.commit();
        const before = await draw(scene);
        expect(MergedCullerCounts.classes).toBeGreaterThan(0);
        expect(before.join() === expected.join()).toBe(false);
        const { levels: changed, layouts } = MergedCullerCounts;
        for (const m of members) setLodLevelsByDistance(m.values as SpheresValues, levels(20, 3), 1);
        scene.update([merged], true);
        const after = await draw(scene);
        expect(MergedCullerCounts.levels).toBeGreaterThan(changed);
        expect(MergedCullerCounts.layouts).toBe(layouts);
        // the spheres nearly coincide: a last bit by the order drawn
        expect(after.reduce((d, v, i) => Math.max(d, Math.abs(v - expected[i])), 0)).toBeLessThanOrEqual(1);
        scene.clear();
      } finally {
        MergedCullerLimits.regionSlots = regionSlots;
        MergedCullerLimits.regionLeast = regionLeast;
        AutoItemClass.members = itemClass;
      }
      target.destroy();
      expect(graphics.takeErrors?.() ?? []).toEqual([]);
    },
  );

  // the levels' regions and the raster's smaller than their instances (`MergedCullerLimits.regionSlots`): a copy without
  // room is drawn at the coarsest level, by the raster or as impostors, none left out of any frame
  it.each([
    ['off', false, false],
    ['on', false, false],
    ['off', true, false],
    ['on', true, false],
    // an image's renders tell none of what the members want: the counts are read back all the same
    ['on', false, true],
  ] as const)(
    'draws copies without room coarser till the regions grew, none left out (raster %s, by class %s, an image %s)',
    async (sphereRaster, byClass, isImage) => {
      const plugin = await shared();
      const graphics = plugin.canvas3d!.graphics;
      if (!graphics.capabilities.atomicMinMax64) return;
      const camera = new Camera();
      Viewport.set(camera.viewport, 0, 0, Size, Size);
      camera.setState(
        { ...camera.getFocus(Vec3.create(0, 2, -40), 50), position: Vec3.create(0, 6, 14), radiusMax: 120 },
        0,
      );
      camera.update();
      const target = graphics.createRenderTarget(Size, Size, 'depth-stencil');
      const levels = [
        { minDistance: 0, maxDistance: 45, stride: 1, scaleBias: 1 },
        { minDistance: 45, maxDistance: 75, stride: 2, scaleBias: 1 },
        { minDistance: 75, maxDistance: 1e7, stride: 5, scaleBias: 1 },
      ];
      const written = watchRasterPixels(graphics);
      onTestFinished(() => written.stop());
      // the culler's regions, made again as they grow
      const { compute } = graphics as GraphicsContext & { compute: ComputeContext };
      let regions: StorageBuffer | undefined;
      const { createBuffer } = compute;
      const spy = vi.spyOn(compute, 'createBuffer').mockImplementation((bytes, label) => {
        const buffer = createBuffer.call(compute, bytes, label);
        if (label === 'culled instance indices') regions = buffer;
        return buffer;
      });
      onTestFinished(() => spy.mockRestore());
      const draw = async () => {
        const scene = Scene.create(graphics);
        const members = [
          createMember(Vec3.create(0, 0, 0), ColorNames.orange, undefined, levels),
          createMember(Vec3.create(0, 4, -3), ColorNames.green, undefined, levels),
        ];
        const wants: MergedWants | undefined = isImage
          ? { finest: new Uint8Array(2), count: 2, version: 0, drawn: true, made: false, want: () => {} }
          : undefined;
        scene.add(createMergedRenderObject(members, { gpuCulling: true, wants }));
        scene.commit();
        const renderer = Renderer.create(graphics, { sphereRaster, sphereRasterRadius: 8 });
        renderer.setStillViews(isImage);
        await graphics.resources.preparePipelines(
          renderer.collect({ name: 'opaque' }, scene, graphics.describeTarget(target)),
        );
        const { renderItem } = scene.renderables[0];
        const { render } = renderItem;
        let lists: MultiDrawBaseData[] = [];
        renderItem.render = (variant, globals, list) => {
          lists = list ?? [];
          render(variant, globals, list);
        };
        const frames: {
          pixels: number[];
          copies: number[];
          spilled: number;
          /** the pixels the raster wrote */
          rastered: number;
          slots: number;
        }[] = [];
        for (let i = 0; i < 12; ++i) {
          renderer.setViewport(0, 0, Size, Size);
          renderer.update(camera, scene, createFrame());
          renderer.prepareCull(scene);
          renderer.prepareSphereRaster(scene, camera);
          graphics.beginRenderPass(target);
          renderer.clear(true);
          renderer.renderOpaque(scene, camera);
          graphics.flush();
          const pixels = Array.from(await graphics.readRenderTarget(target, 0, 0, Size, Size));
          const indirect = lists[0]?.indirect;
          if (indirect) {
            const records = new Uint32Array(await (indirect.buffer as StorageBuffer).readAsync());
            const indices = new Uint32Array(await regions!.readAsync());
            const words = indirect.indexed ? 5 : 4;
            const regionCount = (sphereRaster === 'on' ? 2 : 1) * levels.length;
            const copies = new Set<number>();
            let spilled = 0;
            // the classes' after the regions', as many words (spheres')
            const classes = AutoItemClass.members <= members.length ? levels.length * StoreClasses : 0;
            for (let r = 0; r < regionCount * members.length + classes; ++r) {
              const count = records[r * words + 1];
              const first = records[r * words + words - 1];
              for (let k = 0; k < count; ++k) {
                const index = indices[first + k];
                if (index >= CulledRegionAnyLevel) spilled += 1;
                copies.add(index % CulledRegionAnyLevel);
              }
            }
            frames.push({
              pixels,
              copies: [...copies].sort((a, b) => a - b),
              spilled,
              rastered: await written.count(),
              slots: indices.length,
            });
          }
          await graphics.resources.pending.whenReady();
        }
        renderer.dispose();
        scene.clear();
        return frames;
      };
      const roomy = await draw();
      const reference = roomy[roomy.length - 1];
      expect(reference.copies.length).toBeGreaterThan(20);
      expect(reference.spilled).toBe(0);
      if (sphereRaster === 'on') expect(reference.rastered).toBeGreaterThan(400);
      const { regionSlots, regionLeast } = MergedCullerLimits;
      const { grown } = MergedCullerCounts;
      const itemClass = AutoItemClass.members;
      try {
        // drawn by class the same, with room and without
        if (byClass) {
          AutoItemClass.members = 1;
          MergedCullerCounts.classes = 0;
          const classed = await draw();
          expect(MergedCullerCounts.classes).toBeGreaterThan(0);
          expect(classed[classed.length - 1].copies).toEqual(reference.copies);
          expect(classed[classed.length - 1].pixels.join() === reference.pixels.join()).toBe(true);
        }
        MergedCullerLimits.regionSlots = 0;
        MergedCullerLimits.regionLeast = 1;
        const frames = await draw();
        expect(frames[0].spilled).toBeGreaterThan(0);
        for (const f of frames) expect(f.copies).toEqual(reference.copies);
        expect(MergedCullerCounts.grown).toBeGreaterThan(grown);
        const last = frames[frames.length - 1];
        expect(last.spilled).toBe(0);
        expect(frames[0].slots).toBeLessThan(reference.slots);
        expect(last.pixels.join() === reference.pixels.join()).toBe(true);
        expect(frames[0].pixels.join() === reference.pixels.join()).toBe(false);
      } finally {
        MergedCullerLimits.regionSlots = regionSlots;
        MergedCullerLimits.regionLeast = regionLeast;
        AutoItemClass.members = itemClass;
      }
      target.destroy();
      expect(graphics.takeErrors?.() ?? []).toEqual([]);
    },
  );

  // a merged object moved by its transient transform (`uObjectTransform`, a drag's frame) stays with the raster: the
  // culling and the raster move its spheres by it, drawn as the same move baked into its members
  it('draws a merged object moved by its transient transform by the raster, as the move baked', async () => {
    const plugin = await shared();
    const graphics = plugin.canvas3d!.graphics;
    if (!graphics.capabilities.atomicMinMax64) return;
    const move = Vec3.create(3, -2, -6);
    const offsets = [Vec3.create(0, 0, 0), Vec3.create(0, 4, -3)];
    const colors = [ColorNames.orange, ColorNames.green];
    const moved = createMergedRenderObject(
      offsets.map((o, i) => createMember(o, colors[i])),
      { gpuCulling: true },
    );
    ValueCell.update(moved.values.uObjectTransform, Mat4.fromTranslation(Mat4(), move));
    const baked = createMergedRenderObject(
      offsets.map((o, i) => createMember(Vec3.add(Vec3(), o, move), colors[i])),
      { gpuCulling: true },
    );

    const camera = new Camera();
    Viewport.set(camera.viewport, 0, 0, Size, Size);
    camera.setState(
      { ...camera.getFocus(Vec3.create(0, 2, -40), 50), position: Vec3.create(0, 6, 14), radiusMax: 120 },
      0,
    );
    camera.update();

    const target = graphics.createRenderTarget(Size, Size, 'depth-stencil');
    const render = async (object: typeof moved) => {
      const scene = Scene.create(graphics);
      scene.add(object);
      scene.commit();
      const renderer = Renderer.create(graphics, { sphereRaster: 'on', sphereRasterRadius: 2 });
      await graphics.resources.preparePipelines(
        renderer.collect({ name: 'opaque' }, scene, graphics.describeTarget(target)),
      );
      let resolved = 0;
      const item = scene.renderables[0].renderItem;
      const renderFullscreen = item.renderFullscreen!;
      item.renderFullscreen = (...args) => {
        const drawn = renderFullscreen(...args);
        if (drawn) resolved += 1;
        return drawn;
      };
      let pixels: number[] = [];
      for (let i = 0; i < 30; ++i) {
        resolved = 0;
        renderer.setViewport(0, 0, Size, Size);
        renderer.update(camera, scene, createFrame());
        renderer.prepareCull(scene);
        renderer.prepareSphereRaster(scene, camera);
        graphics.beginRenderPass(target);
        renderer.clear(true);
        renderer.renderOpaque(scene, camera);
        graphics.flush();
        pixels = Array.from(await graphics.readRenderTarget(target, 0, 0, Size, Size));
        await graphics.resources.pending.whenReady();
        if (resolved > 0 && i > 3) break;
      }
      item.renderFullscreen = renderFullscreen;
      renderer.dispose();
      scene.clear();
      return { pixels, resolved };
    };

    const expected = await render(baked);
    const drawn = await render(moved);
    expect(expected.resolved).toBeGreaterThan(0);
    expect(drawn.resolved).toBeGreaterThan(0);
    expect(new Set(expected.pixels).size).toBeGreaterThan(4);
    let differ = 0;
    for (let i = 0; i < expected.pixels.length; i += 4) {
      const d = Math.max(...[0, 1, 2].map((c) => Math.abs(expected.pixels[i + c] - drawn.pixels[i + c])));
      if (d > 8) differ += 1;
    }
    expect(differ).toBeLessThanOrEqual(Size * Size * 0.01);

    target.destroy();
    expect(graphics.takeErrors?.() ?? []).toEqual([]);
  });

  // copies of 1,000 spheres near, three of them the coarsest level's, 9,000 of them: more chunks in view than there is
  // room for (65,536 to start with), each drawn at the coarsest level where its own finds none, none left out
  it('draws copies without room for their chunks coarser till there is, none left out of a frame', async () => {
    const plugin = await shared();
    const graphics = plugin.canvas3d!.graphics;
    if (!graphics.capabilities.atomicMinMax64) return;
    const n = 1000;
    const centers = new Float32Array(n * 3);
    for (let i = 0; i < n * 3; ++i) centers[i] = (((i * 2654435761) >>> 0) / 4294967296 - 0.5) * 3;
    const side = 95;
    const transforms = new Float32Array(side * side * 16);
    for (let i = 0; i < side * side; ++i) {
      const t = Vec3.create(((i % side) - (side - 1) / 2) * 8, (Math.floor(i / side) - (side - 1) / 2) * 8, 0);
      Mat4.toArray(Mat4.fromTranslation(Mat4(), t), transforms, i * 16);
    }
    const props = { ...PD.getDefaultValues(Spheres.Params), cellSize: 16, batchSize: 64, sizeFactor: 0.6 };
    const transform = createTransform(transforms, side * side, Sphere3D.create(Vec3(), 5), 16, 64);
    const simple = BaseGeometry.createSimple(ColorNames.orange as never, 1, transform);
    const spheres = Spheres.create(centers, new Float32Array(n), n);
    const values = Spheres.Utils.createValues(spheres, simple.transform, simple.locationIterator, simple.theme, props);
    setLodLevelsByDistance(
      values,
      [
        { minDistance: 0, maxDistance: 2000, stride: 1, scaleBias: 1 },
        { minDistance: 2000, maxDistance: 1e7, stride: 400, scaleBias: 6 },
      ],
      1,
    );
    const scene = Scene.create(graphics);
    const state = Spheres.Utils.createRenderableState(props);
    scene.add(createMergedRenderObject([createRenderObject('spheres', values, state, -1)], { gpuCulling: true }));
    scene.commit();
    const size = side * 8;
    const camera = new Camera();
    Viewport.set(camera.viewport, 0, 0, size, size);
    const position = Vec3.create(0, 0, 1000);
    camera.setState({ ...camera.getFocus(Vec3(), 400), mode: 'orthographic', position, radiusMax: 2000 }, 0);
    camera.update();
    const target = graphics.createRenderTarget(size, size, 'depth-stencil');
    let chunkBytes = 0;
    const { compute } = graphics as GraphicsContext & { compute: ComputeContext };
    const { createBuffer } = compute;
    const spy = vi.spyOn(compute, 'createBuffer').mockImplementation((bytes, label) => {
      if (label === 'sphere raster chunks') chunkBytes = bytes;
      return createBuffer.call(compute, bytes, label);
    });
    onTestFinished(() => spy.mockRestore());
    const renderer = Renderer.create(graphics, { sphereRaster: 'only' });
    await graphics.resources.preparePipelines(
      renderer.collect({ name: 'opaque' }, scene, graphics.describeTarget(target)),
    );
    const { renderItem } = scene.renderables[0];
    const renderFullscreen = renderItem.renderFullscreen!;
    let resolved = false;
    renderItem.renderFullscreen = (...args) => {
      const drawn = renderFullscreen(...args);
      resolved ||= drawn;
      return drawn;
    };
    /** the copies with no pixel of theirs drawn, of each frame the raster drew, and the pixels drawn */
    const frames: { missing: number; lit: number; chunkBytes: number }[] = [];
    for (let i = 0; i < 40 && frames.length < 6; ++i) {
      resolved = false;
      renderer.setViewport(0, 0, size, size);
      renderer.update(camera, scene, createFrame());
      renderer.prepareCull(scene);
      renderer.prepareSphereRaster(scene, camera);
      graphics.beginRenderPass(target);
      renderer.clear(true);
      renderer.renderOpaque(scene, camera);
      graphics.flush();
      const pixels = await graphics.readRenderTarget(target, 0, 0, size, size);
      await graphics.resources.pending.whenReady();
      if (!resolved) continue;
      const unit = Vec3();
      let missing = 0;
      let lit = 0;
      const isLit = (x: number, y: number) => {
        const o = (y * size + x) * 4;
        return pixels[o] + pixels[o + 1] + pixels[o + 2] > 0;
      };
      for (let k = 0; k < side * side; ++k) {
        const c = Vec3.create(transforms[k * 16 + 12], transforms[k * 16 + 13], 0);
        const [x0, y0] = camera.project(Vec4(), Vec3.add(unit, c, Vec3.create(-3.5, -3.5, 0)));
        const [x1, y1] = camera.project(Vec4(), Vec3.add(unit, c, Vec3.create(3.5, 3.5, 0)));
        let own = 0;
        for (let y = Math.round(Math.min(y0, y1)); y < Math.round(Math.max(y0, y1)); ++y) {
          for (let x = Math.round(x0); x < Math.round(x1); ++x) if (isLit(x, y)) own += 1;
        }
        lit += own;
        if (own === 0) missing += 1;
      }
      frames.push({ missing, lit, chunkBytes });
    }
    renderItem.renderFullscreen = renderFullscreen;
    renderer.dispose();
    scene.clear();
    target.destroy();
    expect(frames.length).toBe(6);
    // short of room in the first, its copies' spheres fewer and larger, all there
    expect(frames[0].chunkBytes).toBeLessThan(side * side * 16 * 32);
    expect(frames.map((f) => f.missing)).toEqual(frames.map(() => 0));
    const last = frames[frames.length - 1];
    expect(last.chunkBytes).toBeGreaterThanOrEqual(side * side * 16 * 32);
    expect(frames[0].lit).not.toBe(last.lit);
    expect(graphics.takeErrors?.() ?? []).toEqual([]);
  });

  // the chunks of a merged object follow what its views use (`offerChunkCounts`): more than it starts with here, 47
  // chunks (3,000 spheres) an instance by 1,600 instances near, 75,200, where it starts with room for 65,536; drawn
  // coarser in a frame or so, then all as they are
  it('grows its chunks where a view needs more than it started with', async () => {
    const plugin = await shared();
    const graphics = plugin.canvas3d!.graphics;
    if (!graphics.capabilities.atomicMinMax64) return;
    const n = 3000;
    const centers = new Float32Array(n * 3);
    for (let i = 0; i < n * 3; ++i) centers[i] = (((i * 2654435761) >>> 0) / 4294967296 - 0.5) * 6;
    const spheres = Spheres.create(centers, new Float32Array(n), n);
    const count = 1600;
    const transforms = new Float32Array(count * 16);
    for (let i = 0; i < count; ++i) {
      const t = Vec3.create((i % 40) * 8 - 156, Math.floor(i / 40) * 8 - 156, 0);
      Mat4.toArray(Mat4.fromTranslation(Mat4(), t), transforms, i * 16);
    }
    const props = { ...PD.getDefaultValues(Spheres.Params), cellSize: 16, batchSize: 64, sizeFactor: 2 };
    const transform = createTransform(transforms, count, Sphere3D.create(Vec3(), 6), props.cellSize, props.batchSize);
    const simple = BaseGeometry.createSimple(ColorNames.orange as never, 1, transform);
    const values = Spheres.Utils.createValues(spheres, simple.transform, simple.locationIterator, simple.theme, props);
    setLodLevelsByDistance(
      values,
      [
        { minDistance: 0, maxDistance: 2000, stride: 1, scaleBias: 1 },
        { minDistance: 2000, maxDistance: 1e7, stride: 400, scaleBias: 6 },
      ],
      1,
    );
    const scene = Scene.create(graphics);
    scene.add(
      createMergedRenderObject(
        [createRenderObject('spheres', values, Spheres.Utils.createRenderableState(props), -1)],
        { gpuCulling: true },
      ),
    );
    scene.commit();
    const camera = new Camera();
    Viewport.set(camera.viewport, 0, 0, Size, Size);
    camera.setState({ ...camera.getFocus(Vec3(), 300), position: Vec3.create(0, 0, 400), radiusMax: 1000 }, 0);
    camera.update();
    const target = graphics.createRenderTarget(Size, Size, 'depth-stencil');
    const whole = camera.getSnapshot();
    const render = async (sphereRaster: RendererProps['sphereRaster'], stopped = false) => {
      const look = (snapshot: typeof whole) => {
        camera.setState(snapshot, 0);
        camera.update();
      };
      const draw = () => {
        renderer.setViewport(0, 0, Size, Size);
        renderer.update(camera, scene, createFrame());
        renderer.prepareCull(scene);
        renderer.prepareSphereRaster(scene, camera);
        graphics.beginRenderPass(target);
        renderer.clear(true);
        renderer.renderOpaque(scene, camera);
        graphics.flush();
      };
      const renderer = Renderer.create(graphics, { sphereRaster });
      await graphics.resources.preparePipelines(
        renderer.collect({ name: 'opaque' }, scene, graphics.describeTarget(target)),
      );
      const item = scene.renderables[0].renderItem;
      const renderFullscreen = item.renderFullscreen!;
      let resolved = 0;
      item.renderFullscreen = (...args) => {
        const drawn = renderFullscreen(...args);
        if (drawn) resolved += 1;
        return drawn;
      };
      const images: number[][] = [];
      if (stopped) {
        // a few instances near until drawn by the raster, then moved out to all and stopped there, the counts of the
        // frame before still being read back
        const near = { ...whole, position: Vec3.create(0, 0, 40) };
        look(near);
        for (let i = 0; i < 40 && (resolved === 0 || i < 5); ++i) {
          resolved = 0;
          draw();
          await graphics.resources.pending.whenReady();
        }
        look({ ...near, position: Vec3.create(0, 0, 42) });
        draw();
        look(whole);
        draw();
        await graphics.resources.pending.whenReady();
      }
      for (let i = 0; i < 40; ++i) {
        resolved = 0;
        draw();
        images.push(Array.from(await graphics.readRenderTarget(target, 0, 0, Size, Size)));
        await graphics.resources.pending.whenReady();
        if (sphereRaster === 'off' ? i > 3 : resolved > 0 && i > 8) break;
      }
      if (sphereRaster !== 'off') expect(resolved).toBe(1);
      item.renderFullscreen = renderFullscreen;
      renderer.dispose();
      return images[images.length - 1];
    };
    const impostors = await render('off');
    expect(new Set(impostors).size).toBeGreaterThan(4);
    for (const raster of [await render('on'), await render('on', true)]) {
      let differ = 0;
      for (let i = 0; i < impostors.length; i += 4) {
        const d = Math.max(
          Math.abs(impostors[i] - raster[i]),
          Math.abs(impostors[i + 1] - raster[i + 1]),
          Math.abs(impostors[i + 2] - raster[i + 2]),
        );
        if (d > 8) differ += 1;
      }
      expect(differ).toBeLessThanOrEqual(Size * Size * 0.02);
    }
    scene.clear();
    target.destroy();
    expect(graphics.takeErrors?.() ?? []).toEqual([]);
  });

  // objects culled on the GPU for the raster only (`Renderable.rasterSpheres`) are culled there where the raster takes
  // them: never with it off, all with it on, the largest visible ones with `auto` (`sphereRasterObjects`); the others
  // drawn by the CPU culling's lists, the same image
  it('culls objects on the GPU for the raster only where the raster takes them', async () => {
    const plugin = await shared();
    const graphics = plugin.canvas3d!.graphics;
    if (!graphics.capabilities.atomicMinMax64) return;
    const scene = Scene.create(graphics);
    // by size: three members, two, one; and one culled on the GPU by its instances
    const objects = [
      [Vec3.create(0, 0, 0), Vec3.create(0, 2, -2), Vec3.create(0, -2, -2)],
      [Vec3.create(0, 4, -3), Vec3.create(0, 6, -5)],
      [Vec3.create(0, -4, -3)],
      [Vec3.create(0, -6, -5)],
    ].map((offsets, i) =>
      createMergedRenderObject(
        offsets.map((o) => createMember(o, ColorNames.orange)),
        { gpuCulling: true, rasterOnly: i < 3 },
      ),
    );
    for (const o of objects) scene.add(o);
    scene.commit();
    const renderables = objects.map((o) => scene.get(o)!);
    expect(renderables.map((r) => r.rasterSpheres! > 0)).toEqual([true, true, true, false]);
    expect(renderables[3].rasterSpheres).toBeUndefined();
    // as objects of many spheres, in the same order: `auto` culls those of fewer than the threshold on the CPU
    const counts = [3, 2, 1].map((k) => k * AutoGpuCullingMinRasterSpheres);
    const setSpheres = (spheres: number[]) =>
      spheres.forEach((n, i) =>
        Object.defineProperty(renderables[i], 'rasterSpheres', { value: n, configurable: true }),
      );
    setSpheres(counts);
    // the objects the renderer culls on the GPU, of the last frame
    let called = renderables.map(() => false);
    renderables.forEach((r, i) => {
      const prepareCull = r.prepareCull!;
      r.prepareCull = (...args) => {
        called[i] = true;
        return prepareCull(...args);
      };
    });

    const camera = new Camera();
    Viewport.set(camera.viewport, 0, 0, Size, Size);
    camera.setState(
      { ...camera.getFocus(Vec3.create(0, 2, -40), 50), position: Vec3.create(0, 6, 14), radiusMax: 120 },
      0,
    );
    camera.update();
    const target = graphics.createRenderTarget(Size, Size, 'depth-stencil');
    const render = async (props: Partial<RendererProps>) => {
      const renderer = Renderer.create(graphics, { sphereRasterRadius: 2, ...props });
      await graphics.resources.preparePipelines(
        renderer.collect({ name: 'opaque' }, scene, graphics.describeTarget(target)),
      );
      let pixels: number[] = [];
      let culled: boolean[] = [];
      for (let i = 0; i < 30; ++i) {
        renderer.setViewport(0, 0, Size, Size);
        renderer.update(camera, scene, createFrame());
        called = renderables.map(() => false);
        renderer.prepareCull(scene);
        culled = called;
        renderer.prepareSphereRaster(scene, camera);
        graphics.beginRenderPass(target);
        renderer.clear(true);
        renderer.renderOpaque(scene, camera);
        graphics.flush();
        pixels = Array.from(await graphics.readRenderTarget(target, 0, 0, Size, Size));
        await graphics.resources.pending.whenReady();
        if (i > 6) break;
      }
      renderer.dispose();
      return { pixels, culled };
    };

    const off = await render({ sphereRaster: 'off' });
    expect(new Set(off.pixels).size).toBeGreaterThan(4);
    expect(off.culled).toEqual([false, false, false, true]);
    const on = await render({ sphereRaster: 'on' });
    expect(on.culled).toEqual([true, true, true, true]);
    const auto = await render({ sphereRaster: 'auto', sphereRasterObjects: 2 });
    expect(auto.culled).toEqual([true, true, false, true]);
    // a hidden object takes no place: the next largest does
    renderables[0].state.visible = false;
    const hidden = await render({ sphereRaster: 'auto', sphereRasterObjects: 2 });
    expect(hidden.culled).toEqual([false, true, true, true]);
    renderables[0].state.visible = true;
    const none = await render({ sphereRaster: 'auto', sphereRasterObjects: 0 });
    expect(none.culled).toEqual([false, false, false, true]);
    // the smallest under the threshold (merged spheres are culled for the raster at any count): `on` takes it, `auto`
    // not even within its budget
    setSpheres([counts[0], counts[1], AutoGpuCullingMinRasterSpheres - 1]);
    expect((await render({ sphereRaster: 'auto', sphereRasterObjects: 8 })).culled).toEqual([true, true, false, true]);
    expect((await render({ sphereRaster: 'on' })).culled).toEqual([true, true, true, true]);
    setSpheres(counts);

    // the same image, but where the raster's and the fragment stage's arithmetic decide an edge differently
    for (const { pixels } of [on, auto]) {
      let differ = 0;
      for (let i = 0; i < off.pixels.length; i += 4) {
        const d = Math.max(
          Math.abs(off.pixels[i] - pixels[i]),
          Math.abs(off.pixels[i + 1] - pixels[i + 1]),
          Math.abs(off.pixels[i + 2] - pixels[i + 2]),
        );
        if (d > 8) differ += 1;
      }
      expect(differ).toBeLessThanOrEqual(Size * Size * 0.02);
    }
    scene.clear();
    target.destroy();
    expect(graphics.takeErrors?.() ?? []).toEqual([]);
  });

  // instances of one sphere take rows of their own, a thread each (`appendChunks`, `uSingles`), beside the chunks of
  // the members with more
  it('draws instances of one sphere as the impostors, beside instances of several', async () => {
    const plugin = await shared();
    const graphics = plugin.canvas3d!.graphics;
    if (!graphics.capabilities.atomicMinMax64) return;
    const scene = Scene.create(graphics);
    scene.add(
      createMergedRenderObject(
        [
          createMember(Vec3.create(0, 0, 0), ColorNames.orange, 5),
          createMember(Vec3.create(0, 4, -3), ColorNames.green, 1),
          createMember(Vec3.create(0, -4, -3), ColorNames.blue, 5),
        ],
        { gpuCulling: true },
      ),
    );
    scene.commit();
    const camera = new Camera();
    Viewport.set(camera.viewport, 0, 0, Size, Size);
    camera.setState(
      // back from all instances, each within the raster's limit (none left to the impostors)
      { ...camera.getFocus(Vec3.create(0, 0, -40), 50), position: Vec3.create(0, 20, 45), radiusMax: 200 },
      0,
    );
    camera.update();
    const target = graphics.createRenderTarget(Size, Size, 'depth-stencil');
    const render = async (props: Partial<RendererProps>) => {
      const renderer = Renderer.create(graphics, props);
      await graphics.resources.preparePipelines(
        renderer.collect({ name: 'opaque' }, scene, graphics.describeTarget(target)),
      );
      const item = scene.renderables[0].renderItem;
      const renderFullscreen = item.renderFullscreen!;
      let resolved = 0;
      item.renderFullscreen = (...args) => {
        const drawn = renderFullscreen(...args);
        if (drawn) resolved += 1;
        return drawn;
      };
      let pixels: number[] = [];
      // the kernels and the resolve compile in the background
      for (let i = 0; i < 40; ++i) {
        resolved = 0;
        renderer.setViewport(0, 0, Size, Size);
        renderer.update(camera, scene, createFrame());
        renderer.prepareCull(scene);
        renderer.prepareSphereRaster(scene, camera);
        graphics.beginRenderPass(target);
        renderer.clear(true);
        renderer.renderOpaque(scene, camera);
        graphics.flush();
        pixels = Array.from(await graphics.readRenderTarget(target, 0, 0, Size, Size));
        await graphics.resources.pending.whenReady();
        if (i > 3 && (props.sphereRaster === 'off' || resolved > 0)) break;
      }
      if (props.sphereRaster !== 'off') expect(resolved).toBe(1);
      item.renderFullscreen = renderFullscreen;
      renderer.dispose();
      return pixels;
    };
    const impostors = await render({ sphereRaster: 'off' });
    expect(new Set(impostors).size).toBeGreaterThan(4);
    const raster = await render({ sphereRaster: 'auto', sphereRasterRadius: 64 });
    let differ = 0;
    for (let i = 0; i < impostors.length; i += 4) {
      const d = Math.max(
        Math.abs(impostors[i] - raster[i]),
        Math.abs(impostors[i + 1] - raster[i + 1]),
        Math.abs(impostors[i + 2] - raster[i + 2]),
      );
      if (d > 8) differ += 1;
    }
    expect(differ).toBeLessThanOrEqual(Size * Size * 0.02);
    scene.clear();
    target.destroy();
    expect(graphics.takeErrors?.() ?? []).toEqual([]);
  });

  /**
   * What the raster is given (`MergedRasterInput`) of the objects a page store draws of `targets`, 4,000 copies on a
   * grid of 8 Å dealt over them in turn, the first two frames of it, with `props`; and the pixels covered
   * after `frames`. `least`: the raster's chunks held to the least of its instances
   */
  const PagedCopies = 4000;
  async function getPagedInputs(
    targets: readonly ParticleSites[],
    props: Partial<ParticleTargetRepresentationProps>,
    { least = false, frames = 2 } = {},
  ) {
    const plugin = await shared();
    const graphics = plugin.canvas3d!.graphics;
    if (!graphics.capabilities.atomicMinMax64) return;
    const count = PagedCopies;
    const list = {
      label: 'grid',
      count,
      targets: Int32Array.from({ length: count }, (_, i) => 1 + (i % targets.length)),
      targetInfo: new Map(targets.map((_, t) => [t + 1, { name: `${t + 1}` }])),
      targetMapping: new Map(targets.map((sites, t) => [t + 1, { kind: 'sites', sites }])),
      coordinates: Float32Array.from({ length: count * 3 }, (_, k) => {
        const i = Math.floor(k / 3);
        return [(i % 63) * 8 - 248, Math.floor(i / 63) * 8 - 252, 0][k % 3];
      }),
      customProperties: new CustomProperties(),
      _propertyData: Object.create(null),
    } as unknown as ParticleList;
    const slots = ParticleSlots.create(list, count, [{ start: 0, list }]);
    const paged = createTargetPagedObject(0, graphics);
    const values = { ...PD.getDefaultValues(ParticleTargetRepresentationParams), ...props };
    await paged.update({ runtime: SyncRuntimeContext, graphics }, slots, Theme.createEmpty(), values);
    const scene = Scene.create(graphics);
    for (const o of paged.renderObjects) scene.add(o);
    scene.commit();
    const camera = new Camera();
    Viewport.set(camera.viewport, 0, 0, Size, Size);
    camera.setState({ ...camera.getFocus(Vec3(), 300), position: Vec3.create(0, 0, 600), radiusMax: 1000 }, 0);
    camera.update();
    const target = graphics.createRenderTarget(Size, Size, 'depth-stencil');
    const renderer = Renderer.create(graphics, { sphereRaster: 'only' });
    await graphics.resources.preparePipelines(
      renderer.collect({ name: 'opaque' }, scene, graphics.describeTarget(target)),
    );
    // the object of spheres, the others' (tubes) not the raster's
    const renderable = scene.renderables.find((r) => 'dSphereResolve' in r.values)!;
    const getRasterInput = renderable.getRasterInput!;
    const inputs: { slots: number; least: number; levels: number; levelCount: number }[] = [];
    renderable.getRasterInput = (...args) => {
      const input = getRasterInput(...args);
      if (input) {
        const { levels, levelCount } = input;
        inputs.push({ slots: input.instanceCount, least: input.leastChunks, levels, levelCount });
      }
      return input && least ? { ...input, chunkCapacity: input.leastChunks } : input;
    };
    for (let i = 0; i < 40 && inputs.length < frames; ++i) {
      renderer.setViewport(0, 0, Size, Size);
      renderer.update(camera, scene, createFrame());
      renderer.prepareCull(scene);
      renderer.prepareSphereRaster(scene, camera);
      graphics.beginRenderPass(target);
      renderer.clear(true);
      renderer.renderOpaque(scene, camera);
      graphics.flush();
      await graphics.resources.pending.whenReady();
    }
    const pixels = new Uint32Array(Uint8Array.from(await graphics.readRenderTarget(target, 0, 0, Size, Size)).buffer);
    const covered = pixels.reduce((n, p) => n + (p === pixels[0] ? 0 : 1), 0);
    renderer.dispose();
    scene.clear();
    target.destroy();
    paged.destroy();
    expect(graphics.takeErrors?.() ?? []).toEqual([]);
    return { inputs, covered };
  }

  /** `n` sites in a box of 6 Å */
  const createSites = (n: number): ParticleSites => ({
    count: n,
    positions: Float32Array.from({ length: n * 3 }, (_, i) => (((i * 2654435761) >>> 0) / 4294967296 - 0.5) * 6),
    radii: new Float32Array(n).fill(0.4),
  });

  // a page store's: no level to draw a copy of 3,000 spheres coarser at, so all its 47 chunks are its least
  it('keeps room for every copy the regions of a page store hold, its spheres without levels', async () => {
    const drawn = await getPagedInputs([createSites(3000)], { lodPixelSize: 0 });
    if (!drawn) return;
    const { inputs } = drawn;
    // every copy's from the first frame, its regions with fewer slots laid out again for them
    expect(inputs[0].slots).toBeLessThan(PagedCopies);
    expect(inputs.map((i) => i.least)).toEqual(inputs.map(() => PagedCopies * 47));
  });

  it('draws every copy in the first frame, before the regions of a page store have grown', async () => {
    const first = await getPagedInputs([createSites(3000)], {}, { frames: 1 });
    const grown = await getPagedInputs([createSites(3000)], {}, { frames: 6 });
    if (!first || !grown) return;
    expect(first.inputs[0].slots).toBeLessThan(PagedCopies);
    expect(grown.covered).toBeGreaterThan(5000);
    expect(first.covered).toBe(grown.covered);
  });

  /** a cartoon: the spheres of a target without a trace and the tube of one with, its levels one more */
  function getPagedCartoon(
    props: Partial<ParticleTargetRepresentationProps>,
    options?: { least: boolean; frames: number },
  ) {
    const n = 40;
    const trace: ParticleSiteTrace = {
      count: n,
      positions: Float32Array.from({ length: n * 3 }, (_, k) => [(Math.floor(k / 3) - n / 2) * 0.15, 0, 0][k % 3]),
      directions: Float32Array.from({ length: n * 3 }, (_, k) => [0, 1, 0][k % 3]),
      kinds: new Uint8Array(n),
      caps: Uint8Array.from({ length: n }, (_, i) => (i === 0 ? 1 : i === n - 1 ? 2 : 0)),
      before: Uint8Array.from({ length: n }, (_, i) => Math.min(2, i)),
      after: Uint8Array.from({ length: n }, (_, i) => Math.min(2, n - 1 - i)),
    };
    const { structure } = PD.getDefaultValues(ParticleTargetRepresentationParams);
    const targets = [createSites(3000), { ...createSites(n), trace }];
    return getPagedInputs(targets, { structure: { ...structure, type: 'cartoon' }, ...props }, options);
  }

  it("keeps room by the coarsest of its own levels, a page store's tubes of more, and for its own copies alone", async () => {
    const drawn = await getPagedCartoon({});
    if (!drawn) return;
    const { inputs } = drawn;
    // the store's levels are the tubes', more than the spheres'
    expect(inputs[1].levels).toBeGreaterThan(inputs[1].levelCount);
    // half the copies, each at its coarsest: one chunk, not the 47 of its finest
    expect(inputs[1].least).toBe(PagedCopies / 2);
  });

  it('draws every copy at the coarsest of its own levels where there is room for the least alone', async () => {
    // levels finer than the view shows: each copy wants more than one chunk
    const fine = { lodPixelSize: 0.01 };
    const whole = await getPagedCartoon(fine, { least: false, frames: 8 });
    const least = await getPagedCartoon(fine, { least: true, frames: 8 });
    if (!whole || !least) return;
    // the coarsest's few spheres larger, its cover no less
    expect(whole.covered).toBeGreaterThan(1000);
    expect(least.covered).toBeGreaterThan(whole.covered);
  });
});

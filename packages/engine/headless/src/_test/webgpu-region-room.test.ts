/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author Alexander Rose <alexander.rose@weirdbyte.de>
 */

import { Mat4, Vec3 } from '@molstar/core/math/linear-algebra';
import { Sphere3D } from '@molstar/core/math/geometry/primitives/sphere3d';
import { Color } from '@molstar/core/util/color';
import { ParamDefinition as PD } from '@molstar/core/util/param-definition';
import { ValueCell } from '@molstar/core/util/value-cell';
import { DefaultPluginSpec } from '@molstar/engine/default-spec';
import { Camera } from '@molstar/graphics/canvas3d/camera';
import { Viewport } from '@molstar/graphics/canvas3d/camera/util';
import { Mesh } from '@molstar/graphics/geo/geometry/mesh/mesh';
import { createTransform } from '@molstar/graphics/geo/geometry/transform-data';
import { createMergedRenderObject, createRenderObject } from '@molstar/graphics/gl/render-object';
import { createFrame, type LodLevelsValue } from '@molstar/graphics/gl/renderable';
import type { ComputeContext, StorageBuffer } from '@molstar/graphics/gl/compute';
import type { GraphicsContext } from '@molstar/graphics/gl/context';
import { CulledRegionAnyLevel } from '@molstar/graphics/gl/culled-data';
import { MergedCullerCounts, MergedCullerLimits } from '@molstar/graphics/gl/renderable/merged-culler';
import { Renderer } from '@molstar/graphics/gl/renderer';
import { Scene } from '@molstar/graphics/gl/scene';
import { afterAll, describe, expect, it, onTestFinished, vi } from 'vitest';
import { WebGPU } from './webgpu-module.js';
import { createWebGPUPlugin } from './webgpu-plugin.js';

const Size = 128;
/** copies along a side of a member's grid */
const N = 8;

const createPlugin = async () => {
  const plugin = await createWebGPUPlugin(DefaultPluginSpec(), { width: Size, height: Size });
  await plugin.init();
  return plugin;
};
let plugin: ReturnType<typeof createPlugin> | undefined;
afterAll(async () => (await plugin)?.dispose());

type FadeBy = 'instance' | 'fragment';
/** a level: where it starts, by its distance beyond the first copies' centers, and its indices */
type Level = readonly [start: number, count: number];
const NearThenFar = (near: number, far: number): Level[] => [
  [-Infinity, near],
  [1000, far],
];
/** each starts within the extent of the first copies */
const Within = (...starts: number[]) => [-Infinity, ...starts].map((start): Level => [start, 24]);

/** octahedra of `levels`, each `depth` behind the one before; by fragment a copy is in each level its extent reaches (`hasLevelBandByPart`) */
function createMember(x0: number, ranges: readonly Level[], fadeBy: FadeBy, depth = 0) {
  const r = 0.4;
  const normals = new Float32Array([1, 0, 0, -1, 0, 0, 0, 1, 0, 0, -1, 0, 0, 0, 1, 0, 0, -1]);
  const indices = new Uint32Array([0, 2, 4, 2, 1, 4, 1, 3, 4, 3, 0, 4, 2, 0, 5, 1, 2, 5, 3, 1, 5, 0, 3, 5]);
  const mesh = Mesh.create(
    normals.map((x) => x * r),
    indices,
    normals,
    new Uint32Array(6),
    6,
    8,
  );
  const sphere = Sphere3D.create(Vec3(), r);
  mesh.setBoundingSphere(sphere);
  const levels = ranges.map(([start, count], i): LodLevelsValue[0] => [
    Math.max(0, start),
    ranges[i + 1]?.[0] ?? Infinity,
    count,
    1,
    1,
    0,
  ]);
  const options = { ranges: true, ...(fadeBy === 'fragment' ? { fade: 0.001, fadeBy } : { fade: 0 }) };
  ValueCell.update(mesh.lodLevels, Object.assign(levels, options) as LodLevelsValue);
  const count = (N * N) / 2;
  const matrices = new Float32Array(count * 16);
  for (let i = 0; i < count; ++i) {
    const at = Vec3.create(x0 + Math.floor(i / N) + 0.5, (i % N) - N / 2 + 0.5, -depth * i);
    Mat4.toArray(Mat4.fromTranslation(Mat4(), at), matrices, 16 * i);
  }
  const props = PD.getDefaultValues(Mesh.Params);
  const transform = createTransform(matrices, count, sphere, props.cellSize, props.batchSize);
  const values = Mesh.Utils.createValuesSimple(mesh, props, Color(0xff8800), 1, transform);
  return createRenderObject('mesh', values, Mesh.Utils.createRenderableState(props), -1);
}

/** a merged object's regions smaller than its instances (`MergedCullerLimits.regionSlots`) where `packed` */
async function createView(levels: readonly Level[], fadeBy: FadeBy, packed: boolean, depth = 0) {
  const { graphics } = (await (plugin ??= createPlugin())).canvas3d!;
  const { regionSlots, regionLeast } = MergedCullerLimits;
  if (packed) Object.assign(MergedCullerLimits, { regionSlots: 0, regionLeast: 1 });
  onTestFinished(() => {
    Object.assign(MergedCullerLimits, { regionSlots, regionLeast });
  });
  const createCamera = (x: number) => {
    const camera = new Camera();
    Viewport.set(camera.viewport, 0, 0, Size, Size);
    camera.setState(camera.getFocus(Vec3.create(x, 0, 0), 6), 0);
    camera.update();
    return camera;
  };
  // the culler's records and regions, made again as they grow
  const { compute } = graphics as GraphicsContext & { compute: ComputeContext };
  const { createBuffer } = compute;
  const buffers: { [label: string]: StorageBuffer } = {};
  const spy = vi.spyOn(compute, 'createBuffer').mockImplementation((bytes, label) => {
    const buffer = createBuffer.call(compute, bytes, label);
    if (label) buffers[label] = buffer;
    return buffer;
  });
  // (also where the test failed: the next one's calls it else)
  onTestFinished(() => spy.mockRestore());
  const target = graphics.createRenderTarget(Size, Size, 'depth-stencil');
  const scene = Scene.create(graphics);
  const { position, target: center } = createCamera(0);
  const distance = Vec3.distance(position, center);
  const ranges = levels.map(([start, count]): Level => [distance + start, count]);
  const members = [createMember(-N / 2, ranges, fadeBy, depth), createMember(0, ranges, fadeBy, depth)];
  scene.add(createMergedRenderObject(members, { gpuCulling: true }));
  scene.commit();
  // each copy at the level of its distance, not scattered about it
  const renderer = Renderer.create(graphics, { levelSpread: 0 });
  await graphics.resources.preparePipelines(
    renderer.collect({ name: 'opaque' }, scene, graphics.describeTarget(target)),
  );
  await graphics.resources.pending.whenReady();
  /** a frame of `camera`; `isOther`: another view of the frame before (illumination's thickness, a ray's pick) */
  const draw = (camera: Camera, isOther: boolean) => {
    renderer.setViewport(0, 0, Size, Size);
    renderer.update(camera, scene, createFrame());
    if (isOther) renderer.prepareCullView(scene);
    else renderer.prepareCull(scene);
    graphics.beginRenderPass(target);
    renderer.clear(true);
    renderer.renderOpaque(scene, camera);
    graphics.flush();
  };
  /**
   * a frame of the first camera, the others' its other views, its work settled: how much that was, and the pixels the
   * last one covers
   */
  const frame = async (cameras: readonly Camera[]) => {
    const { pending } = graphics.resources;
    const before = pending.trackedCount;
    for (let i = 0; i < cameras.length; ++i) draw(cameras[i], i > 0);
    // the reads back, the culls' and this one's, tracked a turn later
    const p = await graphics.readRenderTarget(target, 0, 0, Size, Size);
    let covered = 0;
    for (let i = 0; i < p.length; i += 4) {
      if (p[i] !== p[0] || p[i + 1] !== p[1] || p[i + 2] !== p[2]) covered += 1;
    }
    await pending.whenReady();
    return { tracked: pending.trackedCount - before, covered };
  };
  /** by level the copies its regions hold, those without room at theirs (`CulledRegionAnyLevel`) apart */
  const readRegions = async () => {
    const records = new Uint32Array(await buffers['culled draw arguments'].readAsync());
    const indices = new Uint32Array(await buffers['culled instance indices'].readAsync());
    const spilled = new Set<number>();
    const drawn = levels.map((_, level) => {
      const copies = new Set<number>();
      for (let m = 0; m < members.length; ++m) {
        const o = (level * members.length + m) * 5;
        for (const i of indices.subarray(records[o + 4], records[o + 4] + records[o + 1])) {
          (i >= CulledRegionAnyLevel ? spilled : copies).add(i % CulledRegionAnyLevel);
        }
      }
      return copies;
    });
    return { drawn, spilled };
  };
  const dispose = () => {
    spy.mockRestore();
    scene.clear();
    renderer.dispose();
    target.destroy();
    expect(graphics.takeErrors?.() ?? []).toEqual([]);
  };
  return { createCamera, frame, readRegions, dispose };
}

describe.skipIf(!WebGPU.module)('regions smaller than their instances', () => {
  it.each([
    ['of a coarsest level of triangles, by instance', NearThenFar(24, 24), 'instance'],
    ['of levels all over a copy, by fragment', Within(-0.2, 0, 0.2), 'fragment'],
    // a finer level's surfaces, their coarser ones another object's
    ['of a coarsest level of none, by instance', NearThenFar(24, 0), 'instance'],
    ['of a coarsest level of none, by fragment', NearThenFar(24, 0), 'fragment'],
  ] as const)('leave no copy out of any frame, %s', async (_, levels, fadeBy) => {
    const covered: number[][] = [];
    for (const packed of [false, true]) {
      const view = await createView(levels, fadeBy, packed);
      const camera = view.createCamera(0);
      const grown = MergedCullerCounts.grown;
      const frames: number[] = [];
      for (let i = 0; i < 6; ++i) frames.push((await view.frame([camera])).covered);
      covered.push(frames);
      expect(MergedCullerCounts.grown > grown).toBe(packed && levels[levels.length - 1][1] > 0);
      view.dispose();
    }
    expect(covered[0][0]).toBeGreaterThan(1000);
    expect(new Set(covered[0]).size).toBe(1);
    expect(covered[1]).toEqual(covered[0]);
  });

  it('leave a copy without room at one level whole to the coarsest, not in part to those between', async () => {
    // the first copies at the first level alone: they fill it, and those behind them reach the second one too
    const regions = [];
    for (const packed of [false, true]) {
      const view = await createView(Within(0.47, 1), 'fragment', packed, 0.05);
      await view.frame([view.createCamera(0)]);
      regions.push(await view.readRegions());
      view.dispose();
    }
    const [roomy, { drawn, spilled }] = regions;
    expect(roomy.spilled.size).toBe(0);
    let between = 0;
    for (const copy of spilled) {
      const reached = [0, 1, 2].filter((level) => roomy.drawn[level].has(copy));
      const full = reached.findIndex((level) => !drawn[level].has(copy));
      expect(full).toBeGreaterThanOrEqual(0);
      const after = reached.slice(full + 1);
      if (after.length > 0) between += 1;
      for (const level of after) expect(drawn[level].has(copy)).toBe(false);
    }
    expect(between).toBeGreaterThan(5);
  });

  it('draw no copy at the coarsest level from one of no triangles (surfaces near another object draws)', async () => {
    const view = await createView(NearThenFar(0, 24), 'instance', true);
    const camera = view.createCamera(0);
    for (let i = 0; i < 4; ++i) expect((await view.frame([camera])).covered).toBe(0);
    view.dispose();
  });

  // read back after every cull, but a frame asked for (work tracked) only where they grew: a still view is not drawn on
  it('ask for a frame where they grew alone, of a still view and of two a frame', async () => {
    const view = await createView(NearThenFar(24, 24), 'instance', true);
    const both = [view.createCamera(0), view.createCamera(0.1)];
    const grown: number[] = [];
    for (const cameras of [both.slice(0, 1), both]) {
      for (let i = 0; i < 6; ++i) {
        const before = MergedCullerCounts.grown;
        const { tracked } = await view.frame(cameras);
        grown.push(MergedCullerCounts.grown - before);
        expect(tracked).toBe(grown[grown.length - 1]);
      }
      expect(grown.slice(-3)).toEqual([0, 0, 0]);
    }
    expect(grown[0]).toBe(1);
    view.dispose();
  });

  it("grow by each of two views a frame, the frame's own and another", async () => {
    for (const x of [
      [0, 1000],
      [1000, 0],
    ]) {
      const view = await createView(NearThenFar(24, 24), 'instance', true);
      const { grown } = MergedCullerCounts;
      // one of them sees nothing
      const cameras = x.map(view.createCamera);
      for (let i = 0; i < 3; ++i) await view.frame(cameras);
      expect(MergedCullerCounts.grown).toBeGreaterThan(grown);
      view.dispose();
    }
  });
});

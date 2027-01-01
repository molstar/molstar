/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author Alexander Rose <alexander.rose@weirdbyte.de>
 */

import { afterEach, describe, expect, it, onTestFinished } from 'vitest';
import { Interval } from '@molstar/core/data/int/interval';
import { InstanceTransforms } from '@molstar/core/math/geometry/instance-transforms';
import { Sphere3D } from '@molstar/core/math/geometry/primitives/sphere3d';
import { Mat4, Quat, Vec3 } from '@molstar/core/math/linear-algebra';
import { ColorNames } from '@molstar/core/util/color/names';
import { MarkerAction } from '@molstar/core/util/marker-action';
import { ParamDefinition as PD } from '@molstar/core/util/param-definition';
import { DefaultPluginSpec } from '@molstar/engine/default-spec';
import { Camera } from '@molstar/graphics/canvas3d/camera';
import { Viewport } from '@molstar/graphics/canvas3d/camera/util';
import { BaseGeometry } from '@molstar/graphics/geo/geometry/base';
import { addSphere } from '@molstar/graphics/geo/geometry/mesh/builder/sphere';
import { Mesh } from '@molstar/graphics/geo/geometry/mesh/mesh';
import { MeshBuilder } from '@molstar/graphics/geo/geometry/mesh/mesh-builder';
import { Spheres } from '@molstar/graphics/geo/geometry/spheres/spheres';
import { createPosesTransform, type TransformData } from '@molstar/graphics/geo/geometry/transform-data';
import type { ComputeContext, ComputeKernel, StorageBuffer } from '@molstar/graphics/gl/compute';
import { createCulledPoseExpander } from '@molstar/graphics/gl/compute/culled-poses';
import {
  createPoseHolder,
  getPoseSetStats,
  type PoseHolder,
  PoseSetLimits,
} from '@molstar/graphics/gl/compute/pose-sets';
import { getDispatchSize } from '@molstar/graphics/gl/compute/prefix-sum';
import { createU32RunWriter } from '@molstar/graphics/gl/compute/u32-runs';
import {
  CulledData,
  type CulledPoseSlots,
  CulledSegmentVec4s,
  CulledSlotsFlag,
} from '@molstar/graphics/gl/culled-data';
import { createMergedRenderObject, createRenderObject } from '@molstar/graphics/gl/render-object';
import { createFrame } from '@molstar/graphics/gl/renderable';
import { MergedCullerLimits } from '@molstar/graphics/gl/renderable/merged-culler';
import { Renderer } from '@molstar/graphics/gl/renderer';
import { Scene } from '@molstar/graphics/gl/scene';
import type { WebGPUContext } from '@molstar/graphics/gl/webgpu/context';
import { Visual } from '@molstar/graphics/repr/visual';
import type { Theme } from '@molstar/graphics/theme/theme';
import { WebGPU } from './webgpu-module.js';
import { watchPoseSets } from './pose-set-stats.js';
import { watchRasterPixels } from './raster-pixels.js';
import { createWebGPUPlugin } from './webgpu-plugin.js';
import { stepClock } from './step-clock.js';

const Size = 64;

/** rows of workgroups: the kernels linearize the id */
const dispatchItems = (kernel: ComputeKernel, count: number) => {
  const { x, y } = getDispatchSize(Math.ceil(count / 64), 3);
  kernel.dispatch(x, y);
};

/** a repeatable sequence of integers below `n` */
function createRandom(seed: number) {
  let state = seed;
  return (n: number) => {
    state = (Math.imul(state, 1664525) + 1013904223) >>> 0;
    return Math.floor((state / 2 ** 32) * n);
  };
}

const Limits = { ...PoseSetLimits };
const { sharePoses, sceneCellInstances } = MergedCullerLimits;
afterEach(() => {
  Object.assign(PoseSetLimits, Limits);
  Object.assign(MergedCullerLimits, { sharePoses, sceneCellInstances });
});
/** its color a part's of a merged object, read through the part's row (objects draw a uniform one, all parts the same) */
const ofPart = ({ color, size }: Theme): Theme => ({
  color: { ...color, granularity: 'object' } as Theme['color'],
  size,
});

/** `change` run, then the sets half free made smaller, however small */
async function trimAfter(change: () => unknown) {
  Object.assign(PoseSetLimits, { trimBytes: 1, trimIdleMs: 0 });
  await change();
  // its timer's turn, set before this one
  await new Promise((resolve) => setTimeout(resolve, 0));
}

/** a list of `count` particles and parts of it: ranges and picks, one of them twice, one with a matrix */
function createParts(count: number, seed: number) {
  const random = createRandom(seed);
  const positions = Float32Array.from({ length: count * 3 }, () => random(1000) / 10);
  const rotations = new Float32Array(count * 4);
  const q = Quat();
  for (let e = 0; e < count; ++e) {
    Quat.toArray(Quat.setAxisAngle(q, Vec3.create(0, 0, 1), random(628) / 100), rotations, e * 4);
  }
  const center = Vec3.create(0.5, -1, 2);
  const matrix = Mat4.fromTranslation(Mat4(), Vec3.create(3, -2, 1));
  const picks = Array.from({ length: 37 }, (_, i) => (i * 37) % count);
  const lists = [
    InstanceTransforms.ofPoses({ positions, rotations, count: 90, first: 0, center }),
    InstanceTransforms.ofPoses({ positions, rotations, count: 5, first: 90, center }),
    InstanceTransforms.ofPoses({ positions, rotations, count: 41, first: 95, center }),
    InstanceTransforms.ofPoses({ positions, rotations, count: 41, first: 95, center: Vec3.clone(center) }),
    InstanceTransforms.ofPoses({ positions, rotations, count: 41, first: 95, center, matrix }),
    InstanceTransforms.ofPoses({ positions, rotations, count: 37, indices: picks, center }),
    InstanceTransforms.ofPoses({ positions, rotations, count: 1, first: 199, center }),
  ];
  return lists.map((transforms) => {
    const n = transforms.count;
    const segments = { count: 1, instanceBases: [0], instanceCounts: [n] };
    const serial = Uint32Array.from({ length: n }, (_, i) => i);
    return CulledData.layout([{ transforms, first: 0 }], serial, segments, undefined, n, 64).poseSlots[0];
  });
}

describe.skipIf(!WebGPU.module)('poses held once by the objects that place the same', () => {
  it('keeps the poses, numbers and rows of each object through what the others take and let go', async () => {
    const plugin = await createWebGPUPlugin(DefaultPluginSpec(), { width: 16, height: 16 });
    const clock = stepClock();
    try {
      await plugin.init();
      const graphics = plugin.canvas3d!.graphics as WebGPUContext;
      const live = new Set<StorageBuffer>();
      const compute: ComputeContext = Object.create(graphics.compute!, {
        createBuffer: {
          value: (...args: Parameters<ComputeContext['createBuffer']>) => {
            const buffer = graphics.compute!.createBuffer(...args);
            const { destroy } = buffer;
            live.add(buffer);
            buffer.destroy = () => {
              live.delete(buffer);
              destroy();
            };
            return buffer;
          },
        },
      });
      // small sets made smaller too, a turn later, and few blocks: made again for more
      Object.assign(PoseSetLimits, { trimBytes: 1, blocks: 1, trimIdleMs: 0 });

      const expander = createCulledPoseExpander(graphics.compute!);
      const runWriter = createU32RunWriter(graphics.compute!);
      const lists = [createParts(200, 1), createParts(200, 2)];
      // what each part's slots are in a buffer of its own
      const own = new Map<CulledPoseSlots, Uint32Array>();
      for (const part of lists.flat()) {
        const buffer = graphics.compute!.createBuffer(part.ids * 32);
        expander.expand({ poseSlots: [{ ...part, base: 0 }], slotFirst: 0 }, buffer, dispatchItems);
        own.set(part, new Uint32Array(await buffer.readAsync()));
        buffer.destroy();
      }

      const counts = { moved: 0, kept: 0, shared: 0 };
      const createUser = (id: number) => {
        let parts: readonly CulledPoseSlots[] = [];
        let firsts: number[] = [];
        /** the rows by number: words that tell the object, the part and its first slot */
        const getRow = (k: number) =>
          Uint32Array.from(
            { length: CulledSegmentVec4s * 4 },
            (_, i) => id * 1e6 + k * 1e4 + holder.firsts[k] * 20 + i,
          );
        const writeRows = () => {
          firsts = Array.from(holder.firsts);
          parts.forEach((_, k) => holder.data.write(getRow(k), 16 + holder.numbers[k] * CulledSegmentVec4s * 16));
        };
        const holder: PoseHolder = createPoseHolder(compute, {
          expander,
          runWriter,
          dispatchItems,
          onMove: (moved) => {
            if (!moved) expect(Array.from(holder.firsts)).toEqual(firsts);
            writeRows();
            counts[moved ? 'moved' : 'kept'] += 1;
          },
        });
        return {
          hold(next: readonly CulledPoseSlots[]) {
            parts = next;
            expect(holder.hold(next)).toBe(next.length > 0);
            if (next.length > 0) writeRows();
          },
          get parts() {
            return parts;
          },
          async check() {
            if (parts.length === 0) return;
            // as they are now: a set may be made smaller while it is read
            const { rowCount, numbers: rowNumbers } = holder;
            const at = Array.from(holder.firsts);
            const rows = parts.map((_, k) => getRow(k));
            const words = new Uint32Array(await holder.data.readAsync());
            const floats = new Float32Array(words.buffer);
            const [numbers, , poses, flag] = words;
            expect(flag).toBe(CulledSlotsFlag);
            expect(new Set(rowNumbers).size).toBe(parts.length);
            expect(rowCount).toBe(Math.max(...rowNumbers) + 1);
            parts.forEach((part, k) => {
              const first = at[k];
              const partNumbers = floats.subarray(numbers * 4 + first, numbers * 4 + first + part.ids);
              expect(partNumbers.every((n) => n === rowNumbers[k])).toBe(true);
              const pose = poses * 4 + first * 8;
              expect(words.subarray(pose, pose + part.ids * 8)).toEqual(own.get(part));
              const row = 4 + rowNumbers[k] * CulledSegmentVec4s * 4;
              expect(words.subarray(row, row + CulledSegmentVec4s * 4)).toEqual(rows[k]);
            });
          },
        };
      };
      const users = Array.from({ length: 4 }, (_, i) => createUser(i + 1));

      const random = createRandom(7);
      for (let step = 0; step < 160; ++step) {
        const list = lists[random(4) === 0 ? 1 : 0];
        const next = random(6) === 0 ? [] : list.filter(() => random(3) > 0);
        // in an order of its own
        for (let i = next.length - 1; i > 0; --i) {
          const j = random(i + 1);
          [next[i], next[j]] = [next[j], next[i]];
        }
        users[random(users.length)].hold(next);
        // the sets half free made smaller before what is read, or while it is
        if (step % 2 === 0) await clock.pass(0);
        for (const u of users) await u.check();

        const stats = getPoseSetStats(compute);
        expect(live.size).toBe(stats.length);
        const held = users.filter((u) => u.parts.length > 0);
        expect(stats.reduce((n, s) => n + s.holders, 0)).toBe(held.length);
        const slots = held.reduce((n, u) => n + u.parts.reduce((m, p) => m + p.ids, 0), 0);
        const used = stats.reduce((n, s) => n + s.used, 0);
        expect(used).toBeLessThanOrEqual(slots);
        if (used < slots) counts.shared += 1;
        for (const s of stats) expect(s.used).toBeLessThanOrEqual(s.capacity);
      }
      // each way a set is made again, and sharing, were met
      expect(Math.min(counts.moved, counts.kept, counts.shared)).toBeGreaterThan(3);

      // the same in all: once
      for (const u of users) u.hold(lists[0]);
      const total = lists[0].reduce((n, p) => n + p.ids, 0);
      expect(getPoseSetStats(compute)).toMatchObject([{ holders: 4, parts: lists[0].length, used: total }]);
      for (const u of users) await u.check();
      for (const u of users) u.hold([]);
      expect(getPoseSetStats(compute)).toEqual([]);
      expect(live.size).toBe(0);
      expander.destroy();
      runWriter.destroy();
      expect(graphics.takeErrors()).toEqual([]);
    } finally {
      plugin.dispose();
      await clock.stop();
    }
  }, 60_000);

  it('holds poses of another source anew, their arrays the same but written in place', async () => {
    const plugin = await createWebGPUPlugin(DefaultPluginSpec(), { width: 16, height: 16 });
    try {
      await plugin.init();
      const compute = plugin.canvas3d!.graphics.compute!;
      const getPoseSets = watchPoseSets(compute);
      const expander = createCulledPoseExpander(compute);
      const runWriter = createU32RunWriter(compute);
      const create = () => createPoseHolder(compute, { expander, runWriter, dispatchItems, onMove: () => {} });
      const holders = [create(), create()];
      /** the first part's first pose as `holder` reads it */
      const read = async (holder: PoseHolder) => {
        const words = new Uint32Array(await holder.data.readAsync());
        return words.slice(words[2] * 4 + holder.firsts[0] * 8).subarray(0, 8);
      };
      const parts = createParts(200, 4);
      const positions = parts[0].poses.positions as Float32Array;
      const ofSource = (source: object) => parts.map((p) => ({ ...p, poses: { ...p.poses, source } }));
      let last: Uint32Array | undefined;
      for (let frame = 0; frame < 3; ++frame) {
        positions.forEach((v, i) => (positions[i] = v + 1));
        const next = ofSource({});
        for (const holder of holders) expect(holder.hold(next)).toBe(true);
        expect(getPoseSets()).toMatchObject([{ holders: 2, parts: parts.length }]);
        const poses = await Promise.all(holders.map(read));
        expect(poses[0]).toEqual(poses[1]);
        expect(poses[0]).not.toEqual(last);
        last = poses[0];
      }
      for (const holder of holders) holder.release();
      expander.destroy();
      runWriter.destroy();
    } finally {
      plugin.dispose();
    }
  });

  it('holds nothing where the parts are too many for a buffer to bind, what others hold as it was', async () => {
    const plugin = await createWebGPUPlugin(DefaultPluginSpec(), { width: 16, height: 16 });
    try {
      await plugin.init();
      const graphics = plugin.canvas3d!.graphics as WebGPUContext;
      const parts = createParts(200, 3);
      const slots = parts.reduce((n, p) => n + p.ids, 0);
      const compute: ComputeContext = Object.create(graphics.compute!, {
        maxStorageBufferSize: { value: 1024 + (slots - 40) * 36 },
      });
      const expander = createCulledPoseExpander(graphics.compute!);
      const runWriter = createU32RunWriter(graphics.compute!);
      let moves = 0;
      const create = () =>
        createPoseHolder(compute, { expander, runWriter, dispatchItems, onMove: () => void (moves += 1) });
      const [a, b] = [create(), create()];
      expect(a.hold(parts.slice(0, 3))).toBe(true);
      const { numbers, firsts, data } = a;
      expect(b.hold(parts)).toBe(false);
      expect(getPoseSetStats(compute)).toMatchObject([{ holders: 1, parts: 3 }]);
      expect([a.numbers, a.firsts, a.data, moves]).toEqual([numbers, firsts, data, 0]);
      // what it held let go
      expect(b.hold(parts.slice(0, 2))).toBe(true);
      expect(b.hold(parts)).toBe(false);
      expect(getPoseSetStats(compute)).toMatchObject([{ holders: 1, parts: 3 }]);
      a.release();
      expect(getPoseSetStats(compute)).toEqual([]);
      expander.destroy();
      runWriter.destroy();
      expect(graphics.takeErrors()).toEqual([]);
    } finally {
      plugin.dispose();
    }
  }, 60_000);

  // culled on the GPU; on the CPU (for the raster alone, which does not draw it here), its lists drawn in the order of
  // the grids built for it; the sphere raster; changed in frames of a host, whose commands run after all that is written
  it.for(['gpu', 'cpu', 'raster', 'host'] as const)(
    'draws as objects of poses of their own (%s)',
    { tags: ['medium'], timeout: 60_000 },
    async (mode) => {
      const plugin = await createWebGPUPlugin(DefaultPluginSpec(), { width: Size, height: Size });
      try {
        await plugin.init();
        const graphics = plugin.canvas3d!.graphics as WebGPUContext;
        if (mode === 'raster' && !graphics.capabilities.atomicMinMax64) return;
        const compute = graphics.compute!;
        const getPoseSets = watchPoseSets(compute);
        const written = watchRasterPixels(graphics);
        onTestFinished(() => written.stop());
        // cells of a copy each, where the first object to have it put it: the others' spheres are elsewhere
        MergedCullerLimits.sceneCellInstances = 1;
        const copies = 6;
        const n = copies * copies;

        /** four members' poses of a list, `shift` its odd particles moved by */
        const createList = (shift: number) => {
          const positions = new Float32Array(3 * n * 3);
          const rotations = new Float32Array(3 * n * 4);
          const q = Quat();
          const axis = Vec3();
          for (let e = 0; e < 3 * n; ++e) {
            const m = Math.floor(e / n);
            positions[e * 3] = (e % copies) * 6 + m * 2.5 + (e % 2) * shift;
            positions[e * 3 + 1] = Math.floor((e % n) / copies) * 6 - m - (e % 2) * shift;
            positions[e * 3 + 2] = m * 1.5;
            Vec3.normalize(axis, Vec3.create(Math.sin(e), Math.cos(e * 1.3), 0.5));
            Quat.toArray(Quat.setAxisAngle(q, axis, e * 0.7), rotations, e * 4);
          }
          const center = Vec3.create(0.3, -0.2, 0.4);
          const indices = Array.from({ length: n }, (_, k) => 3 * n - 1 - k);
          return [
            InstanceTransforms.ofPoses({ positions, rotations, count: n, first: 0, center }),
            InstanceTransforms.ofPoses({ positions, rotations, count: n - 7, first: n, center }),
            InstanceTransforms.ofPoses({ positions, rotations, count: n, indices, center }),
            // a single one: drawn whole, not culled
            InstanceTransforms.ofPoses({ positions, rotations, count: 1, first: 2 * n - 3, center }),
          ];
        };
        const [list, shifted] = [createList(0), createList(1.5)];
        const sphere = Sphere3D.create(Vec3(), 2.5);
        const props = { ...PD.getDefaultValues(Spheres.Params), cellSize: 8, batchSize: 32 };

        /** an object of the list's `of` (in that order), of its own shape and colours */
        const createObject = (poses: typeof list, of: number[], x: number, colors: number[]) => {
          const transforms: TransformData[] = [];
          const members = of.map((k, i) => {
            const spheres = Spheres.create(
              new Float32Array([x, 0, 0, x, 1.2, 0, x, -1.2, 0.5]),
              new Float32Array(3),
              3,
            );
            const transform = createPosesTransform(poses[k], sphere, 8, 32, undefined, true);
            transforms.push(transform);
            const simple = BaseGeometry.createSimple(colors[i] as never, 1, transform);
            const values = Spheres.Utils.createValues(
              spheres,
              simple.transform,
              simple.locationIterator,
              ofPart(simple.theme),
              props,
            );
            return createRenderObject('spheres', values, Spheres.Utils.createRenderableState(props), -1);
          });
          const rasterOnly = mode === 'cpu' || mode === 'raster';
          const object = createMergedRenderObject(members, { gpuCulling: true, rasterOnly });
          const setPoses = (next: typeof list) =>
            of.forEach((k, i) => createPosesTransform(next[k], sphere, 8, 32, transforms[i], true));
          return { object, setPoses };
        };

        const camera = new Camera();
        Viewport.set(camera.viewport, 0, 0, Size, Size);
        const renderer = Renderer.create(graphics, { sphereRaster: mode === 'raster' ? 'only' : 'off' });
        const target = graphics.createRenderTarget(Size, Size, 'depth-stencil');

        // room for one object more each time: made again for the next
        if (mode === 'host') PoseSetLimits.blocks = 1;
        const createSide = (share: boolean) => {
          const scene = Scene.create(graphics);
          onTestFinished(() => scene.clear());
          const commit = () => {
            if (mode !== 'host') return scene.commit();
            graphics.flush();
            const encoder = graphics.device.createCommandEncoder();
            graphics.beginFrame({ encoder });
            scene.commit();
            graphics.endFrame();
            graphics.device.queue.submit([encoder.finish()]);
          };
          const inSide = async <T>(f: () => T | Promise<T>) => {
            MergedCullerLimits.sharePoses = share;
            const result = await f();
            MergedCullerLimits.sharePoses = true;
            return result;
          };
          let last = createFrame();
          /** `again`: as the frame before (a view drawn again) */
          const draw = async (again = false) => {
            if (!again) last = createFrame();
            await graphics.resources.preparePipelines(
              renderer.collect({ name: 'opaque' }, scene, graphics.describeTarget(target)),
            );
            renderer.setViewport(0, 0, Size, Size);
            renderer.update(camera, scene, last);
            renderer.prepareCull(scene);
            if (mode === 'raster') renderer.prepareSphereRaster(scene, camera);
            graphics.beginRenderPass(target);
            renderer.clear(true);
            renderer.renderOpaque(scene, camera);
            graphics.flush();
            const pixels = Array.from(await graphics.readRenderTarget(target, 0, 0, Size, Size));
            await graphics.resources.pending.whenReady();
            return pixels;
          };
          // drawn again where the frame started work (kernels compiling, a count read back)
          const frame = async () => {
            for (let i = 0; i < 40; ++i) {
              const tracked = graphics.resources.pending.trackedCount;
              const pixels = await draw();
              if (i > 4 && graphics.resources.pending.trackedCount === tracked) {
                expect((await written.count()) > 0).toBe(mode === 'raster');
                return pixels;
              }
            }
            throw new Error('the frame keeps starting work');
          };
          return { scene, commit, draw, frame, inSide };
        };
        const sides = [createSide(true), createSide(false)];

        const { orange, green, blue, red, cyan, white } = ColorNames;
        const objects = await Promise.all(
          sides.map(async () => ({}) as { [k: string]: ReturnType<typeof createObject> | undefined }),
        );
        const add = async (id: string, poses: typeof list, of: number[], x: number, colors: number[]) => {
          for (let i = 0; i < 2; ++i) {
            await sides[i].inSide(() => {
              const o = (objects[i][id] = createObject(poses, of, x, colors));
              sides[i].scene.add(o.object);
              sides[i].commit();
            });
          }
        };
        const change = async (id: string, poses: typeof list) => {
          for (let i = 0; i < 2; ++i) {
            await sides[i].inSide(() => {
              objects[i][id]!.setPoses(poses);
              sides[i].scene.update([objects[i][id]!.object], false);
              sides[i].commit();
            });
          }
        };
        const remove = async (id: string) => {
          for (let i = 0; i < 2; ++i) {
            sides[i].scene.remove(objects[i][id]!.object);
            sides[i].commit();
          }
        };
        const images: number[][] = [];
        let center = Vec3();
        let radius = 0;
        const compare = async (sets: object[], added = false) => {
          expect(getPoseSets()).toMatchObject(sets);
          const again = await sides[0].inSide(() => sides[0].draw(true));
          const first = await sides[0].inSide(() => sides[0].draw());
          const [shared, own] = [await sides[0].inSide(sides[0].frame), await sides[1].inSide(sides[1].frame)];
          expect(new Set(own).size).toBeGreaterThan(2);
          expect(shared).toEqual(own);
          // no frame without: but of an object added, whose programs and cells are made
          if (!added) expect([again, first]).toEqual([own, own]);
          // another than before: the change is seen
          for (const image of images) expect(shared).not.toEqual(image);
          images.push(shared);
          // from elsewhere, what others did to the cells since each found its own seen
          const state = camera.getSnapshot();
          for (const [x, y] of [
            [-0.6, 0.1],
            [0.1, -0.5],
          ]) {
            const target = Vec3.add(Vec3(), center, Vec3.create(radius * x, radius * y, 0));
            camera.setState(camera.getFocus(target, radius * 0.3), 0);
            camera.update();
            const [a, b] = [await sides[0].inSide(sides[0].frame), await sides[1].inSide(sides[1].frame)];
            expect(new Set(b).size).toBeGreaterThan(2);
            expect(a).toEqual(b);
          }
          camera.setState(state, 0);
          camera.update();
          for (const side of sides) await side.inSide(side.frame);
        };

        await add('a', list, [0, 1, 2, 3], -1.2, [orange, green, blue, red]);
        ({ center, radius } = sides[0].scene.boundingSphere);
        camera.setState(camera.getFocus(Vec3.add(Vec3(), center, Vec3.create(radius * 0.2, 0, 0)), radius * 0.5), 0);
        camera.update();
        const all = 3 * n - 6;
        await compare([{ holders: 1, parts: 4, used: all }], true);
        // others of the same: in another order, one alone, and one of them twice
        await add('b', list, [2, 0], 1.2, [red, cyan]);
        await compare([{ holders: 2, parts: 4, used: all }], true);
        await add('c', list, [1, 1, 2], 0, [white, white, red]);
        await add('f', list, [3, 1], 2.4, [white, orange]);
        // of a single copy: less with data of its own
        await add('g', list, [3], 1.8, [cyan]);
        await compare([{ holders: 4, parts: 5, used: all + n - 7 }], true);
        // one before the others: they are drawn as they were
        await change('a', shifted);
        await compare([
          { holders: 3, parts: 5 },
          { holders: 1, parts: 4 },
        ]);
        await change('c', shifted);
        await change('f', shifted);
        await change('g', shifted);
        await change('b', shifted);
        await compare([{ holders: 4, parts: 5 }]);
        await remove('a');
        await remove('c');
        await compare([{ holders: 2, parts: 4, used: all }]);
        await add('d', shifted, [1, 0], 0.4, [green, white]);
        await compare([{ holders: 3, parts: 4, used: all }], true);
        await add('e', shifted, [2], -0.4, [blue]);
        await remove('b');
        await compare([{ holders: 3, parts: 4, used: all }], true);
        // what the rest holds moved to the front, the camera still
        await trimAfter(async () => {
          await remove('d');
          await remove('e');
        });
        await compare([{ holders: 1, parts: 2, used: n - 6, capacity: n - 4 }]);
        await remove('f');
        await remove('g');
        // made smaller with nothing to move
        await add('h', list, [1, 0, 2], 1.2, [red, cyan, blue]);
        await add('i', list, [1], -1.2, [orange]);
        await compare([{ holders: 2, parts: 3 }], true);
        await trimAfter(() => remove('h'));
        await compare([{ holders: 1, parts: 1, used: n - 7, capacity: n - 4 }]);
        await remove('i');
        expect(getPoseSets()).toEqual([]);
        target.destroy();
        renderer.dispose();
        expect(graphics.takeErrors()).toEqual([]);
      } finally {
        plugin.dispose();
      }
    },
  );

  // marked copies, and the caps while the CPU culls, by lists of the instances found on the CPU, not by what the cull
  // wrote
  it('draws the caps and the marked copies of an object among others of its poses as alone', {
    tags: ['medium'],
    timeout: 60_000,
  }, async () => {
    const plugin = await createWebGPUPlugin(DefaultPluginSpec(), { width: Size, height: Size });
    try {
      await plugin.init();
      const graphics = plugin.canvas3d!.graphics as WebGPUContext;
      const getPoseSets = watchPoseSets(graphics.compute!);
      const copies = 11;
      // five rows of copies
      const positions = Float32Array.from({ length: 5 * copies * 3 }, (_, v) => {
        const e = Math.floor(v / 3);
        return [((e % copies) - 5) * 14, (Math.floor(e / copies) - 1) * 14, 0][v % 3];
      });
      const props = {
        ...PD.getDefaultValues(Mesh.Params),
        cellSize: 8,
        batchSize: 32,
        solidInterior: true,
      } as PD.Values<Mesh.Params>;
      /** solid spheres of the rows `of` */
      const createObject = (of: number[]) => {
        const members = of.map((k) => {
          const state = MeshBuilder.createState();
          state.currentGroup = 0;
          addSphere(state, Vec3.origin, 4 + k, 2);
          const poses = InstanceTransforms.ofPoses({ positions, count: copies, first: k * copies, center: Vec3() });
          const transform = createPosesTransform(poses, Sphere3D.create(Vec3(), 4 + k), 8, 32, undefined, true);
          const color = [ColorNames.orange, ColorNames.green, ColorNames.blue, ColorNames.red, ColorNames.cyan][k];
          const simple = BaseGeometry.createSimple(color, 1, transform);
          const values = Mesh.Utils.createValues(
            MeshBuilder.getMesh(state),
            simple.transform,
            simple.locationIterator,
            ofPart(simple.theme),
            props,
          );
          return createRenderObject('mesh', values, Mesh.Utils.createRenderableState(props), -1);
        });
        return { members, object: createMergedRenderObject(members, { gpuCulling: true }) };
      };

      /** `prepared`: the view culled on the GPU for them, else not: nothing drawn of them, their marks alone */
      const draw = async (others: boolean, drawLists: boolean, prepared: boolean) => {
        const scene = Scene.create(graphics);
        onTestFinished(() => scene.clear());
        const other = others ? createObject([0, 1, 2, 3, 4]).object : undefined;
        if (other) {
          other.state.visible = false;
          scene.add(other);
        }
        const { members, object } = createObject([2, 1]);
        scene.add(object);
        scene.commit();
        expect(getPoseSets()).toMatchObject([{ holders: others ? 2 : 1, parts: others ? 5 : 2 }]);
        const camera = new Camera();
        Viewport.set(camera.viewport, 0, 0, Size, Size);
        // the near plane through the spheres
        const [position, target, up] = [Vec3.create(0, 0, 100), Vec3(), Vec3.create(0, 1, 0)];
        camera.setState({ position, target, up, radius: 0.5, radiusMax: 1000, clipFar: false }, 0);
        camera.update();
        const renderTarget = graphics.createRenderTarget(Size, Size, 'depth-stencil');
        const renderer = Renderer.create(graphics, { sphereRaster: 'off', drawLists } as never);
        renderer.setViewport(0, 0, Size, Size);
        for (const name of ['opaque', 'markingMask']) {
          await graphics.resources.preparePipelines(
            renderer.collect({ name } as never, scene, graphics.describeTarget(renderTarget)),
          );
        }
        let last = createFrame();
        const drawAgain = async (render: () => void) => {
          renderer.update(camera, scene, last);
          if (prepared) renderer.prepareCull(scene, false);
          graphics.beginRenderPass(renderTarget);
          renderer.clear(true);
          render();
          graphics.flush();
          const pixels = Array.from(await graphics.readRenderTarget(renderTarget, 0, 0, Size, Size));
          await graphics.resources.pending.whenReady();
          return pixels;
        };
        const frame = async (render: () => void) => {
          let pixels: number[] = [];
          // compiled and recorded, the GPU's counts read
          for (let i = 0; i < 8; ++i) {
            last = createFrame();
            pixels = await drawAgain(render);
          }
          return pixels;
        };
        const renderOpaque = () => renderer.renderOpaque(scene, camera);
        const renderMask = () => renderer.renderMarkingMask(scene, camera, null);
        const capped = await frame(renderOpaque);
        // a copy of each row
        members.forEach((m, k) => {
          Visual.mark(m, { kind: 'test' } as never, MarkerAction.Highlight, (_, apply) =>
            apply(Interval.ofBounds(5 + k, 6 + k)),
          );
        });
        scene.update([object], true);
        const mask = await frame(renderMask);
        const marked = await frame(renderOpaque);
        if (other) {
          // the others gone: the poses left moved to the front, the same view drawn again
          await trimAfter(() => {
            scene.remove(other);
            scene.commit();
          });
          expect(getPoseSets()).toMatchObject([{ holders: 1, capacity: 2 * copies + 2 }]);
          expect(await drawAgain(renderOpaque)).toEqual(marked);
          expect(await drawAgain(renderMask)).toEqual(mask);
        }
        scene.clear();
        renderer.dispose();
        renderTarget.destroy();
        expect(getPoseSets()).toEqual([]);
        return [capped, mask, marked];
      };
      for (const [drawLists, prepared] of [
        [false, true],
        [true, true],
        [false, false],
        [true, false],
      ]) {
        const alone = await draw(false, drawLists, prepared);
        // the caps with what they are of, not alone
        const isDrawn = (image: number[]) => image.some((v, i) => i % 4 < 3 && v > 0);
        expect(alone.map(isDrawn)).toEqual([prepared, true, prepared]);
        if (prepared) expect(alone[2]).not.toEqual(alone[0]);
        expect(await draw(true, drawLists, prepared)).toEqual(alone);
      }
      expect(graphics.takeErrors()).toEqual([]);
    } finally {
      plugin.dispose();
    }
  });
});

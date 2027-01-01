/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author Alexander Rose <alexander.rose@weirdbyte.de>
 */

import { afterAll, beforeAll, describe, expect, it } from 'vitest';
import { Frustum3D } from '@molstar/core/math/geometry/primitives/frustum3d';
import { Plane3D } from '@molstar/core/math/geometry/primitives/plane3d';
import { Sphere3D } from '@molstar/core/math/geometry/primitives/sphere3d';
import { Mat4, Quat, Vec3 } from '@molstar/core/math/linear-algebra';
import { Clip } from '@molstar/core/util/clip';
import { ValueCell } from '@molstar/core/util/value-cell';
import { DefaultPluginSpec } from '@molstar/engine/default-spec';
import { ClipStorageVec4s, packStorageClipObjects } from '@molstar/graphics/gl/clip-storage';
import { createPagedCuller, PagedPoseWords } from '@molstar/graphics/gl/compute/paged-cull';
import type { ComputeContext } from '@molstar/graphics/gl/compute';
import { StoreClasses } from '@molstar/graphics/gl/compute/paged-stages';
import type { LodLevelsValue } from '@molstar/graphics/gl/renderable';
import { getStoreStageRows } from '@molstar/graphics/gl/renderable/paged-stage-rows';
import {
  PageRecordWords,
  ParticlePageStore,
  StorePageBits,
  StorePageSize,
} from '@molstar/graphics/repr/particles/representation/target/page-store';
import { createList, createView, readRegions } from './paged-store-scene.js';
import { createWebGPUPlugin } from './webgpu-plugin.js';
import { WebGPU } from './webgpu-module.js';

// The copies that the near plane or a clip object cuts, in regions of their own beside their levels' (`uCutBase`,
// `paged-cull.ts`): what a page store's solid interior caps draw.

const Levels = 2;
/** a member's copies drawn by class (its vertices those of a class), the other's by its own records */
const ClassSizes = [16, 200];
const Counts = [
  [100, 12],
  [5000, 3000],
];

describe.skipIf(!WebGPU.module)('the copies of a page store cut by a plane', () => {
  let plugin: Awaited<ReturnType<typeof createWebGPUPlugin>>;
  beforeAll(async () => {
    plugin = await createWebGPUPlugin(DefaultPluginSpec(), { width: 16, height: 16 });
    await plugin.init();
  });
  afterAll(() => plugin?.dispose());

  const reaches = [2, 1.5];

  function createStore() {
    const store = new ParticlePageStore();
    const placement = {
      centerOf: (t: number) => Vec3.create(t === 1 ? 1 : 0, 0, t === 3 ? -1 : 0),
      scaleByRadius: () => false,
      accepts: () => true,
    };
    store.add(
      1,
      createList(8000, (i) => (i % 2 ? 1 : 3), true),
      0,
      placement,
    );
    return store;
  }

  // wide, its near plane through the particles' box
  const view = createView(Vec3.create(50, 50, 61), Vec3.create(50, 50, 40), 30);

  const clip = Clip.getClip({
    variant: 'pixel',
    objects: [
      {
        type: 'sphere',
        invert: false,
        position: Vec3.create(50, 50, 20),
        rotation: { axis: Vec3.create(1, 0, 0), angle: 0 },
        scale: Vec3.create(40, 40, 40),
        transform: Mat4.identity(),
      },
    ],
  });
  const clipData = new Float32Array(ClipStorageVec4s * 4);
  packStorageClipObjects(
    {
      dClipObjects: ValueCell.create(true),
      dClipVariant: ValueCell.create('pixel'),
      dClipping: ValueCell.create(false),
      uClipObjectCount: ValueCell.create(1),
      uClipObjectFrame: ValueCell.create(clip.objects.frame),
      uClipObjectShape: ValueCell.create(clip.objects.shape),
    },
    clipData,
  );

  /** per slot whether the near plane or (`isClipped`) the clip object cuts its sphere; those within a hair left out */
  function getCut(store: ParticlePageStore, isClipped: boolean) {
    const out = new Map<number, boolean>();
    const near = view.frustum[Frustum3D.PlaneIndex.Near];
    const c = Vec3();
    const sphere = Sphere3D();
    const classOf = (r: number) => {
      sphere.radius = r;
      return Clip.classifySphere(clip.objects, sphere);
    };
    for (const block of store.blockList) {
      const composed = store.compose(block);
      for (let i = 0; i < composed.slots.length; ++i) {
        const m = composed.members[i];
        const pose = composed.poses.subarray(i * 8, i * 8 + 8);
        Vec3.set(c, store.pool.centers[m * 3], store.pool.centers[m * 3 + 1], store.pool.centers[m * 3 + 2]);
        Vec3.transformQuat(c, c, Quat.create(pose[4], pose[5], pose[6], pose[7]));
        Vec3.scaleAndAdd(sphere.center, Vec3.create(pose[0], pose[1], pose[2]), c, pose[3]);
        const r = reaches[m] * pose[3];
        const d = Math.abs(Plane3D.distanceToPoint(near, sphere.center)) - r;
        const isSure = !isClipped || classOf(r + 1e-2) === classOf(r - 1e-2);
        if (Math.abs(d) < 1e-2 || !isSure) continue;
        out.set(composed.slots[i], d < 0 || (isClipped && classOf(r) === 1));
      }
    }
    return out;
  }

  it.each([
    ['by member', false, 1, 0],
    ['by class', true, 1, 0],
    // rooms for few: the regions laid out again in the frame
    ['by class, short of room', true, 1e-6, 0],
    // rooms for all, past the device's limit from the cut copies' on: laid out again too
    ["by class, past the device's limit", true, 1, 16_100],
  ])(
    'writes them once more by level, %s',
    async (_, byClass, regionRoomShare, limitSlots) => {
      const graphics = plugin.canvas3d!.graphics;
      const compute: { maxStorageBufferSize: number } & ComputeContext = Object.create(graphics.compute!, {
        maxStorageBufferSize: { value: graphics.compute!.maxStorageBufferSize, writable: true },
      });
      const store = createStore();
      const culler = createPagedCuller(compute, graphics.resources, { regionRoomShare });
      culler.sync(store, store.takeChanges(), reaches);
      // (the poses made, the indices not yet)
      if (limitSlots) compute.maxStorageBufferSize = limitSlots * 8;
      const n = store.pool.count;
      const split = view.levels[1];
      const part = {
        reaches,
        levelsOf: (m: number) =>
          Object.assign(
            [
              [0, split, Counts[m][0], 1, 1, 0],
              [split, Infinity, Counts[m][1], 1, 1, 0],
            ],
            { ranges: true },
          ) as unknown as LodLevelsValue,
        largestOf: () => 0,
        raster: false,
        classSizes: byClass ? ClassSizes : undefined,
      };
      const lod = { depthScale: 0.1, pixelSize: 0, version: 1, still: false, spread: 0 };
      culler.setStageRows(getStoreStageRows([part], n, Levels, lod));
      const classObjects = byClass ? 1 : 0;
      const classRegions = classObjects * Levels * StoreClasses;
      const rows = n * Levels;

      const check = async (isClipped: boolean) => {
        culler.cull({ ...view, classObjects, cut: true });
        expect(culler.cutBase).toBe(rows + classRegions);
        expect(culler.regionCount).toBe(culler.cutBase + rows + classRegions);
        const { regions, poses } = await readRegions(culler, culler.counts);
        if (limitSlots) {
          const roomsBefore = (end: number) => culler.regionRooms.subarray(0, end).reduce((sum, r) => sum + r, 0);
          expect(culler.indexRoom).toBe(limitSlots);
          expect(roomsBefore(culler.cutBase)).toBeLessThanOrEqual(limitSlots);
          expect(roomsBefore(culler.regionCount)).toBeGreaterThan(limitSlots);
        }
        const slotsOf = (region: number) =>
          regions[region].map((k) => {
            const index = poses[k * PagedPoseWords + 6];
            return store.records[(index >> StorePageBits) * PageRecordWords + 7] + (index & (StorePageSize - 1));
          });
        const isCut = getCut(store, isClipped);
        let cut = 0;
        let whole = 0;
        for (let region = 0; region < culler.cutBase; ++region) {
          const drawn = slotsOf(region);
          const again = new Set(slotsOf(culler.cutBase + region));
          // those of its level's alone, each once
          expect(again.size).toBe(regions[culler.cutBase + region].length);
          const seen = new Set(drawn);
          for (const slot of again) expect(seen.has(slot), `region ${region}, slot ${slot}`).toBe(true);
          for (const slot of drawn) {
            const is = isCut.get(slot);
            if (is === undefined) continue;
            expect(again.has(slot), `region ${region}, slot ${slot}`).toBe(is);
            if (is) cut += 1;
            else whole += 1;
          }
        }
        // by class the first member's copies, each at its levels
        const drawnByClass = regions.slice(rows, culler.cutBase).reduce((sum, r) => sum + r.length, 0);
        const cutByClass = regions.slice(culler.cutBase + rows).reduce((sum, r) => sum + r.length, 0);
        expect(drawnByClass > 100).toBe(byClass);
        expect(cutByClass > 50).toBe(byClass);
        expect(whole).toBeGreaterThan(1000);
        return cut;
      };
      const near = await check(false);
      expect(near).toBeGreaterThan(200);
      culler.setClip({ data: clipData, count: 1, instance: false });
      expect(await check(true)).toBeGreaterThan(near + 50);
      expect(graphics.takeErrors()).toEqual([]);
      culler.destroy();
    },
    60_000,
  );
});

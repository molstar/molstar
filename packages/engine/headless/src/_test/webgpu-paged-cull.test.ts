/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author Alexander Rose <alexander.rose@weirdbyte.de>
 * @author David Sehnal <david.sehnal@gmail.com>
 */

import { until } from '@molstar/test-harness/wait';
import { afterAll, beforeAll, describe, expect, it, vi } from 'vitest';
import { GridPositions } from '@molstar/core/math/geometry/grid-positions';
import { Plane3D } from '@molstar/core/math/geometry/primitives/plane3d';
import { Sphere3D } from '@molstar/core/math/geometry/primitives/sphere3d';
import { Mat4, Quat, Vec3 } from '@molstar/core/math/linear-algebra';
import { Clip } from '@molstar/core/util/clip';
import { ValueCell } from '@molstar/core/util/value-cell';
import { ClipStorageVec4s, packStorageClipObjects } from '@molstar/graphics/gl/clip-storage';
import { getLevelSpread } from '@molstar/graphics/gl/renderable';
import {
  createPagedCuller,
  PagedMaxCoarseBias,
  PagedPoseWords,
  PagedRegionMinRoom,
  PagedRegionRoomShare,
} from '@molstar/graphics/gl/compute/paged-cull';
import type { OcclusionPyramid } from '@molstar/graphics/gl/compute/cell-cull';
import type { ComputeContext, StorageBuffer } from '@molstar/graphics/gl/compute';
import {
  CopyPoseFloats,
  PageRecordWords,
  ParticlePageStore,
  StorePageBits,
  StorePageSize,
  type StorePlacement,
  writeCopyPose,
} from '@molstar/graphics/repr/particles/representation/target/page-store';
import { createPagedMergedCuller } from '@molstar/graphics/gl/renderable/merged-paged-culler';
import { LodView } from '@molstar/graphics/gl/renderable';
import type { MultiDrawBaseData } from '@molstar/graphics/gl/render-item';
import { HeadlessPluginContext } from '@molstar/engine-headless/context';
import { DefaultPluginSpec } from '@molstar/engine/default-spec';
import {
  compareComposed,
  createList,
  createPagedMerged,
  createView,
  noChanges,
  readRegions,
  unpackSnorm,
} from './paged-store-scene.js';
import { createWebGPUPlugin } from './webgpu-plugin.js';
import { WebGPU } from './webgpu-module.js';

// A page store's particles culled and their poses composed on the GPU (`paged-cull.ts`): the regions' counts and the
// instances in them (their pose slots, the poses composed as the store's pages are written) as the CPU classifies the
// store's composed poses (`ParticlePageStore.compose`).

/** a region's room every instance of its member (the tests reading exact regions) */
const FullRooms = { regionRoomShare: 1 };

/** `of` (its storage buffers `limit` at most, where given) and the bytes of each poses' buffer a culler makes with it */
function countPoses(of: ComputeContext, limit = of.maxStorageBufferSize) {
  const made: number[] = [];
  const createBuffer = (bytes: number, label?: string) => {
    // one for poses, not the least it begins with
    if (label === 'paged cull poses' && bytes > 1024) made.push(bytes);
    return of.createBuffer(bytes, label);
  };
  const compute: ComputeContext = Object.create(of, {
    createBuffer: { value: createBuffer },
    maxStorageBufferSize: { value: limit },
  });
  return { compute, made };
}

/** `culler`'s frame version advanced past `v` (a readback of its, not tracked itself, resolved): a test that expects it */
async function advancedPast(culler: { readonly frameVersion: number }, v: number) {
  await landed();
  await until(() => !(culler.frameVersion === v));
  return culler.frameVersion > v;
}

/**
 * Did `culler`'s frame version advance past `v`? For a step where it may not (no page wanted, nothing to write): a
 * short wait for the readback, never a failure (`advancedPast` throws when the version stays)
 */
async function advancedIfAny(culler: { readonly frameVersion: number }, v: number) {
  await landed();
  await until(() => culler.frameVersion !== v, { timeout: 50 }).catch(() => {});
  return culler.frameVersion > v;
}

/** one plugin for the file: compute only, each test's store and cullers its own */
let plugin: HeadlessPluginContext;

/**
 * the reads submitted so far landed: mapped once the GPU's work is done, read a task or two later (so that a version
 * that does not advance is not waited for long)
 */
async function landed() {
  await plugin.canvas3d!.graphics.waitForGpuCommandsComplete();
  for (let i = 0; i < 2; ++i) await new Promise((r) => setImmediate(r));
}

const centers = new Map<number, Vec3>([
  [1, Vec3.create(1, 0, 0)],
  [2, Vec3.create(0, 2, 0)],
  [3, Vec3.create(0, 0, -1)],
  [4, Vec3.create(0.5, 0.5, 0.5)],
]);
const placement: StorePlacement = {
  centerOf: (t) => centers.get(t)!,
  scaleByRadius: (t) => t === 2,
  accepts: (t) => t !== 4,
};

/**
 * The pixels a unit at a distance of 1 that split a copy of a spacing of 5 at a depth of 1,400: its first coarse
 * level's spacing, 10, as 4 px there (2.5 Å a pixel)
 */
const splitScale = 1400 / ((2 * 5) / 4);

describe.skipIf(!WebGPU.module)('a page store culled on the GPU', () => {
  beforeAll(async () => {
    plugin = await createWebGPUPlugin(DefaultPluginSpec(), { width: 16, height: 16 });
    await plugin.init();
  });
  afterAll(() => plugin?.dispose());

  it("tests no particle of a group outside the object's distance range, those in it all drawn", {
    tags: ['medium'],
    timeout: 120_000,
  }, async () => {
    const graphics = plugin.canvas3d!.graphics;
    const store = new ParticlePageStore();
    // a page's groups one behind the other from a camera at 250
    const list = createList(StorePageSize, () => 1, false);
    const coordinates = Float32Array.from(list.coordinates as Float32Array);
    for (let i = 0; i < list.count; ++i) {
      for (let a = 0; a < 2; ++a) coordinates[i * 3 + a] = 45 + (coordinates[i * 3 + a] % 10);
      coordinates[i * 3 + 2] = (100 * i) / list.count;
    }
    store.add(1, { ...list, coordinates }, 0, placement);
    const culler = createPagedCuller(graphics.compute!, graphics.resources, FullRooms);
    culler.sync(store, store.takeChanges(), [2, 3, 1.5, 4]);
    const view = createView(Vec3.create(50, 50, 250), Vec3.create(50, 50, 40));
    /** the distances of the particles drawn, and the groups their particles were looked for in */
    const drawn = async (band?: readonly [number, number]) => {
      culler.cull({ ...view, band });
      const { regions, poses } = await readRegions(culler, culler.counts);
      const floats = new Float32Array(poses.buffer);
      const distances = regions.flat().map((slot) => 250 - floats[slot * PagedPoseWords + 2]);
      return { distances: distances.sort((a, b) => a - b), groups: await culler.readCulledGroups() };
    };
    const all = await drawn();
    expect(all.distances.length).toBeGreaterThan(100);
    expect(all.groups).toBe(32);
    // about half of them (the particles' spheres, of 2, drawn from the range's end on); none
    const near = await drawn([0, 200]);
    expect(near.distances.filter((d) => d <= 200)).toEqual(all.distances.filter((d) => d <= 200));
    expect(Math.max(...near.distances)).toBeLessThan(205);
    expect(near.groups).toBeGreaterThanOrEqual(16);
    expect(near.groups).toBeLessThan(24);
    const far = await drawn([200, 0]);
    expect(far.distances.filter((d) => d >= 200)).toEqual(all.distances.filter((d) => d >= 200));
    expect(Math.min(...far.distances)).toBeGreaterThan(195);
    expect(far.groups).toBeLessThan(24);
    expect(await drawn([0, 100])).toEqual({ distances: [], groups: 0 });
    culler.destroy();
    expect(graphics.takeErrors?.() ?? []).toEqual([]);
  });

  it('counts the visible instances by member and level and writes their poses into their regions', async () => {
    const graphics = plugin.canvas3d!.graphics;
    const compute = graphics.compute!;
    const store = new ParticlePageStore({ pageCapacity: 2 });
    // a grid list of two pages (its runs across their end), a float one converted, alternating targets (a member a
    // particle), a list let go
    store.add(
      1,
      createList(8_750, (i) => (i < 3_750 ? 1 : i < 6_250 ? 2 : i < 6_500 ? 4 : 3), true),
      0,
      placement,
    );
    store.add(
      2,
      createList(625, (i) => (i < 312 ? 3 : 1), false),
      8_750,
      placement,
    );
    store.add(
      3,
      createList(64, (i) => [1, 2, 3][i % 3], true),
      9_375,
      placement,
    );
    store.add(
      4,
      createList(500, () => 1, true),
      9_500,
      placement,
    );
    store.remove(4);
    const reaches = [2, 3, 1.5, 4];
    const culler = createPagedCuller(compute, graphics.resources, FullRooms);
    culler.sync(store, store.takeChanges(), reaches);
    const view = createView(Vec3.create(30, 40, 250), Vec3.create(50, 50, 40));

    /** the store culled with `view`: the GPU's regions as the CPU classifies the composed poses; the slots seen */
    const check = async () => {
      culler.cull(view);
      const { regions, poses, total } = await readRegions(culler, culler.counts);
      expect(total).toBeGreaterThan(100);
      const poseFloats = new Float32Array(poses.buffer);

      // the CPU's: each instance's particle from its composed pose (p = t + s R c), classified as the kernel does;
      // within a hair of a plane or a level's bound undecided
      const certain = new Map<number, number>();
      const undecided = new Set<number>();
      const cpuPoses = new Map<number, Float32Array>();
      const p = Vec3();
      const c = Vec3();
      for (const block of store.blockList) {
        const composed = store.compose(block);
        for (let i = 0; i < composed.slots.length; ++i) {
          const m = composed.members[i];
          const pose = composed.poses.subarray(i * 8, i * 8 + 8);
          cpuPoses.set(composed.slots[i], pose);
          const q = Quat.create(pose[4], pose[5], pose[6], pose[7]);
          Vec3.set(c, store.pool.centers[m * 3], store.pool.centers[m * 3 + 1], store.pool.centers[m * 3 + 2]);
          Vec3.transformQuat(p, c, q);
          Vec3.scaleAndAdd(p, Vec3.create(pose[0], pose[1], pose[2]), p, pose[3]);
          const r = reaches[m] * pose[3];
          let margin = Infinity;
          let inside = true;
          for (let k = 0; k < 6; ++k) {
            const plane = view.frustum[k as 0];
            const dist = Vec3.dot(plane.normal, p) + plane.constant + r;
            margin = Math.min(margin, Math.abs(dist));
            if (dist < 0) inside = false;
          }
          // its distance spread by its stored position (its particle's, on the store's grid), as the kernel's; one
          // within a hair of an eighth of an Å undecided (its hash's cell)
          const t = [p[0], p[1], p[2]];
          const d =
            (Vec3.dot(view.cameraPlane.normal, p) + view.cameraPlane.constant) * getLevelSpread(t[0], t[1], t[2]);
          margin = Math.min(margin, Math.abs(d - view.levels[1]));
          const level = d < view.levels[1] ? 0 : 1;
          const slot = composed.slots[i];
          const cellEdge = t.some((v) => Math.abs(v * 8 - Math.round(v * 8)) < 1e-2);
          if (margin < 1e-2 || cellEdge) undecided.add(slot);
          else if (inside) certain.set(slot, m * 2 + level);
        }
      }

      // the GPU's: each region's instances (their poses by their pose slots), by store slot
      const seen = new Map<number, number>();
      for (let region = 0; region < regions.length; ++region) {
        for (const k of regions[region]) {
          const o = k * PagedPoseWords;
          // its store index, its slot by its page's record
          const index = poses[o + 6];
          const page = index >> StorePageBits;
          const slot = store.records[page * PageRecordWords + 7] + (index & (StorePageSize - 1));
          expect(seen.has(slot)).toBe(false);
          seen.set(slot, region);
          expect(poses[o + 7]).toBe(Math.floor(region / 2));
          const cpu = cpuPoses.get(slot)!;
          expect(cpu).toBeDefined();
          // t and the scale as f32, the quaternion as snorm16
          for (let a = 0; a < 4; ++a) expect(Math.abs(poseFloats[o + a] - cpu[a])).toBeLessThan(1e-3);
          const q = [poses[o + 4] & 0xffff, poses[o + 4] >>> 16, poses[o + 5] & 0xffff, poses[o + 5] >>> 16].map((v) =>
            Math.max(-1, ((v << 16) >> 16) / 32767),
          );
          for (let a = 0; a < 4; ++a) expect(Math.abs(q[a] - cpu[4 + a])).toBeLessThan(1e-4);
        }
      }
      for (const [slot, region] of certain) expect(seen.get(slot), `slot ${slot}`).toBe(region);
      for (const slot of seen.keys()) expect(certain.has(slot) || undecided.has(slot), `slot ${slot}`).toBe(true);
      return seen;
    };

    let seen = await check();
    // a let go block's and a left out target's none
    expect([...seen.keys()].some((s) => s >= 9_500)).toBe(false);
    expect([...seen.keys()].some((s) => s >= 6_250 && s < 6_500)).toBe(false);
    expect([...seen.keys()].some((s) => s >= 8_750 && s < 9_375)).toBe(true);

    // another sync: a list of five pages (the values' buffers grown, what was there copied before the new pages are
    // written), the float list let go (its pages free, reused)
    const pages = store.pageCapacity;
    store.add(
      5,
      createList(37_500, (i) => (i < 18_750 ? 2 : 3), true),
      12_500,
      placement,
    );
    store.remove(2);
    expect(store.pageCapacity).toBeGreaterThan(pages);
    culler.sync(store, store.takeChanges(), reaches);
    seen = await check();
    expect([...seen.keys()].some((s) => s >= 8_750 && s < 9_375)).toBe(false);
    expect([...seen.keys()].some((s) => s >= 12_500)).toBe(true);
    // the first list's instances as before the growth
    expect([...seen.keys()].some((s) => s < 6_250)).toBe(true);
    expect(graphics.takeErrors?.() ?? []).toEqual([]);
    culler.destroy();
  }, 120_000);

  it("sends an instance to the raster by its own size where its spread puts it at a level nearer than the level's least", async () => {
    const graphics = plugin.canvas3d!.graphics;
    const store = new ParticlePageStore();
    // a line of particles along the view from 140 to 240 Å deep, the levels' boundary at 200: those spread past it at
    // level 1 from 160 (a factor of up to 1.25)
    const list = createList(2000, () => 1, false);
    const xyz = list.coordinates as Float32Array;
    for (let i = 0; i < list.count; ++i) xyz.set([(i % 7) * 0.3, (i % 5) * 0.3, -140 - i * 0.05], i * 3);
    store.add(1, list, 0, placement);
    const reaches = [2, 3, 1.5, 4];
    const culler = createPagedCuller(graphics.compute!, graphics.resources, FullRooms);
    culler.sync(store, store.takeChanges(), reaches);
    // a sphere of radius 1 at every level, the raster's from a distance of about 180
    const memberCount = store.pool.centers.length / 3;
    culler.setRasterRows(new Float32Array(memberCount * 4).fill(1));
    const raster = { radius: 1000 / 180, scale: 1000, near: 1, ortho: false };
    const view = {
      ...createView(Vec3.create(0, 0, 0), Vec3.create(0, 0, -200), 0.1, 400),
      rasterRegions: true,
      raster,
    };
    // again once the rooms are grown to what the first cull counted
    const v = culler.frameVersion;
    culler.cull(view);
    await readRegions(culler, culler.counts);
    if (await advancedIfAny(culler, v)) culler.cull(view);
    const levels = 2;
    const n = culler.regionCount / 2 / levels;
    const rasterBase = n * levels;
    const { regions, poses } = await readRegions(culler, culler.counts, rasterBase);
    // per slot its level and whether the raster's
    const gpu = new Map<number, { level: number; raster: boolean }>();
    for (let region = 0; region < regions.length; ++region) {
      const raster = region >= rasterBase;
      // a raster region by its stage row too (`rasterBase` plus the row)
      const level = raster ? (region - rasterBase) % levels : region % levels;
      for (const k of regions[region]) {
        const index = poses[k * PagedPoseWords + 6];
        const slot = store.records[(index >> StorePageBits) * PageRecordWords + 7] + (index & (StorePageSize - 1));
        gpu.set(slot, { level, raster });
      }
    }
    // the CPU's: at level 1 by its spread distance, the raster's by its size at its own nearest distance (not below
    // the level's least over its factor); within a hair undecided
    let nearer = 0;
    let checked = 0;
    for (const block of store.blockList) {
      const composed = store.compose(block);
      for (let i = 0; i < composed.slots.length; ++i) {
        const pose = composed.poses.subarray(i * 8, i * 8 + 8);
        const m = composed.members[i];
        // its particle from its composed pose (p = t + s R c), as above
        const c = Vec3.create(store.pool.centers[m * 3], store.pool.centers[m * 3 + 1], store.pool.centers[m * 3 + 2]);
        const p = Vec3.transformQuat(Vec3(), c, Quat.create(pose[4], pose[5], pose[6], pose[7]));
        Vec3.scaleAndAdd(p, Vec3.create(pose[0], pose[1], pose[2]), p, pose[3]);
        const radius = reaches[m] * pose[3];
        const depth = Vec3.dot(view.cameraPlane.normal, p) + view.cameraPlane.constant;
        const f = getLevelSpread(p[0], p[1], p[2]);
        const got = gpu.get(composed.slots[i]);
        const cellEdge = [...p].some((v) => Math.abs(v * 8 - Math.round(v * 8)) < 1e-2);
        if (!got || cellEdge || depth * f < 200 + 1e-2) continue;
        expect(got.level).toBe(1);
        const d = Math.max(depth - radius, 200 / f);
        const size = 1 * raster.scale - raster.radius * Math.sqrt(d * d - 1);
        if (Math.abs(size) < 1e-1) continue;
        expect(got.raster, `slot ${composed.slots[i]} at ${depth}`).toBe(size <= 0);
        checked++;
        if (depth - radius < 180 && depth >= 200 / 1.25) nearer++;
      }
    }
    // some at level 1 nearer than the raster's distance: the impostors', where the level's least distance would say
    // the raster's
    expect(nearer).toBeGreaterThan(0);
    expect(checked).toBeGreaterThan(100);
    expect(graphics.takeErrors?.() ?? []).toEqual([]);
    culler.destroy();
  }, 120_000);

  it("tests the raster's near plane by the camera's own plane where the levels' is frozen: every sphere drawn", async () => {
    const graphics = plugin.canvas3d!.graphics;
    const store = new ParticlePageStore();
    // a line of particles along the view from 1 to 40 Å deep
    const list = createList(400, () => 1, false);
    const xyz = list.coordinates as Float32Array;
    for (let i = 0; i < list.count; ++i) xyz.set([(i % 7) * 0.1, (i % 5) * 0.1, -1 - i * 0.1], i * 3);
    store.add(1, list, 0, placement);
    const reaches = [2, 3, 1.5, 4];
    const culler = createPagedCuller(graphics.compute!, graphics.resources, FullRooms);
    culler.sync(store, store.takeChanges(), reaches);
    const memberCount = store.pool.centers.length / 3;
    culler.setRasterRows(new Float32Array(memberCount * 4).fill(1));
    // the camera at the origin; the levels frozen at a view 5 Å behind it (a step along the view): every sphere the
    // raster's size (any radius) but those reaching within its near plane by the camera's own
    const own = createView(Vec3.create(0, 0, 0), Vec3.create(0, 0, -200), 4, 400);
    const ownPlane = own.cameraPlane;
    const frozen = Plane3D.create(Vec3.create(0, 0, -1), 5);
    const raster = { radius: 1e9, scale: 1000, near: 4, ortho: false, plane: ownPlane };
    const view = { ...own, cameraPlane: frozen, rasterRegions: true, raster };
    const v = culler.frameVersion;
    culler.cull(view);
    await readRegions(culler, culler.counts);
    if (await advancedIfAny(culler, v)) culler.cull(view);
    const levels = 2;
    const n = culler.regionCount / 2 / levels;
    const rasterBase = n * levels;
    const { regions, poses } = await readRegions(culler, culler.counts, rasterBase);
    const gpu = new Map<number, boolean>();
    for (let region = 0; region < regions.length; ++region) {
      for (const k of regions[region]) {
        const index = poses[k * PagedPoseWords + 6];
        const slot = store.records[(index >> StorePageBits) * PageRecordWords + 7] + (index & (StorePageSize - 1));
        expect(gpu.has(slot)).toBe(false);
        gpu.set(slot, region >= rasterBase);
      }
    }
    let near = 0;
    let rastered = 0;
    for (const block of store.blockList) {
      const composed = store.compose(block);
      for (let i = 0; i < composed.slots.length; ++i) {
        const pose = composed.poses.subarray(i * 8, i * 8 + 8);
        const m = composed.members[i];
        const c = Vec3.create(store.pool.centers[m * 3], store.pool.centers[m * 3 + 1], store.pool.centers[m * 3 + 2]);
        const p = Vec3.transformQuat(Vec3(), c, Quat.create(pose[4], pose[5], pose[6], pose[7]));
        Vec3.scaleAndAdd(p, Vec3.create(pose[0], pose[1], pose[2]), p, pose[3]);
        const radius = reaches[m] * pose[3];
        // in the frustum whole and past the near plane by a hair: drawn; by the raster where in front of its near
        // plane by the camera's own (its largest sphere 1), else by the impostors
        let inside = true;
        for (let k = 0; k < 6; ++k) {
          const plane = own.frustum[k as 0];
          if (Vec3.dot(plane.normal, p) + plane.constant < radius + 1e-2) inside = false;
        }
        if (!inside) continue;
        const slot = composed.slots[i];
        expect(gpu.has(slot), `slot ${slot}`).toBe(true);
        const margin = Plane3D.distanceToPoint(ownPlane, p) - radius - 1 - raster.near;
        if (Math.abs(margin) < 1e-2) continue;
        expect(gpu.get(slot), `slot ${slot} at ${p[2]}`).toBe(margin > 0);
        if (margin <= 0) near++;
        else rastered++;
      }
    }
    // some within the near plane by the camera's own (past it by the frozen one), some by the raster
    expect(near).toBeGreaterThan(0);
    expect(rastered).toBeGreaterThan(0);
    expect(graphics.takeErrors?.() ?? []).toEqual([]);
    culler.destroy();
  }, 120_000);

  it('culls by a pyramid: the occluded marked, the second phase finding those it shows', async () => {
    const graphics = plugin.canvas3d!.graphics;
    const compute = graphics.compute!;
    const store = new ParticlePageStore();
    store.add(
      1,
      createList(20_000, (i) => (i % 2 ? 1 : 3), true),
      0,
      placement,
    );
    const culler = createPagedCuller(compute, graphics.resources, FullRooms);
    culler.sync(store, store.takeChanges(), [2, 3, 1.5, 4]);
    const eye = Vec3.create(30, 40, 250);
    const target = Vec3.create(50, 50, 40);
    const view = createView(eye, target);
    const total = async (counts: StorageBuffer) => {
      let n = 0;
      for (const c of new Uint32Array(await counts.readAsync(0, culler.regionCount * 4))) n += c;
      return n;
    };
    /** a pyramid of one texel of `depth` (reversed: 1 at the near plane) over a viewport of a pixel */
    const pyramidOf = (depth: number, from = eye, to = target, t = 0.08): OcclusionPyramid => {
      const texture = graphics.resources.texture('image-float32', 'r', 'float', 'nearest');
      texture.load({ array: Float32Array.of(depth), width: 1, height: 1 });
      const viewMatrix = Mat4.lookAt(Mat4(), from, to, Vec3.create(0, 1, 0));
      return {
        texture,
        levelCount: 1,
        minLevel: 0,
        width: 1,
        height: 1,
        view: viewMatrix,
        projection: Mat4.perspective(Mat4(), -t, t, t, -t, 1, 400),
        near: 1,
        far: 400,
        version: 1,
        now: 0,
        of: 0,
        isSettled: false,
      } as OcclusionPyramid;
    };
    culler.cull(view);
    const visible = await total(culler.counts);
    expect(visible).toBeGreaterThan(100);
    // all at the near plane: a sphere in the view behind it (one reaching past the view's edge not tested: kept)
    culler.cull(view, pyramidOf(1));
    const unoccluded = await total(culler.counts);
    expect(unoccluded).toBeLessThan(visible - 500);
    // the second phase against a pyramid at the far plane: those the first occluded, all in sight
    expect(culler.cullSecond(pyramidOf(0))).toBe(true);
    expect(await total(culler.secondCounts)).toBe(visible - unoccluded);
    // none again without a cull of a pyramid
    expect(culler.cullSecond(pyramidOf(0))).toBe(false);

    // occlusion bits for one selected entry at first: the others not tested against the pyramid (drawn in the first
    // phase, none in the second), the count read back, the bits grown, a cull again; then as with bits for all
    const small = createPagedCuller(compute, graphics.resources, { ...FullRooms, occlusionInitialEntries: 1 });
    small.sync(store, { written: [], released: [], grown: false }, [2, 3, 1.5, 4]);
    small.cull(view, pyramidOf(1));
    const first = await total(small.counts);
    expect(first).toBeGreaterThan(unoccluded);
    expect(first).toBeLessThan(visible);
    expect(small.cullSecond(pyramidOf(0))).toBe(true);
    expect(await total(small.secondCounts)).toBe(visible - first);
    expect(await advancedPast(small, 0)).toBe(true);
    expect(small.frameVersion).toBe(1);
    small.cull(view, pyramidOf(1));
    expect(await total(small.counts)).toBe(unoccluded);
    expect(small.cullSecond(pyramidOf(0))).toBe(true);
    expect(await total(small.secondCounts)).toBe(visible - unoccluded);
    small.destroy();

    // regions of the least room (512 a region): each phase's laid out again in the frame, every instance written once
    // over the two and the first's slots kept
    for (const relayoutSlots of [undefined, 0]) {
      const least = createPagedCuller(compute, graphics.resources, { regionRoomShare: 1e-6, relayoutSlots });
      least.sync(store, { written: [], released: [], grown: false }, [2, 3, 1.5, 4]);
      least.cull(view, pyramidOf(1));
      const before = await readRegions(least, least.counts);
      expect(least.cullSecond(pyramidOf(0))).toBe(true);
      const after = await readRegions(least, least.counts);
      const second = await readRegions(least, least.secondCounts);
      expect(after.regions).toEqual(before.regions);
      const slots = [...after.regions, ...second.regions].flat();
      expect(new Set(slots).size).toBe(slots.length);
      if (relayoutSlots === 0) expect(slots.length).toBeLessThan(visible);
      else expect(slots.length).toBe(visible);
      least.destroy();
    }
    // so too without levels, whatever the phases' shares: half the copies nearer than the pyramid's depth, or fewer
    const one = new ParticlePageStore();
    one.add(
      1,
      createList(20_000, () => 1, true),
      0,
      placement,
    );
    const shares: number[] = [];
    // every copy in view
    const above = Vec3.create(50, 50, 280);
    const at = Vec3.create(50, 50, 45);
    const flat = { ...createView(above, at, 1.2), levelCount: 0 };
    const changes = { ...one.takeChanges(), grown: true };
    const whole = createPagedCuller(compute, graphics.resources, FullRooms);
    whole.sync(one, changes, [2]);
    whole.cull(flat);
    const all = (await readRegions(whole, whole.counts)).total;
    expect(all).toBe(20_000);
    whole.destroy();
    for (const z of [195, 210, 225, 240, 255]) {
      const least = createPagedCuller(compute, graphics.resources, { regionRoomShare: 1e-6 });
      least.sync(one, changes, [2]);
      least.cull(flat, pyramidOf((400 - z) / (z * 399), above, at, 1.2));
      const before = await readRegions(least, least.counts);
      expect(least.cullSecond(pyramidOf(0, above, at, 1.2))).toBe(true);
      const second = await readRegions(least, least.secondCounts);
      const slots = [...before.regions, ...second.regions].flat();
      expect(new Set(slots).size).toBe(slots.length);
      expect(slots.length).toBe(all);
      shares.push(before.total / all);
      least.destroy();
    }
    expect(shares.some((s) => s > 0.3 && s < 0.7)).toBe(true);

    // no second phase to follow (Hi-Z's two phases off, a stereo eye): the first's count read where it culled, the
    // bits grown, a cull again; then as with bits for all, its occluded left out
    const single = createPagedCuller(compute, graphics.resources, { ...FullRooms, occlusionInitialEntries: 1 });
    single.sync(store, { written: [], released: [], grown: false }, [2, 3, 1.5, 4]);
    single.cull({ ...view, secondPhase: false }, pyramidOf(1));
    expect(await total(single.counts)).toBe(first);
    expect(single.cullSecond(pyramidOf(0))).toBe(false);
    expect(await advancedPast(single, 0)).toBe(true);
    single.cull({ ...view, secondPhase: false }, pyramidOf(1));
    expect(await total(single.counts)).toBe(unoccluded);
    single.destroy();

    // a second phase to follow that does not run (no pyramid of the frame): the first's count read at its end
    const dropped = createPagedCuller(compute, graphics.resources, { ...FullRooms, occlusionInitialEntries: 1 });
    dropped.sync(store, { written: [], released: [], grown: false }, [2, 3, 1.5, 4]);
    dropped.cull(view, pyramidOf(1));
    dropped.endFirst();
    expect(dropped.cullSecond(pyramidOf(0))).toBe(false);
    expect(await advancedPast(dropped, 0)).toBe(true);
    dropped.destroy();
    expect(graphics.takeErrors?.() ?? []).toEqual([]);
    culler.destroy();
  }, 120_000);

  it("culls the selected entries' groups that survive a test whole, their room grown where it held fewer", async () => {
    const graphics = plugin.canvas3d!.graphics;
    const store = new ParticlePageStore();
    // three pages: three selected entries
    store.add(
      1,
      createList(20_000, (i) => (i % 2 ? 1 : 3), true),
      0,
      placement,
    );
    const view = createView(Vec3.create(30, 40, 250), Vec3.create(50, 50, 40));
    const total = async (culler: ReturnType<typeof createPagedCuller>) => {
      let n = 0;
      for (const c of new Uint32Array(await culler.counts.readAsync(0, culler.regionCount * 4))) n += c;
      return n;
    };
    const full = createPagedCuller(graphics.compute!, graphics.resources, FullRooms);
    full.sync(store, store.takeChanges(), [2, 3, 1.5, 4]);
    full.cull(view);
    const visible = await total(full);
    expect(visible).toBeGreaterThan(100);
    // room for one entry's groups: the first's alone culled, the count read back, the room grown, a cull again asked
    // for; then every instance
    const small = createPagedCuller(graphics.compute!, graphics.resources, {
      ...FullRooms,
      survivorsInitialEntries: 1,
    });
    small.sync(store, { written: [], released: [], grown: false }, [2, 3, 1.5, 4]);
    small.cull(view);
    const first = await total(small);
    expect(first).toBeLessThan(visible);
    expect(await advancedPast(small, 0)).toBe(true);
    small.cull(view);
    expect(await total(small)).toBe(visible);
    small.destroy();
    full.destroy();
    expect(graphics.takeErrors?.() ?? []).toEqual([]);
  }, 120_000);

  it('leaves out a copy the pyramid hides whole, the second phase adding it where the frame shows it', async () => {
    const graphics = plugin.canvas3d!.graphics;
    const store = new ParticlePageStore();
    store.add(
      -1,
      createList(300, (i) => (i < 150 ? 1 : 3), true),
      0,
      placement,
      undefined,
      true,
    );
    // three copies one behind the other, their bounds known (a copy tested whole)
    const center = Vec3.create(50, 50, 40);
    const poses = new Float32Array(3 * CopyPoseFloats);
    for (let k = 0; k < 3; ++k) writeCopyPose(poses, k * 8, Vec3.create(0, 0, -60 * k), Quat.identity(), center);
    store.setCopies(-1, { tops: Int32Array.of(5, 6, 7), poses, center, spacing: 5, radius: 100 });
    const culler = createPagedCuller(graphics.compute!, graphics.resources, FullRooms);
    culler.sync(store, store.takeChanges(), [2, 3, 1.5, 4]);
    // a wide view (each copy's sphere within it: a sphere past its edge not tested against the pyramid)
    const eye = Vec3.create(50, 50, 250);
    const target = Vec3.create(50, 50, 0);
    const t = 1;
    const view = createView(eye, target, t);
    /** a pyramid of one texel of `depth` (reversed: 1 at the near plane) over a viewport of a pixel */
    const pyramidOf = (depth: number): OcclusionPyramid => {
      const texture = graphics.resources.texture('image-float32', 'r', 'float', 'nearest');
      texture.load({ array: Float32Array.of(depth), width: 1, height: 1 });
      return {
        texture,
        levelCount: 1,
        minLevel: 0,
        width: 1,
        height: 1,
        view: Mat4.lookAt(Mat4(), eye, target, Vec3.create(0, 1, 0)),
        projection: Mat4.perspective(Mat4(), -t, t, t, -t, 1, 400),
        near: 1,
        far: 400,
        version: 1,
        now: 0,
        of: 0,
        isSettled: false,
      } as OcclusionPyramid;
    };
    const total = async (counts: StorageBuffer) => {
      let n = 0;
      for (const c of new Uint32Array(await counts.readAsync(0, culler.regionCount * 4))) n += c;
      return n;
    };
    const copies = async () => new Set((await culler.readSelectedEntries()).map((e) => e.copy));
    culler.cull(view);
    const visible = await total(culler.counts);
    expect(visible).toBeGreaterThan(300);
    expect([...(await copies())].sort()).toEqual([0, 1, 2]);
    // all at the near plane: every copy hidden whole, none of its entries culled (none drawn)
    culler.cull(view, pyramidOf(1));
    expect(await copies()).toEqual(new Set());
    expect(await total(culler.counts)).toBe(0);
    // the second phase against a pyramid at the far plane: the copies added after the first's entries, all drawn
    expect(culler.cullSecond(pyramidOf(0))).toBe(true);
    expect([...(await copies())].sort()).toEqual([0, 1, 2]);
    expect(await total(culler.secondCounts)).toBe(visible);
    expect(graphics.takeErrors?.() ?? []).toEqual([]);
    culler.destroy();
  }, 120_000);

  it(
    'culls what clip objects clip whole and writes the ghost of what they reach into its regions, by pixel and by instance',
    { tags: ['medium'] },
    async () => {
      const graphics = plugin.canvas3d!.graphics;
      const compute = graphics.compute!;
      const store = new ParticlePageStore();
      store.add(
        1,
        createList(20_000, (i) => (i % 2 ? 1 : 3), true),
        0,
        placement,
      );
      const reaches = [2, 3, 1.5, 4];
      const culler = createPagedCuller(compute, graphics.resources, FullRooms);
      culler.sync(store, store.takeChanges(), reaches);
      const view = { ...createView(Vec3.create(30, 40, 250), Vec3.create(50, 50, 40)), ghost: true };
      // a tilted plane through the view's target
      const clip = Clip.getClip({
        variant: 'pixel',
        objects: [
          {
            type: 'plane',
            invert: false,
            position: Vec3.create(50, 50, 40),
            rotation: { axis: Vec3.create(0, 1, 0.4), angle: 60 },
            scale: Vec3.create(1, 1, 1),
            transform: Mat4.identity(),
          },
        ],
      });
      const data = new Float32Array(ClipStorageVec4s * 4);
      packStorageClipObjects(
        {
          dClipObjects: ValueCell.create(true),
          dClipVariant: ValueCell.create('pixel'),
          dClipping: ValueCell.create(false),
          uClipObjectCount: ValueCell.create(1),
          uClipObjectFrame: ValueCell.create(clip.objects.frame),
          uClipObjectShape: ValueCell.create(clip.objects.shape),
        },
        data,
      );

      /** the slots in the levels' regions and in the ghost's, from the poses' store indices */
      const cullSlots = async () => {
        culler.cull(view);
        const ghostBase = culler.memberCount * view.levelCount;
        expect(culler.regionCount).toBe(ghostBase + 2 * culler.memberCount);
        const { regions, poses } = await readRegions(culler, culler.counts);
        const levels = new Set<number>();
        const ghost = new Set<number>();
        for (let region = 0; region < regions.length; ++region) {
          const into = region < ghostBase ? levels : ghost;
          for (const k of regions[region]) {
            const index = poses[k * PagedPoseWords + 6];
            const page = index >> StorePageBits;
            const slot = store.records[page * PageRecordWords + 7] + (index & (StorePageSize - 1));
            expect(into.has(slot)).toBe(false);
            into.add(slot);
          }
        }
        return { levels, ghost };
      };

      /**
       * the CPU's, as the kernel classifies (`Clip.classifySphere`, a center clipped where it is `Some` at no radius):
       * per slot whether it is drawn at a level and whether the ghost's; within a hair of a plane or the clip plane
       * undecided
       */
      const expected = (instance: boolean, clipped: boolean) => {
        const levels = new Set<number>();
        const ghost = new Set<number>();
        const undecided = new Set<number>();
        const p = Vec3();
        const c = Vec3();
        const sphere = Sphere3D();
        const classOf = (r: number) => {
          Sphere3D.set(sphere, p, r);
          return Clip.classifySphere(clip.objects, sphere);
        };
        for (const block of store.blockList) {
          const composed = store.compose(block);
          for (let i = 0; i < composed.slots.length; ++i) {
            const m = composed.members[i];
            const pose = composed.poses.subarray(i * 8, i * 8 + 8);
            const q = Quat.create(pose[4], pose[5], pose[6], pose[7]);
            Vec3.set(c, store.pool.centers[m * 3], store.pool.centers[m * 3 + 1], store.pool.centers[m * 3 + 2]);
            Vec3.transformQuat(p, c, q);
            Vec3.scaleAndAdd(p, Vec3.create(pose[0], pose[1], pose[2]), p, pose[3]);
            const r = reaches[m] * pose[3];
            const slot = composed.slots[i];
            let inside = true;
            let margin = Infinity;
            for (let k = 0; k < 6; ++k) {
              const plane = view.frustum[k as 0];
              const dist = Vec3.dot(plane.normal, p) + plane.constant + r;
              margin = Math.min(margin, Math.abs(dist));
              if (dist < 0) inside = false;
            }
            const near =
              margin < 1e-2 ||
              (clipped && (classOf(r + 1e-2) !== classOf(Math.max(0, r - 1e-2)) || classOf(1e-2) === 1));
            if (near) {
              undecided.add(slot);
              continue;
            }
            if (!inside) continue;
            const sphereClass = clipped ? classOf(r) : 0;
            const centerClipped = instance && clipped && classOf(0) !== 0;
            if (sphereClass !== 2 && !centerClipped) levels.add(slot);
            if ((!clipped || sphereClass !== 0) && (!instance || centerClipped)) ghost.add(slot);
          }
        }
        return { levels, ghost, undecided };
      };
      const check = async (instance: boolean, clipped: boolean) => {
        const gpu = await cullSlots();
        const cpu = expected(instance, clipped);
        for (const [name, g, c] of [
          ['levels', gpu.levels, cpu.levels],
          ['ghost', gpu.ghost, cpu.ghost],
        ] as const) {
          for (const slot of c) expect(g.has(slot), `${name} ${slot}`).toBe(true);
          for (const slot of g) expect(c.has(slot) || cpu.undecided.has(slot), `${name} ${slot}`).toBe(true);
        }
        return gpu;
      };

      // no clip objects: the ghost's every instance in view
      const none = await check(false, false);
      expect(none.ghost.size).toBe(none.levels.size);
      culler.setClip({ data, count: 1, instance: false });
      const pixel = await check(false, true);
      expect(pixel.levels.size).toBeLessThan(none.levels.size - 100);
      expect(pixel.ghost.size).toBeGreaterThan(100);
      expect(pixel.ghost.size).toBeLessThan(none.ghost.size - 100);
      culler.setClip({ data, count: 1, instance: true });
      const instance = await check(true, true);
      expect(instance.levels.size).toBeLessThan(pixel.levels.size);
      expect(instance.ghost.size).toBeLessThan(pixel.ghost.size);
      expect(instance.ghost.size).toBeGreaterThan(100);
      // kept through the tables written whole (their sections grown: the store's pages past its capacity)
      const capacity = store.pageCapacity;
      store.add(
        2,
        createList(130_000, () => 1, true),
        20_000,
        placement,
      );
      expect(store.pageCapacity).toBeGreaterThan(capacity);
      culler.sync(store, store.takeChanges(), reaches);
      await check(true, true);
      expect(graphics.takeErrors?.() ?? []).toEqual([]);
      culler.destroy();
    },
    120_000,
  );

  it("keeps its poses and indices within the device's buffer limit: the particles past the poses' room not drawn", async () => {
    const graphics = plugin.canvas3d!.graphics;
    // a limit the store's values fit (its 3 pages' positions and members, 10 B a particle), not its 20k instances' poses
    // (32 B each); not a multiple of 16, as the devices' (2^31 - 4)
    const limit = 20_000 * 10 + 4;
    const compute = Object.create(graphics.compute!, { maxStorageBufferSize: { value: limit } });
    const store = new ParticlePageStore();
    const list = createList(20_000, (i) => (i % 2 ? 1 : 3), true);
    store.add(1, { ...list, rotations: undefined }, 0, placement);
    const culler = createPagedCuller(compute, graphics.resources, FullRooms);
    culler.sync(store, store.takeChanges(), [2, 3, 1.5, 4]);
    // a view of many of them (the far plane at 400)
    const view = createView(Vec3.create(50, 50, 395), Vec3.create(50, 50, 0));
    culler.cull(view);
    expect(culler.poses.byteLength).toBeLessThanOrEqual(limit);
    expect(culler.indices.byteLength).toBeLessThanOrEqual(limit);
    // the pages with poses drawn (some), those past the poses' room not: fewer than the instances
    const room = Math.floor(limit / (PagedPoseWords * 4));
    const { regions, poses, total } = await readRegions(culler, culler.counts);
    expect(total).toBeGreaterThan(100);
    expect(total).toBeLessThanOrEqual(room);
    // every slot written a pose of the store's: a store index of its pages
    const pages = new Set(store.getBlock(1)!.pages);
    for (const slots of regions) {
      for (const k of slots) {
        expect(k).toBeLessThan(room);
        expect(pages.has(poses[k * PagedPoseWords + 6] >> StorePageBits), `pose ${k}`).toBe(true);
      }
    }
    expect(graphics.takeErrors?.() ?? []).toEqual([]);
    culler.destroy();
  }, 120_000);

  it("grows its poses' buffer to the device's limit, not past it (a growth's half again capped, its size rounded)", async () => {
    const graphics = plugin.canvas3d!.graphics;
    // not a multiple of 16, as the devices' (2^31 - 4): a growth capped at it, rounded up to 16, past it
    const limit = 4 * 8192 * 8 + 4;
    const compute = Object.create(graphics.compute!, { maxStorageBufferSize: { value: limit } });
    const poseBytes = PagedPoseWords * 4;
    // a pose slot an instance: about 80% of the limit, then 85%
    const first = Math.floor((0.8 * limit) / poseBytes);
    const second = Math.floor((0.85 * limit) / poseBytes) - first;
    const store = new ParticlePageStore();
    store.add(
      1,
      createList(first, (i) => (i % 2 ? 1 : 3), true),
      0,
      placement,
    );
    const culler = createPagedCuller(compute, graphics.resources, FullRooms);
    culler.sync(store, store.takeChanges(), [2, 3, 1.5, 4]);
    const view = createView(Vec3.create(50, 50, 395), Vec3.create(50, 50, 0));
    culler.cull(view);
    const before = culler.poses.byteLength;
    store.add(
      2,
      createList(second, (i) => (i % 2 ? 1 : 3), true),
      10_000,
      placement,
    );
    culler.sync(store, store.takeChanges(), [2, 3, 1.5, 4]);
    culler.cull(view);
    // grown, to the limit at most
    expect(culler.poses.byteLength).toBeGreaterThan(before);
    expect(culler.poses.byteLength).toBeLessThanOrEqual(limit);
    expect(graphics.takeErrors?.() ?? []).toEqual([]);
    culler.destroy();
  }, 120_000);
  it('keeps its data version where a sync changed nothing it reads (the markers alone), else advances it', async () => {
    const graphics = plugin.canvas3d!.graphics;
    const store = new ParticlePageStore();
    store.add(
      1,
      createList(100, (i) => (i % 2 ? 1 : 3), true),
      0,
      placement,
    );
    const { merged, members, markers, setChanges } = createPagedMerged(store);
    const culler = createPagedMergedCuller(graphics.compute!, graphics.resources, merged, members, false);
    culler.sync();
    const synced = culler.dataVersion;
    // a marker set (a hover): the frame's cull stands, the marking pass drawing its lists
    markers.ref.value.array[3] = 1;
    ValueCell.update(markers, markers.ref.value);
    culler.sync();
    expect(culler.dataVersion).toBe(synced);
    // a tile added: what it culls changed
    store.add(
      2,
      createList(50, (i) => (i % 2 ? 3 : 1), true),
      100,
      placement,
    );
    setChanges(store.takeChanges());
    culler.sync();
    expect(culler.dataVersion).toBeGreaterThan(synced);
    // a member's geometry replaced alone (another target's, its reach with it): no page written, culled again
    const added = culler.dataVersion;
    setChanges({ ...noChanges(), members: new Set([1]) });
    culler.sync();
    expect(culler.dataVersion).toBeGreaterThan(added);
    culler.destroy();
  }, 120_000);
  it("reads no draw records of a still view once destroyed: its second phase's read not issued", async () => {
    const graphics = plugin.canvas3d!.graphics;
    const compute = graphics.compute!;
    graphics.takeErrors?.();
    const store = new ParticlePageStore();
    store.add(
      1,
      createList(2000, (i) => (i % 2 ? 1 : 3), true),
      0,
      placement,
    );
    // the buffers' reads after their destruction recorded (the second phase's grown at its first dispatch)
    const late: string[] = [];
    const createBuffer = compute.createBuffer.bind(compute);
    const spy = vi.spyOn(compute, 'createBuffer').mockImplementation((bytes, label) => {
      const buffer = createBuffer(bytes, label);
      let destroyed = false;
      const { readAsync, destroy } = buffer;
      return Object.assign(buffer, {
        readAsync: (...a: Parameters<StorageBuffer['readAsync']>) => {
          if (destroyed) late.push(label ?? '');
          return readAsync(...a);
        },
        destroy: () => {
          destroyed = true;
          destroy();
        },
      });
    });
    const { merged, members } = createPagedMerged(store);
    const culler = createPagedMergedCuller(compute, graphics.resources, merged, members, false);
    culler.sync();
    const eye = Vec3.create(30, 40, 250);
    const target = Vec3.create(50, 50, 40);
    const { frustum, cameraPlane } = createView(eye, target);
    // a pyramid of one texel at the far plane (reversed depth): nothing occluded
    const texture = graphics.resources.texture('image-float32', 'r', 'float', 'nearest');
    texture.load({ array: Float32Array.of(0), width: 1, height: 1 });
    const pyramid = {
      texture,
      levelCount: 1,
      minLevel: 0,
      width: 1,
      height: 1,
      view: Mat4.lookAt(Mat4(), eye, target, Vec3.create(0, 1, 0)),
      projection: Mat4.perspective(Mat4(), -0.08, 0.08, 0.08, -0.08, 1, 400),
      near: 1,
      far: 400,
      version: 1,
      now: 0,
      of: 0,
      isSettled: false,
    } as OcclusionPyramid;
    const lod: LodView = { ...LodView(), version: 2 };
    const dispatch = () => culler.dispatch(cameraPlane, frustum, lod, pyramid, undefined, undefined, false, true);
    // its kernels compiled in the background
    await until(dispatch);
    expect(culler.dispatchSecond(pyramid)).toBe(true);
    const levels = [{ uniforms: [] }] as unknown as MultiDrawBaseData[];
    expect(culler.getLists(levels).length).toBe(2);
    // the same view again: its records read back (both phases'), destroyed before the first read lands
    dispatch();
    culler.destroy();
    await landed();
    await graphics.resources.pending.whenReady();
    spy.mockRestore();
    expect(late).toEqual([]);
    expect(graphics.takeErrors?.() ?? []).toEqual([]);
  }, 120_000);
  it("grows its values by what was there: the pages synced before read theirs still, a member a particle's too", async () => {
    const graphics = plugin.canvas3d!.graphics;
    const store = new ParticlePageStore();
    const reaches = [2, 3, 1.5, 4];
    const culler = createPagedCuller(graphics.compute!, graphics.resources, { ...FullRooms, wantsReadMs: 0 });
    // alternating targets: a member a particle; then in runs, each its scale
    const view = createView(Vec3.create(50, 50, 300), Vec3.create(50, 50, 40), 1.2);
    const targets = [(i: number) => [1, 2, 3][i % 3], (i: number) => 1 + (Math.floor(i / 250) % 3)];
    for (let k = 0; k < 4; ++k) {
      const list = createList(1000, targets[k % 2], true);
      store.add(k, { ...list, scale: 1 + k }, 1000 * k, { ...placement, scaleByRadius: undefined });
      expect(store.members[store.getBlock(k)!.pages[0]]!.runCount).toBe(k % 2 ? 4 : 0);
      culler.sync(store, store.takeChanges(), reaches);
      culler.cull(view);
      // every instance in its member's region, the earlier pages' as before
      const { regions, poses, total } = await readRegions(culler, culler.counts);
      expect(total).toBe(1000 * (k + 1));
      const words = new Uint32Array(poses.buffer);
      let at = 0;
      for (const block of store.blockList) {
        const { count, largest } = compareComposed(store, block, { regions, poses: words });
        expect(count).toBe(1000);
        expect(largest).toBeLessThan(1e-3);
        at += count;
      }
      expect(at).toBe(total);
      for (let region = 0; region < regions.length; ++region) {
        for (const slot of regions[region]) expect(words[slot * PagedPoseWords + 7]).toBe(Math.floor(region / 2));
      }
    }
    expect(graphics.takeErrors?.() ?? []).toEqual([]);
    culler.destroy();
  }, 120_000);

  it('makes room for the poses of a list given whole at once, with room to spare where few come after', async () => {
    const graphics = plugin.canvas3d!.graphics;
    const store = new ParticlePageStore();
    const reaches = [2, 3, 1.5, 4];
    const culler = createPagedCuller(graphics.compute!, graphics.resources, FullRooms);
    const count = 5 * StorePageSize + 100;
    const target = (i: number) => [1, 2, 3][i % 3];
    const slots = () => culler.poses.byteLength / (PagedPoseWords * 4);
    store.add(1, createList(count, target, true), 0, placement);
    culler.sync(store, store.takeChanges(), reaches);
    // the poses held and no more (grown a page at a time: 6.75 pages of room)
    expect(slots()).toBeGreaterThanOrEqual(count);
    expect(slots()).toBeLessThan(count + 100);
    const view = createView(Vec3.create(50, 50, 300), Vec3.create(50, 50, 40), 1.2);
    culler.cull(view);
    expect((await readRegions(culler, culler.counts)).total).toBe(count);

    store.add(2, createList(1000, target, true), count, placement);
    culler.sync(store, store.takeChanges(), reaches);
    expect(slots()).toBeGreaterThan(1.4 * count);
    culler.cull(view);
    const read = await readRegions(culler, culler.counts);
    expect(read.total).toBe(count + 1000);
    // those before with their poses: copied into the larger buffer
    const before = compareComposed(store, store.getBlock(1)!, read);
    expect(before.count).toBe(count);
    expect(before.largest).toBeLessThan(1e-3);

    // several pages at once again, each told twice (by two updates since the last sync): room for them once
    const more = 8 * StorePageSize;
    store.add(3, createList(more, target, true), count + 1000, placement);
    const changes = store.takeChanges();
    culler.sync(store, { ...changes, written: [...changes.written, ...changes.written] }, reaches);
    expect(slots()).toBeGreaterThanOrEqual(count + 1000 + more);
    expect(slots()).toBeLessThan(count + 1000 + more + 100);
    expect(graphics.takeErrors?.() ?? []).toEqual([]);
    culler.destroy();
  }, 120_000);

  it("lets the poses go that a larger front leaves no room for by the device's limit, the others and the frame's kept", async () => {
    const graphics = plugin.canvas3d!.graphics;
    const poseBytes = PagedPoseWords * 4;
    // three lists of 4,000, a template's 100 and its two copies' instances: 12,300 poses with a small front, not with
    // one of 20 kB (the values, past this limit, are held by the device's own)
    const limit = 12_400 * poseBytes + 4;
    const compute = Object.create(graphics.compute!, { maxStorageBufferSize: { value: limit } });
    const store = new ParticlePageStore();
    const target = (i: number) => (i % 2 ? 1 : 3);
    for (let k = 0; k < 3; ++k) store.add(k, createList(4000, target, true), k * 4000, placement);
    store.add(-1, createList(100, target, true), 0, placement, undefined, true);
    const center = Vec3.create(50, 50, 40);
    const copyPoses = new Float32Array(2 * CopyPoseFloats);
    writeCopyPose(copyPoses, 0, Vec3.create(0, 0, 0), Quat.identity(), center);
    writeCopyPose(copyPoses, 8, Vec3.create(20, 0, 0), Quat.identity(), center);
    store.setCopies(-1, { tops: Int32Array.of(5, 6), poses: copyPoses });
    const culler = createPagedCuller(compute, graphics.resources, FullRooms);
    const front = (words: number) => new Uint32Array(words).fill(7);
    culler.setPosesFront(front(400));
    culler.sync(store, store.takeChanges(), [2, 3, 1.5, 4]);
    const view = createView(Vec3.create(50, 50, 300), Vec3.create(50, 50, 40), 1.2);
    /** the instances of each list drawn and their poses' largest difference; the copies' instances drawn */
    const drawn = async (words: number) => {
      culler.cull(view);
      const read = await readRegions(culler, culler.counts);
      const lists = [0, 1, 2].map((k) => compareComposed(store, store.getBlock(k)!, read, words));
      let copies = 0;
      for (const region of read.regions) {
        for (const slot of region) if (read.poses[words + slot * PagedPoseWords + 7] >>> 16) copies += 1;
      }
      expect(Math.max(...lists.map((l) => l.largest))).toBeLessThan(1e-3);
      expect(read.poses[0]).toBe(7);
      expect(culler.poses.byteLength).toBeLessThanOrEqual(limit);
      return { lists: lists.map((l) => l.count), copies };
    };
    expect(await drawn(400)).toEqual({ lists: [4000, 4000, 4000], copies: 200 });

    culler.setPosesFront(front(5000));
    expect(await drawn(5000)).toEqual({ lists: [4000, 4000, 0], copies: 200 });
    // the list without slots tried again: it takes none of the copies'
    culler.sync(store, store.takeChanges(), [2, 3, 1.5, 4]);
    expect(await drawn(5000)).toEqual({ lists: [4000, 4000, 0], copies: 200 });
    expect(graphics.takeErrors?.() ?? []).toEqual([]);
    culler.destroy();
  }, 120_000);

  it('makes room once for pages the free slots between others are too small for', async () => {
    const graphics = plugin.canvas3d!.graphics;
    const { compute, made } = countPoses(graphics.compute!);
    const store = new ParticlePageStore();
    const target = (i: number) => [1, 2, 3][i % 3];
    for (let k = 0; k < 8; ++k) store.add(k, createList(5000, target, true), k * 5000, placement);
    const culler = createPagedCuller(compute, graphics.resources, FullRooms);
    const reaches = [2, 3, 1.5, 4];
    culler.sync(store, store.takeChanges(), reaches);
    expect(made).toHaveLength(1);

    // every other list let go (four holes of 5,000), three full pages and one that fits a hole added
    for (let k = 0; k < 8; k += 2) store.remove(k);
    const full = 3 * StorePageSize;
    store.add(8, createList(full, target, true), 40_000, placement);
    store.add(9, createList(4000, target, true), 40_000 + full, placement);
    culler.sync(store, store.takeChanges(), reaches);
    expect(made).toHaveLength(2);
    culler.cull(createView(Vec3.create(50, 50, 300), Vec3.create(50, 50, 40), 1.2));
    const read = await readRegions(culler, culler.counts);
    expect(read.total).toBe(4 * 5000 + full + 4000);
    for (const k of [1, 7, 8, 9]) {
      const { count, largest } = compareComposed(store, store.getBlock(k)!, read);
      expect(count, `list ${k}`).toBe(store.getBlock(k)!.count);
      expect(largest, `list ${k}`).toBeLessThan(1e-3);
    }
    expect(graphics.takeErrors?.() ?? []).toEqual([]);
    culler.destroy();
  }, 120_000);

  it("gives a list's pages their slots before the frame's: one buffer for both, a page added later drawn at the limit", async () => {
    const graphics = plugin.canvas3d!.graphics;
    const poseBytes = PagedPoseWords * 4;
    // a list of 4,000 and three copies of a template's 3,000 particles, 13,000 poses: more than the limit
    const limit = 10_000;
    const { compute, made } = countPoses(graphics.compute!, limit * poseBytes + 4);
    const store = new ParticlePageStore();
    const target = (i: number) => (i % 2 ? 1 : 3);
    store.add(0, createList(4000, target, true), 0, placement);
    store.add(-1, createList(3000, target, true), 0, placement, undefined, true);
    const center = Vec3.create(50, 50, 40);
    const copyPoses = new Float32Array(3 * CopyPoseFloats);
    for (let k = 0; k < 3; ++k) writeCopyPose(copyPoses, k * 8, Vec3.create(20 * k, 0, 0), Quat.identity(), center);
    store.setCopies(-1, { tops: Int32Array.of(5, 6, 7), poses: copyPoses });
    const culler = createPagedCuller(compute, graphics.resources, { ...FullRooms, frameInitialSlots: 100 });
    const reaches = [2, 3, 1.5, 4];
    culler.sync(store, store.takeChanges(), reaches);
    // the frame's slots none of a buffer before the list's
    expect(made).toEqual([(4000 + 100) * poseBytes]);
    const view = createView(Vec3.create(50, 50, 300), Vec3.create(50, 50, 40), 1.2);
    culler.cull(view);
    await readRegions(culler, culler.counts);
    // what the copies need: all the limit leaves
    expect(await advancedPast(culler, 0)).toBe(true);
    culler.cull(view);
    expect((await readRegions(culler, culler.counts)).total).toBe(limit);

    // a few more (no room to spare for lists to come, the copies' taken), then many
    for (const added of [1, 2]) {
      store.add(added, createList([100, 2000][added - 1], target, true), 4000 + added * 100, placement);
      culler.sync(store, store.takeChanges(), reaches);
      culler.cull(view);
      const read = await readRegions(culler, culler.counts);
      for (let k = 0; k <= added; ++k) {
        const { count, largest } = compareComposed(store, store.getBlock(k)!, read);
        expect(count, `list ${k}`).toBe(store.getBlock(k)!.count);
        expect(largest, `list ${k}`).toBeLessThan(1e-3);
      }
      // the copies' all the rest
      expect(read.total).toBe(limit);
      expect(culler.poses.byteLength).toBeLessThanOrEqual(limit * poseBytes + 4);
    }
    expect(graphics.takeErrors?.() ?? []).toEqual([]);
    culler.destroy();
  }, 120_000);

  it("draws the pages past the device's limit once others are let go, the same ones till then", async () => {
    const graphics = plugin.canvas3d!.graphics;
    // room for two lists of three
    const { compute } = countPoses(graphics.compute!, 10_000 * PagedPoseWords * 4 + 4);
    const store = new ParticlePageStore();
    const count = 4000;
    const add = (k: number) =>
      store.add(
        k,
        createList(count, (i) => (i % 2 ? 1 : 3), true),
        k * count,
        placement,
      );
    for (let k = 0; k < 3; ++k) add(k);
    const culler = createPagedCuller(compute, graphics.resources, FullRooms);
    const view = createView(Vec3.create(50, 50, 300), Vec3.create(50, 50, 40), 1.2);
    /** the instances of each list drawn, the poses `front` words into their buffer */
    const draw = async (front = 0) => {
      culler.sync(store, store.takeChanges(), [2, 3, 1.5, 4]);
      culler.cull(view);
      const read = await readRegions(culler, culler.counts);
      return [0, 1, 2].map((k) => {
        const block = store.getBlock(k);
        if (!block) return 0;
        const { count, largest } = compareComposed(store, block, read, front);
        expect(largest, `list ${k}`).toBeLessThan(1e-3);
        return count;
      });
    };
    expect(await draw()).toEqual([count, count, 0]);
    // posed again: the one without slots takes none of theirs
    for (const k of [0, 1]) {
      store.remove(k);
      add(k);
    }
    expect(await draw()).toEqual([count, count, 0]);
    store.remove(0);
    expect(await draw()).toEqual([0, count, count]);

    // a larger front leaves room for one, the other drawn again once there is, though the store changed nothing
    const front = new Uint32Array(5000 * PagedPoseWords);
    culler.setPosesFront(front);
    expect((await draw(front.length)).filter((n) => n > 0)).toEqual([count]);
    culler.setPosesFront(new Uint32Array(PagedPoseWords));
    expect(await draw(PagedPoseWords)).toEqual([0, count, count]);
    expect(graphics.takeErrors?.() ?? []).toEqual([]);
    culler.destroy();
  }, 120_000);

  it("stays within the device's limit as its front grows and a template's copies come", () => {
    const graphics = plugin.canvas3d!.graphics;
    const limit = 10_000 * PagedPoseWords * 4 + 4;
    // a slot less for a front a little larger, many for a larger one
    for (const words of [4, 800]) {
      const { compute } = countPoses(graphics.compute!, limit);
      const store = new ParticlePageStore();
      const target = (i: number) => (i % 2 ? 1 : 3);
      const culler = createPagedCuller(compute, graphics.resources, FullRooms);
      culler.setPosesFront(new Uint32Array(PagedPoseWords));
      const reaches = [2, 3, 1.5, 4];
      // more than there is room for, no copies
      for (let k = 0; k < 3; ++k) store.add(k, createList(4000, target, true), k * 4000, placement);
      culler.sync(store, store.takeChanges(), reaches);
      culler.setPosesFront(new Uint32Array(PagedPoseWords + words));
      store.add(-1, createList(3000, target, true), 0, placement, undefined, true);
      const poses = new Float32Array(CopyPoseFloats);
      writeCopyPose(poses, 0, Vec3(), Quat.identity(), Vec3.create(50, 50, 40));
      store.setCopies(-1, { tops: Int32Array.of(5), poses });
      culler.sync(store, store.takeChanges(), reaches);
      expect(culler.poses.byteLength, `a front of ${words} words more`).toBeLessThanOrEqual(limit);
      culler.destroy();
    }
    expect(graphics.takeErrors?.() ?? []).toEqual([]);
  });

  it("makes a list's poses' buffer once with its front, not again to put it before them", async () => {
    const graphics = plugin.canvas3d!.graphics;
    const store = new ParticlePageStore();
    const count = 20_000;
    store.add(
      1,
      createList(count, (i) => (i % 2 ? 1 : 3), true),
      0,
      placement,
    );
    const { merged, members } = createPagedMerged(store);
    const { compute, made } = countPoses(graphics.compute!);
    const culler = createPagedMergedCuller(compute, graphics.resources, merged, members, false);
    culler.sync();
    expect(made.filter((bytes) => bytes >= count * PagedPoseWords * 4)).toHaveLength(1);
    expect(graphics.takeErrors?.() ?? []).toEqual([]);
    culler.destroy();
  }, 120_000);

  it("culls a template's copies: a copy's instances its own, their poses composed into the frame's slots", async () => {
    const graphics = plugin.canvas3d!.graphics;
    const compute = graphics.compute!;
    const store = new ParticlePageStore();
    // leaves drawn as they are (target 2), a template of two targets (1, 3) placed by three copies, one turned
    store.add(
      0,
      createList(10, () => 2, true),
      0,
      placement,
    );
    store.add(
      -1,
      createList(300, (i) => (i < 150 ? 1 : 3), true),
      0,
      placement,
      undefined,
      true,
    );
    const turn = Quat.setAxisAngle(Quat(), Vec3.create(0, 0, 1), Math.PI / 2);
    const tops = Int32Array.of(5, 6, 7);
    const copyPoses = new Float32Array(3 * CopyPoseFloats);
    const center = Vec3.create(50, 50, 40);
    writeCopyPose(copyPoses, 0, Vec3.create(0, 0, 0), Quat.identity(), center);
    writeCopyPose(copyPoses, 8, Vec3.create(200, 0, 0), turn, center);
    writeCopyPose(copyPoses, 16, Vec3.create(0, 200, 0), Quat.identity(), center);
    store.setCopies(-1, { tops, poses: copyPoses });
    expect(store.pool.counts[store.pool.get(1)]).toBe(150 * 3);
    const reaches = [2, 3, 1.5, 4];
    const culler = createPagedCuller(compute, graphics.resources, FullRooms);
    culler.sync(store, store.takeChanges(), reaches);
    expect(culler.instanceTotal).toBe(10 + 300 * 3);

    /** the world point of each pose the regions hold (p = t + s R c), by member, and their count */
    const drawn = async () => {
      const { regions, poses } = await readRegions(culler, culler.counts);
      const words = new Uint32Array(poses.buffer);
      const floats = new Float32Array(poses.buffer);
      const out: Drawn[] = [];
      const levels = 2;
      for (let region = 0; region < store.pool.count * levels; ++region) {
        const m = Math.floor(region / levels);
        for (const slot of regions[region]) {
          const o = slot * PagedPoseWords;
          const q = Quat.create(...unpackSnorm(words[o + 4]), ...unpackSnorm(words[o + 5]));
          Quat.normalize(q, q);
          const c = Vec3.create(
            store.pool.centers[m * 3],
            store.pool.centers[m * 3 + 1],
            store.pool.centers[m * 3 + 2],
          );
          const p = Vec3.scaleAndAdd(
            Vec3(),
            Vec3.create(floats[o], floats[o + 1], floats[o + 2]),
            Vec3.transformQuat(c, c, q),
            floats[o + 3],
          );
          // the segment the member in the low 16 bits, a copy's instance its copy plus one above (none 0)
          expect(words[o + 7] & 0xffff).toBe(m);
          out.push({ m, p, copy: words[o + 7] >>> 16 });
        }
      }
      return out;
    };
    /**
     * the CPU's: the leaves' composed poses and the copies' (`composeCopies`), their points by member, a copy's its
     * copy plus one (tops 5, 6, 7 copies 0, 1, 2)
     */
    const expected = (inView: (p: Vec3) => boolean) => {
      const out: Drawn[] = [];
      const add = (poses: Float32Array, members: Int32Array, tops?: Int32Array) => {
        for (let i = 0; i < members.length; ++i) {
          const m = members[i];
          const q = Quat.create(poses[i * 8 + 4], poses[i * 8 + 5], poses[i * 8 + 6], poses[i * 8 + 7]);
          const c = Vec3.create(
            store.pool.centers[m * 3],
            store.pool.centers[m * 3 + 1],
            store.pool.centers[m * 3 + 2],
          );
          const p = Vec3.scaleAndAdd(
            Vec3(),
            Vec3.create(poses[i * 8], poses[i * 8 + 1], poses[i * 8 + 2]),
            Vec3.transformQuat(c, c, q),
            poses[i * 8 + 3],
          );
          if (inView(p)) out.push({ m, p, copy: tops ? tops[i] - 4 : 0 });
        }
      };
      const leaves = store.compose(store.getBlock(0)!);
      add(leaves.poses, leaves.members);
      const copies = store.composeCopies(-1);
      add(copies.poses, copies.members, copies.tops);
      return out;
    };
    /** each of `a` matched by one of `b` of its member and copy within 0.05 Å (the GPU's quaternions snorm16) */
    const matched = (a: Drawn[], b: Drawn[]) => {
      const used = new Set<number>();
      let n = 0;
      for (const x of a) {
        const k = b.findIndex(
          (y, i) => !used.has(i) && y.m === x.m && y.copy === x.copy && Vec3.distance(x.p, y.p) < 0.05,
        );
        if (k < 0) continue;
        used.add(k);
        n += 1;
      }
      return n;
    };

    // every copy in view
    culler.cull(createView(Vec3.create(130, 130, 300), Vec3.create(130, 130, 0), 1.2));
    const all = await drawn();
    expect(all.length).toBe(10 + 900);
    const ex = expected(() => true);
    expect(matched(ex, all)).toBe(910);
    // the first copy's alone in view (a narrow frustum about it): the others culled whole
    culler.cull(createView(Vec3.create(50, 50, 300), Vec3.create(50, 50, 40), 0.15));
    const one = await drawn();
    expect(one.length).toBeGreaterThan(50);
    expect(one.every(({ p }) => p[0] < 150 && p[1] < 150)).toBe(true);

    // the frame's slots by what a cull needs: a room of 100 at first, the copies' instances past it not drawn, the
    // cursor read back, a cull again and a draw asked for (pending work); not grown where a pyramid is to come (an
    // app's first frames: nothing occluded), grown where none is (Hi-Z off), the next cull's every instance
    const small = createPagedCuller(compute, graphics.resources, { ...FullRooms, frameInitialSlots: 100 });
    small.sync(store, { written: [], released: [], grown: false }, reaches);
    const wide = createView(Vec3.create(130, 130, 300), Vec3.create(130, 130, 0), 1.2);
    /** the culler's frame version advanced past `v` (its readback, not tracked itself, resolved) */
    const advanced = (v: number) => advancedPast(small, v);
    const tracked = graphics.resources.pending.trackedCount;
    small.cull({ ...wide, pyramidToCome: true });
    expect((await readRegions(small, small.counts)).total).toBe(10 + 100);
    expect(await advanced(0)).toBe(true);
    expect(graphics.resources.pending.trackedCount).toBeGreaterThan(tracked);
    // a pyramid still to come: the room of 100 again (not grown); then none to come (Hi-Z off): grown
    small.cull({ ...wide, pyramidToCome: true });
    expect((await readRegions(small, small.counts)).total).toBe(10 + 100);
    expect(await advanced(1)).toBe(true);
    small.cull(wide);
    expect((await readRegions(small, small.counts)).total).toBe(10 + 100);
    expect(await advanced(2)).toBe(true);
    small.cull(wide);
    expect((await readRegions(small, small.counts)).total).toBe(10 + 900);
    small.destroy();
    expect(graphics.takeErrors?.() ?? []).toEqual([]);
  }, 120_000);

  it("selects a template's copies near first", async () => {
    const graphics = plugin.canvas3d!.graphics;
    const store = new ParticlePageStore();
    store.add(
      -1,
      createList(300, (i) => (i < 150 ? 1 : 3), true),
      0,
      placement,
      undefined,
      true,
    );
    // three copies one behind the other along z
    const center = Vec3.create(50, 50, 40);
    const copyPoses = new Float32Array(3 * CopyPoseFloats);
    for (let k = 0; k < 3; ++k) {
      writeCopyPose(copyPoses, k * 8, Vec3.create(0, 0, -120 * k), Quat.identity(), center);
    }
    store.setCopies(-1, { tops: Int32Array.of(5, 6, 7), poses: copyPoses });
    const culler = createPagedCuller(graphics.compute!, graphics.resources, FullRooms);
    culler.sync(store, store.takeChanges(), [2, 3, 1.5, 4]);
    /** the copies of the selected entries of a cull of `view`, in their order */
    const orderOf = async (view: ReturnType<typeof createView>) => {
      culler.cull(view);
      // a copy's pages one after another: its runs
      return (await culler.readSelectedEntries()).map((e) => e.copy).filter((c, i, a) => i === 0 || c !== a[i - 1]);
    };
    // from +z the first copy nearest, from -z the last; the cull's workgroups by that order (where more than run at
    // once, as the isg cell's millions: the room the near copies')
    expect(await orderOf(createView(Vec3.create(50, 50, 200), Vec3.create(50, 50, 0), 1.2))).toEqual([0, 1, 2]);
    expect(await orderOf(createView(Vec3.create(50, 50, -300), Vec3.create(50, 50, 0), 1.2))).toEqual([2, 1, 0]);
    culler.destroy();
    expect(graphics.takeErrors?.() ?? []).toEqual([]);
  }, 120_000);

  it("grows the frame's slots within the device's limit what the persistent slots leave", async () => {
    const graphics = plugin.canvas3d!.graphics;
    const poseBytes = PagedPoseWords * 4;
    // the persistent slots (the leaves' 10, the template's 300) fit, and some of the copies' 900 instances: not all,
    // nor two copies' 600
    const limit = 700 * poseBytes + 4;
    const compute = Object.create(graphics.compute!, { maxStorageBufferSize: { value: limit } });
    const store = new ParticlePageStore();
    store.add(
      0,
      createList(10, () => 2, true),
      0,
      placement,
    );
    store.add(
      -1,
      createList(300, (i) => (i < 150 ? 1 : 3), true),
      0,
      placement,
      undefined,
      true,
    );
    const center = Vec3.create(50, 50, 40);
    const copyPoses = new Float32Array(3 * CopyPoseFloats);
    writeCopyPose(copyPoses, 0, Vec3.create(0, 0, 0), Quat.identity(), center);
    writeCopyPose(copyPoses, 8, Vec3.create(200, 0, 0), Quat.identity(), center);
    writeCopyPose(copyPoses, 16, Vec3.create(0, 200, 0), Quat.identity(), center);
    store.setCopies(-1, { tops: Int32Array.of(5, 6, 7), poses: copyPoses });
    const culler = createPagedCuller(compute, graphics.resources, { ...FullRooms, frameInitialSlots: 100 });
    culler.sync(store, store.takeChanges(), [2, 3, 1.5, 4]);
    const wide = createView(Vec3.create(130, 130, 300), Vec3.create(130, 130, 0), 1.2);
    // the room of 100 overflowed, grown to half again what the cull needed: capped by the limit
    culler.cull(wide);
    expect((await readRegions(culler, culler.counts)).total).toBe(10 + 100);
    expect(await advancedPast(culler, 0)).toBe(true);
    culler.cull(wide);
    expect(culler.poses.byteLength).toBeLessThanOrEqual(limit);
    const { total } = await readRegions(culler, culler.counts);
    expect(total).toBeGreaterThan(10 + 100);
    expect(total).toBeLessThan(10 + 900);
    // the room at its cap: overflowed again, no cull asked for past the one after the grown (a still view's frames
    // not culled again each)
    culler.cull(wide);
    await readRegions(culler, culler.counts);
    await landed();
    const version = culler.frameVersion;
    culler.cull(wide);
    await readRegions(culler, culler.counts);
    await landed();
    expect(culler.frameVersion).toBe(version);
    // at its cap a cull needing fewer than the last (two copies in view, not three: what a view's own pyramid does
    // after a zoom's first cull of another's) asks for another; the same again none
    const two = createView(Vec3.create(150, 50, 300), Vec3.create(150, 50, 0), 0.6);
    culler.cull(two);
    await readRegions(culler, culler.counts);
    expect(await advancedPast(culler, version)).toBe(true);
    culler.cull(two);
    await readRegions(culler, culler.counts);
    await landed();
    const settled = culler.frameVersion;
    culler.cull(two);
    await readRegions(culler, culler.counts);
    await landed();
    expect(culler.frameVersion).toBe(settled);

    // without a pyramid no entry is tested against the occlusion bits: their room of one entry no bar to growing
    const fewBits = createPagedCuller(compute, graphics.resources, {
      ...FullRooms,
      frameInitialSlots: 100,
      occlusionInitialEntries: 1,
    });
    fewBits.sync(store, store.takeChanges(), [2, 3, 1.5, 4]);
    fewBits.cull(wide);
    expect((await readRegions(fewBits, fewBits.counts)).total).toBe(10 + 100);
    expect(await advancedPast(fewBits, 0)).toBe(true);
    fewBits.cull(wide);
    expect((await readRegions(fewBits, fewBits.counts)).total).toBeGreaterThan(10 + 100);
    fewBits.destroy();
    expect(graphics.takeErrors?.() ?? []).toEqual([]);
    culler.destroy();
  }, 120_000);

  it("writes a template's leaf pages where the cull wants them (read back), none near meanwhile, kept", async () => {
    const graphics = plugin.canvas3d!.graphics;
    const store = new ParticlePageStore();
    // a template of 300 particles and its coarse level of 40, placed by three copies
    store.add(
      -1,
      createList(300, (i) => (i < 150 ? 1 : 3), true),
      0,
      placement,
      undefined,
      true,
    );
    store.add(
      -2,
      createList(40, (i) => (i < 20 ? 1 : 3), true),
      0,
      placement,
      undefined,
      true,
    );
    const center = Vec3.create(50, 50, 40);
    const poses = new Float32Array(3 * CopyPoseFloats);
    writeCopyPose(poses, 0, Vec3.create(0, 0, 0), Quat.identity(), center);
    writeCopyPose(poses, 8, Vec3.create(200, 0, 0), Quat.identity(), center);
    writeCopyPose(poses, 16, Vec3.create(0, 200, 0), Quat.identity(), center);
    const of = { tops: Int32Array.of(5, 6, 7), poses, levels: 1, center, spacing: 5, radius: 100 };
    store.setCopies(-1, { ...of, level: 0 });
    store.setCopies(-2, { ...of, level: 1 });
    const culler = createPagedCuller(graphics.compute!, graphics.resources, { ...FullRooms, wantsReadMs: 0 });
    culler.sync(store, store.takeChanges(), [2, 3, 1.5, 4]);
    // the leaf block's pages not written before a cull wants them
    const leafPages = store.getBlock(-1)!.pages.length;
    expect(culler.deferredPages).toBe(leafPages);
    // every copy in view; far (a unit's pixels at a distance of 1: the spacing of 5 about 0.02 px at 260): its coarse
    // level drawn, the leaves not wanted; near (a thousand times): the leaves wanted, the copies split (lacking them:
    // their leaves near, none written, the sample beyond, none so far), written by the cull after the wants are read
    // back, drawn there
    const wide = createView(Vec3.create(130, 130, 300), Vec3.create(130, 130, 0), 1.2);
    const at = (scale: number) => ({ ...wide, coarse: { scale, ortho: false, pixels: 4 } });
    culler.cull(at(1));
    expect((await readRegions(culler, culler.counts)).total).toBe(3 * 40);
    expect(culler.deferredPages).toBe(leafPages);
    // the values' blocks the written pages' alone: the coarse level's, not the leaves'
    const levelPages = store.getBlock(-2)!.pages.length;
    expect(culler.heldPages).toBe(levelPages);
    const version = culler.frameVersion;
    culler.cull(at(1000));
    expect((await readRegions(culler, culler.counts)).total).toBe(0);
    expect(await advancedPast(culler, version)).toBe(true);
    culler.cull(at(1000));
    expect(culler.deferredPages).toBe(0);
    expect(culler.heldPages).toBe(levelPages + leafPages);
    expect((await readRegions(culler, culler.counts)).total).toBe(3 * 300);
    // far again: the coarse level, the leaves kept; near again drawn
    culler.cull(at(1));
    expect(culler.deferredPages).toBe(0);
    expect((await readRegions(culler, culler.counts)).total).toBe(3 * 40);
    culler.cull(at(1000));
    expect(culler.deferredPages).toBe(0);
    const near = await readRegions(culler, culler.counts);
    expect(near.total).toBe(3 * 300);
    // every slot a pose of the template's pages (its store indices)
    const pages = new Set(store.getBlock(-1)!.pages);
    for (const slots of near.regions) {
      for (const k of slots) expect(pages.has(near.poses[k * PagedPoseWords + 6] >> StorePageBits)).toBe(true);
    }
    expect(graphics.takeErrors?.() ?? []).toEqual([]);
    culler.destroy();
  }, 120_000);

  it('settles its pending work when destroyed with a skipped read of its wants waiting', async () => {
    const graphics = plugin.canvas3d!.graphics;
    const pending = graphics.resources.pending;
    const store = new ParticlePageStore();
    // a template with a coarse level (its leaves' wants read back), one copy
    store.add(
      -1,
      createList(300, () => 1, true),
      0,
      placement,
      undefined,
      true,
    );
    store.add(
      -2,
      createList(40, () => 1, true),
      0,
      placement,
      undefined,
      true,
    );
    const center = Vec3.create(50, 50, 40);
    const poses = new Float32Array(CopyPoseFloats);
    writeCopyPose(poses, 0, Vec3.create(0, 0, 0), Quat.identity(), center);
    const of = { tops: Int32Array.of(5), poses, levels: 1, center, spacing: 5, radius: 100 };
    store.setCopies(-1, { ...of, level: 0 });
    store.setCopies(-2, { ...of, level: 1 });
    // its wants read at most every 10 s where none are pending
    const culler = createPagedCuller(graphics.compute!, graphics.resources, { ...FullRooms, wantsReadMs: 10_000 });
    culler.sync(store, store.takeChanges(), [2, 3, 1.5, 4]);
    const far = {
      ...createView(Vec3.create(50, 50, 300), Vec3.create(50, 50, 0), 1.2),
      coarse: { scale: 1, ortho: false, pixels: 4 },
    };
    const isReady = (ms: number) =>
      Promise.race([
        pending.whenReady().then(() => true),
        new Promise((resolve) => setTimeout(() => resolve(false), ms)),
      ]);
    // the first cull's read, landed; the next's waits (the 10 s), but not once waited for
    culler.cull(far);
    await landed();
    await pending.whenReady();
    culler.cull(far);
    await landed();
    expect(await isReady(1000)).toBe(true);
    // destroyed before the timer: settled, not waited on for ever
    culler.cull(far);
    await landed();
    culler.destroy();
    expect(await isReady(1000)).toBe(true);
    expect(graphics.takeErrors?.() ?? []).toEqual([]);
  }, 60_000);

  it("draws a template's far copies coarser while a frame needs more than its budget, a near one whole under any", async () => {
    const graphics = plugin.canvas3d!.graphics;
    const store = new ParticlePageStore();
    // a template of 300 particles and its coarse levels of 40 and 8, placed by three copies
    store.add(
      -1,
      createList(300, (i) => (i < 150 ? 1 : 3), true),
      0,
      placement,
      undefined,
      true,
    );
    store.add(
      -2,
      createList(40, (i) => (i < 20 ? 1 : 3), true),
      0,
      placement,
      undefined,
      true,
    );
    store.add(
      -3,
      createList(8, (i) => (i < 4 ? 1 : 3), true),
      0,
      placement,
      undefined,
      true,
    );
    const center = Vec3.create(50, 50, 40);
    const poses = new Float32Array(3 * CopyPoseFloats);
    // one copy filling the view (its spacing about 19 px: level 0), two far (about 1.5 px, about 3.3 Å a pixel allowing
    // a halving: level 1)
    writeCopyPose(poses, 0, Vec3.create(0, 0, 0), Quat.identity(), center);
    writeCopyPose(poses, 8, Vec3.create(200, 0, -3000), Quat.identity(), center);
    writeCopyPose(poses, 16, Vec3.create(0, 200, -3000), Quat.identity(), center);
    const of = { tops: Int32Array.of(5, 6, 7), poses, levels: 2, center, spacing: 5, radius: 100 };
    store.setCopies(-1, { ...of, level: 0 });
    store.setCopies(-2, { ...of, level: 1 });
    store.setCopies(-3, { ...of, level: 2 });
    const culler = createPagedCuller(graphics.compute!, graphics.resources, { ...FullRooms, wantsReadMs: 0 });
    culler.sync(store, store.takeChanges(), [2, 3, 1.5, 4]);
    const wide = createView(Vec3.create(130, 130, 300), Vec3.create(130, 130, 0), 1.2, 5000);
    const view = { ...wide, coarse: { scale: 1000, ortho: false, pixels: 4 } };
    /** culled within `max` till its bias settles (a read back changing it culls again), its instances then */
    const settle = async (max: number) => {
      for (let i = 0; i < 2 * PagedMaxCoarseBias; ++i) {
        const v = culler.frameVersion;
        culler.cull({ ...view, maxInstances: max });
        await readRegions(culler, culler.counts);
        if (!(await advancedIfAny(culler, v))) break;
      }
      return (await readRegions(culler, culler.counts)).total;
    };
    // a budget of 50 from the first cull (begun at the most bias): the near copy whole, its leaves wanted and written
    // under it; the far ones at their coarsest (the near one's 300 past the budget, kept there)
    const version = culler.frameVersion;
    culler.cull({ ...view, maxInstances: 50 });
    expect(await advancedPast(culler, version)).toBe(true);
    expect(await settle(50)).toBe(300 + 2 * 8);
    expect(culler.coarseBias).toBeGreaterThan(0);
    expect(culler.frameNeed).toBe(300 + 2 * 8);
    // a budget of 5,000: finer again (its 316 times eight within it; the far copies at their own level 1, a level apart
    // by the bias alone); none: no bias
    expect(await settle(5000)).toBe(300 + 2 * 40);
    expect(await settle(0)).toBe(300 + 2 * 40);
    expect(culler.coarseBias).toBe(0);
    expect(graphics.takeErrors?.() ?? []).toEqual([]);
    culler.destroy();
  }, 120_000);

  it('writes a wanted leaf block within a budget a cull, its copies split till all its pages are', async () => {
    const graphics = plugin.canvas3d!.graphics;
    const store = new ParticlePageStore();
    // a template of three pages (20,000 particles) and its coarse level of 40, placed by three copies
    store.add(
      -1,
      createList(20_000, (i) => (i % 2 ? 1 : 3), true),
      0,
      placement,
      undefined,
      true,
    );
    store.add(
      -2,
      createList(40, (i) => (i < 20 ? 1 : 3), true),
      0,
      placement,
      undefined,
      true,
    );
    const center = Vec3.create(50, 50, 40);
    const poses = new Float32Array(3 * CopyPoseFloats);
    writeCopyPose(poses, 0, Vec3.create(0, 0, 0), Quat.identity(), center);
    writeCopyPose(poses, 8, Vec3.create(200, 0, 0), Quat.identity(), center);
    writeCopyPose(poses, 16, Vec3.create(0, 200, 0), Quat.identity(), center);
    const of = { tops: Int32Array.of(5, 6, 7), poses, levels: 1, center, spacing: 5, radius: 100 };
    store.setCopies(-1, { ...of, level: 0 });
    store.setCopies(-2, { ...of, level: 1 });
    const leafPages = store.getBlock(-1)!.pages.length;
    expect(leafPages).toBe(3);
    // a page's positions and rotations a cull (grid positions and snorm16 rotations: 16 bytes a particle); a frame's
    // room of 1,000 (the coarse level's 120 within it, the leaves' 60,000 not)
    const culler = createPagedCuller(graphics.compute!, graphics.resources, {
      ...FullRooms,
      leafUploadBytes: 8192 * 16,
      frameInitialSlots: 1000,
      wantsReadMs: 0,
    });
    culler.sync(store, store.takeChanges(), [2, 3, 1.5, 4]);
    const wide = createView(Vec3.create(130, 130, 300), Vec3.create(130, 130, 0), 1.2);
    const near = { ...wide, coarse: { scale: 1000, ortho: false, pixels: 4 } };
    // near, every copy at level 0 and every page in view: wanted (the copies split, their leaves near, none written:
    // none drawn), read back; then two culls a page each, another cull asked for: the written pages' leaves past the
    // frame's room (the phases' 875, the fallback's 125), the copies past it dropped, each drawn at its coarse level
    // into the fallback's; the third the last page: the leaves drawn
    const levelPages = new Set(store.getBlock(-2)!.pages);
    const fallen = async () => {
      const d = await readRegions(culler, culler.counts);
      let coarse = 0;
      for (const slots of d.regions) {
        for (const k of slots) if (levelPages.has(d.poses[k * PagedPoseWords + 6] >> StorePageBits)) coarse += 1;
      }
      return { total: d.total, coarse };
    };
    const wanted = culler.frameVersion;
    culler.cull(near);
    expect((await readRegions(culler, culler.counts)).total).toBe(0);
    expect(await advancedPast(culler, wanted)).toBe(true);
    for (let i = 0; i < 2; ++i) {
      const version = culler.frameVersion;
      culler.cull(near);
      expect(culler.deferredPages).toBe(leafPages - i - 1);
      expect(await fallen()).toEqual({ total: 875 + 3 * 40, coarse: 3 * 40 });
      expect(culler.frameVersion).toBeGreaterThan(version);
    }
    /** the culler's frame version advanced past `v` (its readback, not tracked itself, resolved) */
    const advanced = (v: number) => advancedPast(culler, v);
    // the cull making it resident past the frame's room: a cull asked for, the room not grown by its counts (its
    // pyramid's not of these pages); the copies past it dropped, drawn coarse into the fallback's (no holes: 875 leaves
    // and the coarse level's 3 x 40); the next's grown, the one after it every leaf
    let version = culler.frameVersion;
    culler.cull(near);
    expect(culler.deferredPages).toBe(0);
    expect(await fallen()).toEqual({ total: 875 + 3 * 40, coarse: 3 * 40 });
    expect(await advanced(version)).toBe(true);
    version = culler.frameVersion;
    culler.cull(near);
    expect(await fallen()).toEqual({ total: 875 + 3 * 40, coarse: 3 * 40 });
    expect(await advanced(version)).toBe(true);
    culler.cull(near);
    const drawn = await readRegions(culler, culler.counts);
    expect(drawn.total).toBe(3 * 20_000);
    const pages = new Set(store.getBlock(-1)!.pages);
    for (const slots of drawn.regions) {
      for (const k of slots) expect(pages.has(drawn.poses[k * PagedPoseWords + 6] >> StorePageBits)).toBe(true);
    }
    expect(graphics.takeErrors?.() ?? []).toEqual([]);
    culler.destroy();
  }, 120_000);

  it("writes the leaf pages a near copy's view reaches, lets go of those no view wanted for a while", async () => {
    const realNow = performance.now.bind(performance);
    let offset = 0;
    vi.spyOn(performance, 'now').mockImplementation(() => realNow() + offset);
    try {
      const graphics = plugin.canvas3d!.graphics;
      const store = new ParticlePageStore();
      // a template of three pages apart in space (a page's particles 300 Å from the next's) and its coarse level
      const template = createList(3 * 8192, () => 1, false);
      const xyz = template.coordinates as Float32Array;
      for (let i = 0; i < template.count; ++i) xyz[i * 3] = Math.floor(i / 8192) * 300 + (i % 100);
      store.add(-1, { ...template, coordinates: GridPositions.fromFloat(xyz) }, 0, placement, undefined, true);
      store.add(
        -2,
        createList(40, () => 1, true),
        0,
        placement,
        undefined,
        true,
      );
      const center = Vec3.create(350, 50, 45);
      const poses = new Float32Array(CopyPoseFloats);
      writeCopyPose(poses, 0, Vec3.create(350, 50, 45), Quat.identity(), center);
      const of = { tops: Int32Array.of(5), poses, levels: 1, center, spacing: 5, radius: 400 };
      store.setCopies(-1, { ...of, level: 0 });
      store.setCopies(-2, { ...of, level: 1 });
      const pages = store.getBlock(-1)!.pages;
      expect(pages.length).toBe(3);
      const culler = createPagedCuller(graphics.compute!, graphics.resources, { ...FullRooms, wantsReadMs: 0 });
      culler.sync(store, store.takeChanges(), [2, 3, 1.5, 4]);
      /** near (a thousand pixels a unit at 1), a narrow view of the template's page `k` */
      const at = (k: number) => ({
        ...createView(Vec3.create(k * 300 + 50, 50, 300), Vec3.create(k * 300 + 50, 50, 45), 0.15),
        coarse: { scale: 1000, ortho: false, pixels: 4 },
      });
      /** the store pages of the poses drawn */
      const drawnPages = async () => {
        const { regions, poses: p } = await readRegions(culler, culler.counts);
        const out = new Set<number>();
        for (const slots of regions) for (const k of slots) out.add(p[k * PagedPoseWords + 6] >> StorePageBits);
        return out;
      };
      /** a cull of `view`, its wants read back, a cull again: what it then draws */
      const settle = async (view: ReturnType<typeof at>) => {
        const v = culler.frameVersion;
        culler.cull(view);
        await readRegions(culler, culler.counts);
        if (await advancedIfAny(culler, v)) culler.cull(view);
        return drawnPages();
      };
      // the first page in view: wanted, the copy split meanwhile (near: its leaves, none written, none drawn); it alone
      // written, the copy's leaves drawn from it
      culler.cull(at(0));
      expect([...(await drawnPages())]).toEqual([]);
      expect([...(await settle(at(0)))]).toEqual([pages[0]]);
      expect(culler.deferredPages).toBe(2);
      // the third: written too, drawn
      expect([...(await settle(at(2)))]).toEqual([pages[2]]);
      expect(culler.deferredPages).toBe(1);
      // past the release time the first let go (its value block), the third written again (wanted)
      offset += 20_000;
      expect([...(await settle(at(2)))]).toEqual([pages[2]]);
      expect(culler.deferredPages).toBe(2);
      expect(culler.heldPages).toBe(store.getBlock(-2)!.pages.length + 1);
      expect(graphics.takeErrors?.() ?? []).toEqual([]);
      culler.destroy();
    } finally {
      vi.restoreAllMocks();
    }
  }, 120_000);

  it('splits a copy missing a few of its leaf pages in view: its leaves near, its sample beyond, none enlarged near', async () => {
    const graphics = plugin.canvas3d!.graphics;
    const store = new ParticlePageStore();
    // a template of three pages apart along x (a page's particles 900 Å from the next's: the level spread's quarter
    // either way, `LevelSpread`, kept off the split) and its coarse level of 40 spread over the three alike
    const template = createList(3 * 8192, () => 1, false);
    const xyz = template.coordinates as Float32Array;
    for (let i = 0; i < template.count; ++i) xyz[i * 3] = Math.floor(i / 8192) * 900 + (i % 100);
    store.add(-1, { ...template, coordinates: GridPositions.fromFloat(xyz) }, 0, placement, undefined, true);
    const sample = createList(40, () => 1, false);
    const sampleXyz = sample.coordinates as Float32Array;
    for (let i = 0; i < sample.count; ++i) sampleXyz[i * 3] = (i % 3) * 900 + ((i * 37) % 100);
    store.add(-2, { ...sample, coordinates: GridPositions.fromFloat(sampleXyz) }, 0, placement, undefined, true);
    const center = Vec3.create(350, 50, 45);
    const poses = new Float32Array(CopyPoseFloats);
    writeCopyPose(poses, 0, Vec3.create(350, 50, 45), Quat.identity(), center);
    const of = { tops: Int32Array.of(5), poses, levels: 1, center, spacing: 5, radius: 400 };
    store.setCopies(-1, { ...of, level: 0 });
    store.setCopies(-2, { ...of, level: 1 });
    const pages = store.getBlock(-1)!.pages;
    const levelPage = store.getBlock(-2)!.pages[0];
    const culler = createPagedCuller(graphics.compute!, graphics.resources, { ...FullRooms, wantsReadMs: 0 });
    culler.sync(store, store.takeChanges(), [2, 3, 1.5, 4]);
    // looking along x from 100 Å before the first page (a page's depths 100 to 200, 1,000 to 1,100, 1,900 to 2,000);
    // the template's first coarse level, a spacing of 10, allowed as 4 px from a depth of 1,400 (2.5 Å a pixel:
    // `splitScale` px a unit at 1): the copy at level 0 (its center at 450), its first two pages near, the third's
    // beyond, whatever their spread; `far` the far plane
    const at = (far: number) => ({
      ...createView(Vec3.create(-100, 50, 45), Vec3.create(350, 50, 45), 0.6, far),
      coarse: { scale: splitScale, ortho: false, pixels: 4 },
    });
    /** the store pages drawn, and the x of the coarse level's poses drawn */
    const drawn = async () => {
      const { regions, poses: p } = await readRegions(culler, culler.counts);
      const f = new Float32Array(p.buffer, p.byteOffset, p.length);
      const out = new Map<number, number>();
      const sampleX: number[] = [];
      for (const slots of regions) {
        for (const k of slots) {
          const page = p[k * PagedPoseWords + 6] >> StorePageBits;
          out.set(page, (out.get(page) ?? 0) + 1);
          if (page === levelPage) sampleX.push(f[k * PagedPoseWords]);
        }
      }
      return { pages: out, sampleX };
    };
    const settle = async (view: ReturnType<typeof at>) => {
      const v = culler.frameVersion;
      culler.cull(view);
      await readRegions(culler, culler.counts);
      if (await advancedIfAny(culler, v)) culler.cull(view);
      return drawn();
    };
    // the first two pages in view (the third past the far plane, its padded sphere too): written, drawn whole
    const first = await settle(at(1500));
    expect([...first.pages.keys()].sort()).toEqual([pages[0], pages[1]].sort());
    expect(culler.deferredPages).toBe(1);
    // the third in view, not written (one missing of three): split, not held coarse whole; the two pages' leaves all
    // drawn (near), of the sample its particles beyond 1,400 alone (the third page's: x from 1,800), none near enlarged
    culler.cull(at(2500));
    const split = await drawn();
    expect(split.pages.get(pages[0])).toBe(8192);
    expect(split.pages.get(pages[1])).toBe(8192);
    expect(split.pages.has(pages[2])).toBe(false);
    const beyond = Array.from({ length: 40 }, (_, i) => i).filter((i) => i % 3 === 2).length;
    expect(split.sampleX.length).toBe(beyond);
    for (const x of split.sampleX) expect(x).toBeGreaterThanOrEqual(1800);
    // the third written: the leaves alone
    const all = await settle(at(2500));
    expect([...all.pages.keys()].sort()).toEqual([...pages].sort());
    expect(culler.deferredPages).toBe(0);
    expect(graphics.takeErrors?.() ?? []).toEqual([]);
    culler.destroy();
  }, 120_000);

  it("splits a copy across its leaves at one distance, the copy's spread factor's: a leaf drawn near or its sample beyond", async () => {
    const graphics = plugin.canvas3d!.graphics;
    const store = new ParticlePageStore();
    // as above, the second page's leaves along x from 1,000 to 2,024 Å (an eighth of an Å apart), across the split
    // under any spread; the third's from 2,200; the coarse level's 40 from 1,000 to 1,975, 25 Å apart
    const template = createList(3 * 8192, () => 1, false);
    const xyz = template.coordinates as Float32Array;
    const xOf = (i: number) => [i % 100, 1000 + (i % 8192) / 8, 2200 + (i % 100)][Math.floor(i / 8192)];
    for (let i = 0; i < template.count; ++i) xyz[i * 3] = xOf(i);
    const leafGrid = GridPositions.fromFloat(xyz);
    store.add(-1, { ...template, coordinates: leafGrid }, 0, placement, undefined, true);
    const sample = createList(40, () => 1, false);
    const sampleXyz = sample.coordinates as Float32Array;
    for (let i = 0; i < sample.count; ++i) sampleXyz[i * 3] = 1000 + i * 25;
    const sampleGrid = GridPositions.fromFloat(sampleXyz);
    store.add(-2, { ...sample, coordinates: sampleGrid }, 0, placement, undefined, true);
    const center = Vec3.create(350, 50, 45);
    const poses = new Float32Array(CopyPoseFloats);
    writeCopyPose(poses, 0, Vec3.create(350, 50, 45), Quat.identity(), center);
    const of = { tops: Int32Array.of(5), poses, levels: 1, center, spacing: 5, radius: 2000 };
    store.setCopies(-1, { ...of, level: 0 });
    store.setCopies(-2, { ...of, level: 1 });
    const pages = store.getBlock(-1)!.pages;
    const levelPage = store.getBlock(-2)!.pages[0];
    const culler = createPagedCuller(graphics.compute!, graphics.resources, { ...FullRooms, wantsReadMs: 0 });
    culler.sync(store, store.takeChanges(), [2, 3, 1.5, 4]);
    // the split at a depth of 1,400 over the copy's factor (1,120 to 1,867), within the second page's 1,100 to 2,124
    const at = (far: number) => ({
      ...createView(Vec3.create(-100, 50, 45), Vec3.create(350, 50, 45), 0.6, far),
      coarse: { scale: splitScale, ortho: false, pixels: 4 },
    });
    /** the second page's leaves drawn and the coarse level's particles drawn, by their index in their page */
    const drawn = async () => {
      const { regions, poses: p } = await readRegions(culler, culler.counts);
      const leaves: number[] = [];
      const samples: number[] = [];
      for (const slots of regions) {
        for (const k of slots) {
          const word = p[k * PagedPoseWords + 6];
          const page = word >> StorePageBits;
          const index = word & (StorePageSize - 1);
          if (page === pages[1]) leaves.push(index);
          if (page === levelPage) samples.push(index);
        }
      }
      return { leaves, samples };
    };
    // the first two pages written (the third past the far plane), then the third in view, not written: split
    const v = culler.frameVersion;
    culler.cull(at(2000));
    await readRegions(culler, culler.counts);
    if (await advancedIfAny(culler, v)) culler.cull(at(2000));
    await readRegions(culler, culler.counts);
    culler.cull(at(2500));
    const drawnNow = await drawn();
    const drawnLeaves = new Set(drawnNow.leaves);
    const drawnSamples = new Set(drawnNow.samples);
    // each leaf drawn once at most, the split within the page
    expect(drawnLeaves.size).toBe(drawnNow.leaves.length);
    expect(drawnLeaves.size).toBeGreaterThan(0);
    expect(drawnLeaves.size).toBeLessThan(8192);
    // their x as stored (on the grid)
    const xIn = (grid: GridPositions, first: number, count: number, drawn: Set<number>, wanted: boolean) => {
      const out: number[] = [];
      const p = Vec3();
      for (let j = 0; j < count; ++j) if (drawn.has(j) === wanted) out.push(GridPositions.get(grid, first + j, p)[0]);
      return out;
    };
    const leaves = xIn(leafGrid, 8192, 8192, drawnLeaves, true);
    const notLeaves = xIn(leafGrid, 8192, 8192, drawnLeaves, false);
    const samples = xIn(sampleGrid, 0, 40, drawnSamples, true);
    const notSamples = xIn(sampleGrid, 0, 40, drawnSamples, false);
    const max = (xs: number[]) => xs.reduce((a, b) => Math.max(a, b), -Infinity);
    const min = (xs: number[]) => xs.reduce((a, b) => Math.min(a, b), Infinity);
    // one distance splits both: the leaves drawn nearer than those not, nearer than the sample drawn; the sample not
    // drawn nearer than the leaves not drawn (by their own factors, a leaf beyond with its sample near: drawn by none)
    expect(max(leaves)).toBeLessThan(min(notLeaves));
    expect(max(leaves)).toBeLessThan(min(samples));
    expect(max(notSamples)).toBeLessThan(min(notLeaves));
    expect(graphics.takeErrors?.() ?? []).toEqual([]);
    culler.destroy();
  }, 120_000);

  it('keeps its value blocks within a budget: the leaf pages the last wants did not want let go for room', async () => {
    const graphics = plugin.canvas3d!.graphics;
    const store = new ParticlePageStore();
    // a template of three pages apart in space and its coarse level (one page), as above
    const template = createList(3 * 8192, () => 1, false);
    const xyz = template.coordinates as Float32Array;
    for (let i = 0; i < template.count; ++i) xyz[i * 3] = Math.floor(i / 8192) * 300 + (i % 100);
    store.add(-1, { ...template, coordinates: GridPositions.fromFloat(xyz) }, 0, placement, undefined, true);
    store.add(
      -2,
      createList(40, () => 1, true),
      0,
      placement,
      undefined,
      true,
    );
    const center = Vec3.create(350, 50, 45);
    const poses = new Float32Array(CopyPoseFloats);
    writeCopyPose(poses, 0, Vec3.create(350, 50, 45), Quat.identity(), center);
    const of = { tops: Int32Array.of(5), poses, levels: 1, center, spacing: 5, radius: 400 };
    store.setCopies(-1, { ...of, level: 0 });
    store.setCopies(-2, { ...of, level: 1 });
    const pages = store.getBlock(-1)!.pages;
    // room for two value blocks (a page's grid positions and float32 rotations, the template's: 24 bytes a particle):
    // the coarse level's and one leaf page
    const pageBytes = 8192 * 24;
    const culler = createPagedCuller(graphics.compute!, graphics.resources, {
      ...FullRooms,
      wantsReadMs: 0,
      valueBytes: 2 * pageBytes,
    });
    culler.sync(store, store.takeChanges(), [2, 3, 1.5, 4]);
    const at = (k: number) => ({
      ...createView(Vec3.create(k * 300 + 50, 50, 300), Vec3.create(k * 300 + 50, 50, 45), 0.15),
      coarse: { scale: 1000, ortho: false, pixels: 4 },
    });
    const drawnPages = async () => {
      const { regions, poses: p } = await readRegions(culler, culler.counts);
      const out = new Set<number>();
      for (const slots of regions) for (const k of slots) out.add(p[k * PagedPoseWords + 6] >> StorePageBits);
      return out;
    };
    const settle = async (view: ReturnType<typeof at>) => {
      const v = culler.frameVersion;
      culler.cull(view);
      await readRegions(culler, culler.counts);
      if (await advancedIfAny(culler, v)) culler.cull(view);
      return drawnPages();
    };
    expect([...(await settle(at(0)))]).toEqual([pages[0]]);
    expect(culler.heldPages).toBe(2);
    // the third wanted: the first (not wanted by the last read) let go for its room, well before the release time
    expect([...(await settle(at(2)))]).toEqual([pages[2]]);
    expect(culler.heldPages).toBe(2);
    expect(culler.deferredPages).toBe(2);
    // the first again: written again, the third let go
    expect([...(await settle(at(0)))]).toEqual([pages[0]]);
    expect(culler.heldPages).toBe(2);
    expect(graphics.takeErrors?.() ?? []).toEqual([]);
    culler.destroy();
  }, 120_000);

  it("writes a wanted page where the room let go for it is in ranges too small, at the device's limit", async () => {
    const graphics = plugin.canvas3d!.graphics;
    const store = new ParticlePageStore();
    // three templates of half a page and one of a whole, apart in space, each with a coarse level
    const half = 4096;
    const center = Vec3.create(350, 50, 45);
    const counts = [half, half, half, 2 * half];
    const leaves = counts.map((count, k) => {
      const template = createList(count, () => 1, false);
      const xyz = template.coordinates as Float32Array;
      for (let i = 0; i < count; ++i) xyz[i * 3] = k * 300 + (i % 100);
      const poses = new Float32Array(CopyPoseFloats);
      writeCopyPose(poses, 0, center, Quat.identity(), center);
      const of = { tops: Int32Array.of(5 + k), poses, levels: 1, center, spacing: 5, radius: 700 };
      const leaf = { ...template, coordinates: GridPositions.fromFloat(xyz) };
      const sample = createList(40, () => 1, true);
      [leaf, sample].forEach((list, level) => {
        const key = -1 - 2 * k - level;
        store.add(key, list, 0, placement, undefined, true);
        store.setCopies(key, { ...of, level });
      });
      return store.getBlock(-1 - 2 * k)!.pages[0];
    });
    // room for the coarse levels and three halves (24 bytes a particle, a word of members a page)
    const limit = 4 * (40 * 24 + 4) + 3 * (half * 24 + 4) + 4;
    const compute = Object.create(graphics.compute!, { maxStorageBufferSize: { value: limit } });
    const culler = createPagedCuller(compute, graphics.resources, { ...FullRooms, wantsReadMs: 0 });
    culler.sync(store, store.takeChanges(), [2, 3, 1.5, 4]);
    const drawnAt = async (k: number) => {
      const view = {
        ...createView(Vec3.create(k * 300 + 50, 50, 300), Vec3.create(k * 300 + 50, 50, 45), 0.15),
        coarse: { scale: 1000, ortho: false, pixels: 4 },
      };
      const v = culler.frameVersion;
      culler.cull(view);
      await readRegions(culler, culler.counts);
      if (await advancedIfAny(culler, v)) culler.cull(view);
      const { regions, poses: p } = await readRegions(culler, culler.counts);
      return [
        ...new Set(regions.flatMap((slots) => [...slots].map((s) => p[s * PagedPoseWords + 6] >> StorePageBits))),
      ];
    };
    // the halves side by side, the second wanted last: the first and third let go leave no range for the whole
    for (const k of [0, 1, 2, 1]) expect(await drawnAt(k)).toEqual([leaves[k]]);
    expect(await drawnAt(3)).toEqual([leaves[3]]);
    expect(graphics.takeErrors?.() ?? []).toEqual([]);
    culler.destroy();
  }, 120_000);

  it('sizes the regions by what a cull needs', async () => {
    const graphics = plugin.canvas3d!.graphics;
    const compute = graphics.compute!;
    const store = new ParticlePageStore({ pageCapacity: 2 });
    store.add(
      1,
      createList(20_000, () => 1, true),
      0,
      placement,
    );
    const reaches = [2, 3, 1.5, 4];
    const changes = store.takeChanges();
    const culler = createPagedCuller(compute, graphics.resources);
    culler.sync(store, changes, reaches);
    const full = createPagedCuller(compute, graphics.resources, FullRooms);
    full.sync(store, changes, reaches);
    // every particle in view, about half at each level, all of them the ghost's (no clip objects), in two regions by
    // whether at the last level: four regions
    const view = { ...createView(Vec3.create(50, 50, 280), Vec3.create(50, 50, 45), 1.2), ghost: true };
    full.cull(view);
    const expected = await readRegions(full, full.counts);
    expect(expected.regions.length).toBe(4);
    const sorted = (r: number) => [...expected.regions[r]].sort((a, b) => a - b);
    expect(sorted(2)).toEqual(sorted(0));
    expect(sorted(3)).toEqual(sorted(1));
    expect(expected.total).toBe(40_000);
    // a region's first room: a sixteenth of its member's 20,000 instances, at least `PagedRegionMinRoom`
    const room = Math.max(PagedRegionMinRoom, Math.ceil(20_000 * PagedRegionRoomShare));
    expect(expected.regions.every((r) => r.length > room)).toBe(true);
    // the first rooms within a budget in all: the shares scaled down (a half a region: 40,000, within 20,000 a
    // quarter, each at least `PagedRegionMinRoom`)
    const budgeted = createPagedCuller(compute, graphics.resources, {
      regionRoomShare: 1 / 2,
      regionInitialSlots: 20_000,
    });
    budgeted.sync(store, changes, reaches);
    budgeted.cull({ ...view, pyramidToCome: true });
    expect(Array.from(budgeted.regionRooms)).toEqual([5000, 5000, 5000, 5000]);
    budgeted.destroy();
    const advanced = (v: number) => advancedPast(culler, v);
    // without slots past the rooms: a region's instances past its room not written, their count still taken
    const bare = createPagedCuller(compute, graphics.resources, { relayoutSlots: 0 });
    bare.sync(store, changes, reaches);
    bare.cull({ ...view, pyramidToCome: true });
    expect(bare.indexRoom).toBe(4 * room);
    const cut = await readRegions(bare, bare.counts);
    expect(Array.from(cut.counts)).toEqual(expected.regions.map((r) => r.length));
    expect(cut.total).toBe(4 * room);
    for (let r = 0; r < 4; ++r) {
      const all = new Set(expected.regions[r]);
      expect(cut.regions[r].every((s) => all.has(s))).toBe(true);
    }
    bare.destroy();
    // a sixteenth of the member's instances (at least `PagedRegionMinRoom`) a region at first: the regions laid out
    // again in the frame, all their instances written; their counts read back, a cull again; the rooms not grown where
    // a pyramid is to come, grown where none is
    culler.cull({ ...view, pyramidToCome: true });
    expect(Array.from(culler.regionRooms)).toEqual([room, room, room, room]);
    const first = await readRegions(culler, culler.counts);
    expect(Array.from(first.counts)).toEqual(expected.regions.map((r) => r.length));
    for (let r = 0; r < 4; ++r) expect([...first.regions[r]].sort((a, b) => a - b)).toEqual(sorted(r));
    expect(await advanced(0)).toBe(true);
    culler.cull({ ...view, pyramidToCome: true });
    expect(Array.from(culler.regionRooms)).toEqual([room, room, room, room]);
    expect(await advanced(1)).toBe(true);
    culler.cull(view);
    expect(await advanced(2)).toBe(true);
    culler.cull(view);
    const grown = await readRegions(culler, culler.counts);
    expect(grown.total).toBe(40_000);
    for (let r = 0; r < 4; ++r) {
      expect(culler.regionRooms[r]).toBe(Math.min(20_000, Math.max(room, Math.ceil(expected.regions[r].length * 1.5))));
      expect([...grown.regions[r]].sort((a, b) => a - b)).toEqual([...expected.regions[r]].sort((a, b) => a - b));
    }
    culler.destroy();
    full.destroy();
    expect(graphics.takeErrors?.() ?? []).toEqual([]);
  }, 120_000);
});

/** a drawn instance: its member, its point, its copy plus one (0 none) */
type Drawn = { m: number; p: Vec3; copy: number };

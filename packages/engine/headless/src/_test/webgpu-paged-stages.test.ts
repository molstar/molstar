/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author Alexander Rose <alexander.rose@weirdbyte.de>
 */

import { until } from '@molstar/test-harness/wait';
import { afterAll, beforeAll, describe, expect, it } from 'vitest';
import { Frustum3D } from '@molstar/core/math/geometry/primitives/frustum3d';
import type { OcclusionPyramid } from '@molstar/graphics/gl/compute/cell-cull';
import { Plane3D } from '@molstar/core/math/geometry/primitives/plane3d';
import { Mat4, Quat, Vec3 } from '@molstar/core/math/linear-algebra';
import { CustomProperties } from '@molstar/model/model/custom-property';
import type { ParticleList } from '@molstar/model/model/particles/particle-list';
import { getLevelSpread, LevelSpread, type LodLevelsValue, LodView } from '@molstar/graphics/gl/renderable';
import { createPagedCuller, PagedPoseWords } from '@molstar/graphics/gl/compute/paged-cull';
import {
  getPickedStage,
  getStageFloat,
  getStageRowObject,
  MemberCountMask,
  MemberFirst,
  MemberInfo,
  PagedMemberRowWords,
  PagedStageRowWords,
  type PagedStageRows,
  StageFadeMask,
  StageFadeShift,
  StageFlags,
  StageMade,
  StageNear,
} from '@molstar/graphics/gl/compute/paged-stages';
import {
  createStageMaking,
  getStoreStageRows,
  PagedStageTimes,
} from '@molstar/graphics/gl/renderable/paged-stage-rows';
import { getLodPixelLevelsValue, LodNominalRadius } from '@molstar/graphics/geo/geometry/lod-levels';
import {
  PageRecordWords,
  ParticlePageStore,
  StorePageBits,
  StorePageSize,
  type StorePlacement,
} from '@molstar/graphics/repr/particles/representation/target/page-store';
import { ValueCell } from '@molstar/core/util/value-cell';
import { ColorNames } from '@molstar/core/util/color/names';
import { ParamDefinition as PD } from '@molstar/core/util/param-definition';
import { Spheres } from '@molstar/graphics/geo/geometry/spheres/spheres';
import { createViewNumbers } from '@molstar/graphics/gl/renderer/view-numbers';
import { createDataArray } from '@molstar/graphics/gl/renderable/util';
import { createMergedValues, type MergeableValues } from '@molstar/graphics/gl/renderable/merged';
import {
  createPagedMergedCuller,
  PagedShareCounts,
  setPagedStageHooks,
} from '@molstar/graphics/gl/renderable/merged-paged-culler';
import type { MergedCuller } from '@molstar/graphics/gl/renderable/merged-culler';
import type { MultiDrawBaseData } from '@molstar/graphics/gl/render-item';
import { HeadlessPluginContext } from '@molstar/engine-headless/context';
import { DefaultPluginSpec } from '@molstar/engine/default-spec';
import { createWebGPUPlugin } from './webgpu-plugin.js';
import { WebGPU } from './webgpu-module.js';

// A page store's members' stages (`paged-stages.ts`): each instance in exactly one stage row's region, the one the
// CPU's model of the cull picks (`getPickedStage`) by its member's ranges; a stage not made
// drawn by another made one (the fallback).

let plugin: HeadlessPluginContext;

/** particles along the view from 2 Å to 2,600 Å deep (within the far plane), the targets in turn */
function createLine(n: number, targets: number): ParticleList {
  const coordinates = new Float32Array(n * 3);
  for (let i = 0; i < n; ++i) {
    const depth = 2 * 1.006 ** i;
    coordinates.set([((i * 37) % 11) * 0.01 * depth, ((i * 61) % 7) * 0.01 * depth, -depth], i * 3);
  }
  return {
    count: n,
    targets: Int32Array.from({ length: n }, (_, i) => 1 + (i % targets)),
    targetInfo: new Map(),
    coordinates,
    rotations: Float32Array.from({ length: n * 4 }, (_, i) => (i % 4 === 3 ? 1 : 0)),
    radii: new Float32Array(n).fill(1),
    getParticleLabel: (i) => `${i}`,
    sourceData: { kind: 'test', name: 'test', data: {} },
    customProperties: new CustomProperties(),
    _propertyData: Object.create(null),
  };
}

const placement: StorePlacement = { centerOf: () => Vec3(), scaleByRadius: () => false, accepts: () => true };

/** a camera at the origin looking down -z, a wide frustum to 4,000 Å */
function createView() {
  const view = Mat4.lookAt(Mat4(), Vec3(), Vec3.create(0, 0, -1), Vec3.create(0, 1, 0));
  const proj = Mat4.perspective(Mat4(), -0.5, 0.5, 0.5, -0.5, 1, 4000);
  const frustum = Frustum3D.fromProjectionMatrix(Frustum3D(), Mat4.mul(Mat4(), proj, view));
  const cameraPlane = Plane3D.create(Vec3.create(0, 0, -1), 0);
  return { frustum, cameraPlane, spread: LevelSpread };
}

const pixelSize = 3;
/** the Å a pixel covers a unit of depth: 2 to 2,000 Å deep, 0.2 to 200 Å a pixel */
const depthScale = 0.1;
const lod: LodView = { depthScale, pixelSize: 0, version: 1, still: false, spread: 0.5 };

/** a target's sphere levels; the same with its first two stages one */
const compact = getLodPixelLevelsValue(100_000, pixelSize, 1, LodNominalRadius, 1, 3);
const merged = Object.assign([[0, compact[1][1], ...compact[0].slice(2)], compact[2], compact[3]], {
  pixelSize: compact.pixelSize,
  radius: compact.radius,
  dimension: compact.dimension,
}) as unknown as LodLevelsValue;

/** two targets' sphere levels, a mesh's own ranges (by its nearest point) */
const kinds: LodLevelsValue[] = [
  compact,
  merged,
  Object.assign(
    [
      [0, 40, 100, 1, 1, 0],
      [40, 300, 50, 1, 1, 100],
      [300, 900, 10, 1, 1, 150],
      [900, Infinity, 4, 1, 1, 160],
    ] as LodLevelsValue[0][],
    { ranges: true },
  ) as LodLevelsValue,
];
const reaches = [1, 1, 1];
const stages = 4;

function rowsOf() {
  const part = { reaches, levelsOf: (m: number) => kinds[m], largestOf: () => 0, raster: false };
  return getStoreStageRows([part], kinds.length, stages, lod);
}

describe.skipIf(!WebGPU.module)("a page store's stages", () => {
  beforeAll(async () => {
    plugin = await createWebGPUPlugin(DefaultPluginSpec(), { width: 16, height: 16 });
    await plugin.init();
  });
  afterAll(() => plugin?.dispose());

  /**
   * the store culled by `rows`: per drawn slot its member and stage (a region a stage row), each slot in one region;
   * and the CPU's pick of each (undecided within a hair of a boundary)
   */
  async function cull(rows: PagedStageRows, view: LodView = lod) {
    const graphics = plugin.canvas3d!.graphics;
    const store = new ParticlePageStore();
    store.add(1, createLine(1200, 3), 0, placement);
    const culler = createPagedCuller(graphics.compute!, graphics.resources, { regionRoomShare: 1 });
    culler.sync(store, store.takeChanges(), reaches);
    culler.setStageRows(rows);
    culler.cull({ ...createView(), levels: Mat4.zero(), levelCount: stages, spread: view.spread });
    const regionCount = culler.regionCount;
    const counts = new Uint32Array(await culler.counts.readAsync(0, regionCount * 4));
    const bases = new Uint32Array(await culler.bases.readAsync(0, regionCount * 4));
    const indices = new Uint32Array(await culler.indices.readAsync(0, culler.indexRoom * 4));
    const poses = new Uint32Array(await culler.poses.readAsync(0, culler.poses.byteLength));
    const gpu = new Map<number, { member: number; stage: number }>();
    let twice = 0;
    for (let region = 0; region < culler.memberCount * stages; ++region) {
      for (let k = bases[region]; k < bases[region] + counts[region]; ++k) {
        const index = poses[indices[k] * PagedPoseWords + 6];
        const slot = store.records[(index >> StorePageBits) * PageRecordWords + 7] + (index & (StorePageSize - 1));
        if (gpu.has(slot)) twice += 1;
        gpu.set(slot, { member: Math.floor(region / stages), stage: region % stages });
      }
    }
    const cpu = new Map<number, { member: number; stage: number; level: number; d: number }>();
    const undecided = new Set<number>();
    for (const block of store.blockList) {
      const composed = store.compose(block);
      for (let i = 0; i < composed.slots.length; ++i) {
        const m = composed.members[i];
        const pose = composed.poses.subarray(i * 8, i * 8 + 8);
        const p = Vec3.transformQuat(Vec3(), Vec3(), Quat.create(pose[4], pose[5], pose[6], pose[7]));
        Vec3.scaleAndAdd(p, Vec3.create(pose[0], pose[1], pose[2]), p, pose[3]);
        const f = getLevelSpread(p[0], p[1], p[2], view.spread);
        const depth = -p[2];
        const nearest = (rows.members[m * PagedMemberRowWords + MemberInfo] & 0x10) !== 0;
        const d = (nearest ? Math.max(depth - reaches[m] * pose[3], 0) : depth) * f;
        // a band of distances a factor of 2 wide (Å a pixel), for the stages drawn at one distance
        const level = Math.floor(Math.log2(d * view.depthScale));
        // within a hair of a stage's near end, or of an eighth of an Å (the hash's cell)
        const first = rows.members[m * PagedMemberRowWords + MemberFirst];
        const count = rows.members[m * PagedMemberRowWords + MemberInfo] & MemberCountMask;
        const hair = (b: number) => b > 0 && Math.abs(d / b - 1) < 1e-4;
        const edge = [...p].some((v) => Math.abs(v * 8 - Math.round(v * 8)) < 1e-2);
        let near = false;
        for (let j = 0; j < count; ++j) near ||= hair(getStageFloat(rows.stages, first + j, StageNear));
        if (near || edge) undecided.add(composed.slots[i]);
        const stage = getPickedStage(rows, m, d);
        if (stage >= 0) cpu.set(composed.slots[i], { member: m, stage, level, d });
      }
    }
    culler.destroy();
    return { gpu, cpu, undecided, twice };
  }

  it('puts each instance in one stage row region, the one its ranges pick', async () => {
    const rows = rowsOf();
    const { gpu, cpu, undecided, twice } = await cull(rows);
    expect(twice).toBe(0);
    let checked = 0;
    for (const [slot, want] of cpu) {
      if (undecided.has(slot)) continue;
      expect(gpu.get(slot), `slot ${slot}`).toEqual({ member: want.member, stage: want.stage });
      checked += 1;
    }
    for (const slot of gpu.keys()) if (!undecided.has(slot)) expect(cpu.has(slot)).toBe(true);
    expect(checked).toBeGreaterThan(700);
    // eight bands of distance and more drawn, each by its stage
    const levels = new Set([...cpu.values()].map((c) => c.level));
    expect(levels.size).toBeGreaterThanOrEqual(8);
    // a level the compact target and the sheet draw at other stages (each by its own ranges), both drawn there
    const stagesAt = (member: number, k: number) =>
      new Set([...cpu.values()].filter((c) => c.member === member && c.level === k).map((c) => c.stage));
    const other = [...levels].filter((k) => {
      const [a, b] = [stagesAt(0, k), stagesAt(1, k)];
      return a.size > 0 && b.size > 0 && [...a].some((x) => !b.has(x));
    });
    expect(other.length).toBeGreaterThan(0);
    // the mesh's by its own ranges: all four stages
    expect(new Set([...gpu.values()].filter((g) => g.member === 2).map((g) => g.stage)).size).toBe(4);
  }, 120_000);

  it('spreads the instances by the share its view tells: none, all its own distance', async () => {
    const rows = rowsOf();
    const at = [];
    for (const spread of [0, 1]) {
      const { gpu, cpu, undecided } = await cull(rows, { ...lod, spread });
      let checked = 0;
      for (const [slot, want] of cpu) {
        if (undecided.has(slot)) continue;
        expect(gpu.get(slot), `slot ${slot}, spread ${spread}`).toEqual({ member: want.member, stage: want.stage });
        checked += 1;
      }
      expect(checked).toBeGreaterThan(700);
      at.push(new Map([...cpu].map(([slot, c]) => [slot, c.stage])));
    }
    // instances at other stages by it
    expect([...at[0]].filter(([slot, stage]) => at[1].get(slot) !== stage).length).toBeGreaterThan(20);
  }, 120_000);

  it('draws a stage not made by the next coarser made one that may stand in, else the next finer made one', async () => {
    const rows = rowsOf();
    const flags = (m: number, s: number, f: number) => {
      rows.stages[(m * stages + s) * PagedStageRowWords + StageFlags] = f;
    };
    // the compact target's stage 1 not made: its anchor's stand-in (coarser); the mesh's stage 2 not made, its stage 3
    // not standing in: its stage 1 (finer)
    flags(0, 1, 0);
    flags(0, 2, 0);
    flags(2, 2, 0);
    flags(2, 3, StageMade);
    const { gpu, cpu, undecided, twice } = await cull(rows);
    expect(twice).toBe(0);
    let fallen = 0;
    for (const [slot, want] of cpu) {
      if (undecided.has(slot)) continue;
      expect(gpu.get(slot), `slot ${slot}`).toEqual({ member: want.member, stage: want.stage });
      if (want.member === 0) expect([1, 2]).not.toContain(want.stage);
      if (want.member === 2) expect(want.stage).not.toBe(2);
      fallen += 1;
    }
    expect(fallen).toBeGreaterThan(700);
    // none lost: every instance the CPU's model picks drawn
    expect(gpu.size).toBeGreaterThanOrEqual(cpu.size - undecided.size);
  }, 120_000);

  it('draws each copy of a member of sphere stages near and mesh stages far by exactly one object', async () => {
    // member 0's stages 0 and 1 spheres (object 0), 2 and 3 a mesh's (object 1): each object's levels of the same
    // boundaries, its counts at its own stages alone; members 1 and 2 object 0's
    const of = (levels: LodLevelsValue, own: (j: number) => boolean) =>
      Object.assign(
        levels.map((l, j) => [l[0], l[1], own(j) ? l[2] : 0, l[3], l[4], l[5]]),
        { pixelSize: levels.pixelSize, radius: levels.radius, dimension: levels.dimension },
      ) as unknown as LodLevelsValue;
    const spheres = of(compact, (j) => j < 2);
    const mesh = of(compact, (j) => j >= 2);
    const parts = [
      { reaches, levelsOf: (m: number) => (m === 0 ? spheres : kinds[m]), largestOf: () => 0, raster: false },
      {
        reaches: [1, -1, -1],
        levelsOf: (m: number) => (m === 0 ? mesh : undefined),
        largestOf: () => 0,
        raster: false,
      },
    ];
    const rows = getStoreStageRows(parts, kinds.length, stages, lod);
    // an object's record of a member at a stage draws where the stage is its (`getStageRowObject`) and its level has
    // something to draw: the objects drawing a copy in region (member, stage)
    const drawers = (m: number, j: number) =>
      parts.filter((p, i) => getStageRowObject(rows, m, j) === i && (p.levelsOf(m)?.[j]?.[2] ?? 1) > 0).length;
    const { gpu, undecided, twice } = await cull(rows);
    expect(twice).toBe(0);
    const by = [0, 0];
    for (const [slot, { member, stage }] of gpu) {
      if (undecided.has(slot)) continue;
      expect(drawers(member, stage), `slot ${slot} at stage ${stage}`).toBe(1);
      if (member === 0) by[getStageRowObject(rows, member, stage)] += 1;
    }
    // both objects draw member 0's copies, each over its distances
    expect(by[0]).toBeGreaterThan(20);
    expect(by[1]).toBeGreaterThan(20);
  }, 120_000);

  /**
   * member 0's spheres near (object 0) and a mesh far (object 1) culled: per copy its entries' stages and fades. The
   * spheres' levels `spheres`, the mesh's fading over `share` before each of its starts (a dither; `mesh` more of its
   * levels')
   */
  async function cullBands(
    spheres: Partial<LodLevelsValue>,
    share: number,
    mesh: Partial<LodLevelsValue> = {},
    base: LodLevelsValue = compact,
  ) {
    const of = (levels: LodLevelsValue, own: (j: number) => boolean, extra: object) =>
      Object.assign(
        levels.map((l, j) => [l[0], l[1], own(j) ? l[2] : 0, l[3], l[4], l[5]]),
        { pixelSize: levels.pixelSize, radius: levels.radius, dimension: levels.dimension, ...extra },
      ) as unknown as LodLevelsValue;
    const parts = [
      {
        reaches,
        levelsOf: (m: number) => (m === 0 ? of(base, (j) => j < 2, spheres) : kinds[m]),
        largestOf: () => 0,
        raster: false,
      },
      {
        reaches: [1, -1, -1],
        levelsOf: (m: number) => (m === 0 ? of(base, (j) => j >= 2, { fade: share, ...mesh }) : undefined),
        largestOf: () => 0,
        raster: false,
      },
    ];
    const rows = getStoreStageRows(parts, kinds.length, stages, lod);
    const graphics = plugin.canvas3d!.graphics;
    const store = new ParticlePageStore();
    store.add(1, createLine(1200, 3), 0, placement);
    const culler = createPagedCuller(graphics.compute!, graphics.resources, { regionRoomShare: 1 });
    try {
      culler.sync(store, store.takeChanges(), reaches);
      culler.setStageRows(rows);
      culler.cull({ ...createView(), levels: Mat4.zero(), levelCount: stages });
      const regionCount = culler.regionCount;
      const room = culler.indexRoom;
      const counts = new Uint32Array(await culler.counts.readAsync(0, regionCount * 4));
      const bases = new Uint32Array(await culler.bases.readAsync(0, regionCount * 4));
      const words = await culler.indices.readAsync(0, room * 8);
      const indices = new Uint32Array(words, 0, room);
      const fades = new Float32Array(words, room * 4, room);
      // a copy's entries (by its pose's slot): its stage and fade each
      const entries = new Map<number, { stage: number; fade: number }[]>();
      for (let region = 0; region < stages; ++region) {
        for (let k = bases[region]; k < bases[region] + counts[region]; ++k) {
          const list = entries.get(indices[k]) ?? [];
          list.push({ stage: region % stages, fade: fades[k] });
          entries.set(indices[k], list);
        }
      }
      // a band's: its finer and coarser entry, across the objects or the mesh's own
      const whole: number[] = [];
      const bands: { fine: number; coarse: number; across: boolean; stages: number[] }[] = [];
      for (const list of entries.values()) {
        if (list.length === 1) {
          whole.push(list[0].fade);
          continue;
        }
        expect(list.length).toBe(2);
        const [fine, coarse] = list[0].stage < list[1].stage ? list : [list[1], list[0]];
        expect(getStageRowObject(rows, 0, coarse.stage)).toBe(1);
        bands.push({
          fine: fine.fade,
          coarse: coarse.fade,
          across: getStageRowObject(rows, 0, fine.stage) === 0,
          stages: [fine.stage, coarse.stage],
        });
      }
      return { whole, bands, rows };
    } finally {
      culler.destroy();
    }
  }

  it("draws a band's copies at both stages, each a complement of the dither's pixels, before the coarser one's start", async () => {
    // the spheres no overlap of their own: the mesh's share across the objects too, both sides dithered
    const { whole, bands } = await cullBands({ fade: 0 }, 0.3);
    for (const f of whole) expect(f).toBe(0);
    for (const { fine, coarse } of bands) {
      expect(fine).toBeLessThanOrEqual(-1);
      expect(fine).toBeGreaterThanOrEqual(-2);
      expect(coarse).toBeGreaterThanOrEqual(1);
      expect(coarse).toBeLessThanOrEqual(2);
      expect(-fine - 1).toBeCloseTo(coarse - 1, 6);
    }
    // copies in the band before the mesh's first stage (across the objects), the mesh's own, and the rest drawn once
    const across = bands.filter((b) => b.across).length;
    expect(across).toBeGreaterThan(5);
    expect(bands.length).toBeGreaterThan(across);
    expect(whole.length).toBeGreaterThan(100);
  }, 120_000);

  it('fades past a stage that ends where it starts, by copy and by part', async () => {
    // stage 2 ended at its start, the last's (a tube's strips past its octahedron's start)
    const last = compact[3][0];
    const empty = Object.assign(
      [compact[0], [compact[1][0], last, ...compact[1].slice(2)], [last, last, ...compact[2].slice(2)], compact[3]],
      { pixelSize: compact.pixelSize, radius: compact.radius, dimension: compact.dimension },
    ) as unknown as LodLevelsValue;
    for (const fadeBy of ['instance', 'fragment'] as const) {
      const { bands } = await cullBands({ fade: 0 }, 0.3, { fadeBy }, empty);
      expect(bands.length, fadeBy).toBeGreaterThan(5);
      for (const { stages, fine, coarse } of bands) {
        expect(stages, fadeBy).toEqual([1, 3]);
        if (fadeBy === 'fragment') expect(fine).toBe(-coarse);
        else expect(-fine - 1).toBeCloseTo(coarse - 1, 6);
      }
    }
  }, 120_000);

  it("gives each side of a band its own object's fade mode: the spheres' size or none, the mesh's dither", async () => {
    // the spheres' overlap the wider: the band across the objects theirs, each side by its own mode
    const size = await cullBands({ fade: 0, overlap: 0.5, fadeMode: 'size' }, 0.1);
    const none = await cullBands({ fade: 0, overlap: 0.5, fadeMode: 'none' }, 0.1);
    for (const { bands } of [size, none]) {
      expect(bands.filter((b) => b.across).length).toBeGreaterThan(5);
    }
    for (const { fine, coarse, across } of size.bands) {
      // the mesh's coarser side dithered by the band's share, the spheres' finer one shrinking out by the same
      expect(coarse).toBeGreaterThanOrEqual(1);
      expect(coarse).toBeLessThanOrEqual(2);
      if (!across) continue;
      expect(fine).toBeLessThanOrEqual(-3);
      expect(fine).toBeGreaterThanOrEqual(-4);
      expect(-fine - 3).toBeCloseTo(coarse - 1, 6);
    }
    for (const { fine, across } of none.bands) if (across) expect(fine).toBe(0);
    // a wider band across the objects than the mesh's own share: more copies in it
    const narrow = await cullBands({ fade: 0 }, 0.1);
    expect(size.bands.filter((b) => b.across).length).toBeGreaterThan(narrow.bands.filter((b) => b.across).length);
  }, 120_000);

  it("writes a band taken by each part's distance by a copy's extent, both sides one band's end and share", async () => {
    // the mesh's band by fragment: across the objects the larger of the two objects' (the spheres' by instance)
    const byCopy = await cullBands({ fade: 0 }, 0.3);
    const byPart = await cullBands({ fade: 0 }, 0.3, { fadeBy: 'fragment' });
    const Base = 2 ** 23;
    for (const f of byPart.whole) expect(f).toBe(0);
    for (const { fine, coarse } of byPart.bands) {
      // a band's code (`levelBandFade`): the same on both sides, the coarser's positive
      expect(coarse).toBeGreaterThanOrEqual(Base);
      expect(fine).toBe(-coarse);
      const payload = coarse - Base;
      // its share the stage row's 8 bits, its end (6 bits of exponent from 2^-8 and 8 of mantissa) a near end's
      const shares = new Set<number>();
      for (let j = 1; j < stages; ++j) {
        shares.add((byPart.rows.stages[j * PagedStageRowWords + StageFlags] >>> StageFadeShift) & StageFadeMask);
      }
      expect(shares.has((payload >>> 14) & 0xff)).toBe(true);
      const end = 2 ** (((payload >>> 8) & 0x3f) - 8) * (1 + (payload & 0xff) / 256);
      expect(end).toBeGreaterThan(0);
      expect(payload & 0x400000).toBe(0);
    }
    // a copy in a band where any of it is: at least those whose center is
    expect(byPart.bands.length).toBeGreaterThanOrEqual(byCopy.bands.length);
    expect(byPart.bands.filter((b) => b.across).length).toBeGreaterThan(5);
  }, 120_000);

  it('puts every copy in a region predicted at its distance across a make and a let-go of stages', async () => {
    const making = createStageMaking();
    const part = { reaches, levelsOf: (m: number) => kinds[m], largestOf: () => 0, raster: false };
    let made = 0;
    let letGo = 0;
    /** a frame at `time` of `view`: its rows by what is made, every copy checked, the stages its copies are at wanted */
    const frame = async (time: number, view: LodView) => {
      const rows = getStoreStageRows([part], kinds.length, stages, view, making.isMade);
      const { gpu, cpu, undecided, twice } = await cull(rows, view);
      expect(twice).toBe(0);
      let checked = 0;
      for (const [slot, want] of cpu) {
        if (undecided.has(slot)) continue;
        // in one region (the stage drawn for its own), predicted at its distance: its region's range holds it
        const g = gpu.get(slot);
        expect(g, `slot ${slot} at ${time}`).toEqual({ member: want.member, stage: want.stage });
        const r = (want.member * stages + want.stage) * 2;
        expect(want.d, `slot ${slot} at ${time}`).toBeGreaterThanOrEqual(rows.ranges[r] * (1 - 1e-4));
        expect(want.d, `slot ${slot} at ${time}`).toBeLessThanOrEqual(rows.ranges[r + 1] * (1 + 1e-4));
        checked += 1;
      }
      expect(checked).toBeGreaterThan(700);
      // the stages wanted: those of the copies' distances, made or not (the records predicted by `mapped`)
      for (const { member, d } of cpu.values()) {
        for (let j = 0; j < stages; ++j) {
          const r = (member * stages + j) * 2;
          if (rows.mapped[r] <= d && d < rows.mapped[r + 1]) making.want(member, j, d);
        }
      }
      const before = making.version;
      const was = Array.from({ length: kinds.length * stages }, (_, k) => making.isMade(Math.floor(k / 4), k % 4));
      making.update(time);
      if (making.version !== before) {
        for (let k = 0; k < was.length; ++k) {
          const now = making.isMade(Math.floor(k / 4), k % 4);
          if (now && !was[k]) made += 1;
          if (!now && was[k]) letGo += 1;
        }
      }
      return rows;
    };
    // nothing but the anchors made: every copy drawn by one; then its stages made, drawn at them
    const first = await frame(0, lod);
    expect(first.stages[StageFlags] & StageMade).toBe(0);
    expect(made).toBeGreaterThan(0);
    await frame(16, lod);
    // a view fifty times as far (a zoom): the near stages wanted no more, let go after the cooldown; drawn throughout
    const far = { ...lod, depthScale: lod.depthScale * 50, version: 2 };
    await frame(500, far);
    await frame(516, far);
    await frame(16 + PagedStageTimes.letGoCooldownMs + 1, far);
    expect(letGo).toBeGreaterThan(0);
    await frame(1600, far);
    // back near: made again
    const madeBefore = made;
    await frame(1616, lod);
    expect(made).toBeGreaterThan(madeBefore);
    await frame(1632, lod);
  }, 180_000);

  it("tests a copy's spheres for the raster at its stage's least distance, not its level's", async () => {
    // a copy in stage 1 by its ranges (its own distances), so large its nearest point is far closer: its spheres too
    // large on screen there for the raster, small enough at its stage's near end
    const near = compact[1][0] / depthScale;
    expect(1.3 * compact[1][0]).toBeLessThan(compact[2][0]);
    const depth = 1.3 * near;
    const reach = 0.7 * depth;
    const largest = 0.1 * near;
    const list = createLine(1, 1);
    list.coordinates.set([0, 0, -depth]);
    const graphics = plugin.canvas3d!.graphics;
    const store = new ParticlePageStore();
    store.add(1, list, 0, placement);
    const culler = createPagedCuller(graphics.compute!, graphics.resources, { regionRoomShare: 1 });
    culler.sync(store, store.takeChanges(), [reach]);
    const part = { reaches: [reach], levelsOf: () => compact, largestOf: () => largest, raster: true };
    culler.setStageRows(getStoreStageRows([part], 1, stages, lod));
    // rasterized where its spheres (`largest`) are at most 0.15 of their distance across: at the level's near end
    // (0.1 / 0.995), not at its nearest point (0.1 / 0.38)
    const raster = { radius: 0.15, scale: 1, near: 0, ortho: false };
    const view = { ...createView(), levels: Mat4.zero(), levelCount: stages, rasterRegions: true, raster };
    culler.cull(view);
    const n = culler.memberCount * stages;
    const counts = new Uint32Array(await culler.counts.readAsync(0, culler.regionCount * 4));
    culler.destroy();
    expect([counts[1], counts[n + 1]]).toEqual([1, 0]);
  }, 60_000);

  it("culls an instance by its stage's corrected reach, its larger spheres past its member's reach", async () => {
    // a copy at the coarsest stage (its spheres `scale` times the member's largest), outside the
    // frustum by more than its member's reach, by less than its spheres there reach
    // (stage 3 by its ranges: from its own start)
    const scale = compact[3][3];
    expect(scale).toBeGreaterThan(6.9);
    const depth = (1.3 * compact[3][0]) / depthScale;
    const reach = 1;
    const largest = 1;
    // the frustum's side at x = 0.5 depth, its plane's normal (-1, 0, -0.5) normalized: 0.5 (scale - 1) Å outside
    const outside = 0.5 * (scale - 1);
    const list = createLine(1, 1);
    list.coordinates.set([0.5 * depth + outside * Math.sqrt(1.25), 0, -depth]);
    const graphics = plugin.canvas3d!.graphics;
    const drawn = async (padding: number) => {
      const store = new ParticlePageStore();
      store.add(1, list, 0, placement);
      const culler = createPagedCuller(graphics.compute!, graphics.resources, { regionRoomShare: 1 });
      culler.sync(store, store.takeChanges(), [reach]);
      const part = { reaches: [reach], levelsOf: () => compact, largestOf: () => padding, raster: false };
      culler.setStageRows(getStoreStageRows([part], 1, stages, lod));
      culler.cull({ ...createView(), levels: Mat4.zero(), levelCount: stages });
      const counts = new Uint32Array(await culler.counts.readAsync(0, culler.regionCount * 4));
      culler.destroy();
      return counts[3];
    };
    // drawn at its stage by its spheres' reach; without a sphere larger than the member's reach culled
    expect(await drawn(largest)).toBe(1);
    expect(await drawn(0)).toBe(0);
  }, 60_000);

  it("tests an instance against the pyramid by its stage's corrected reach: a coarse sphere poking out is drawn", async () => {
    // a copy at the coarsest stage (its spheres `scale` times the member's largest) on the view's axis,
    // an occluder between its member's sphere's near side and its stage's spheres'
    // (stage 3 by its ranges: from its own start)
    const scale = compact[3][3];
    expect(scale).toBeGreaterThan(6.9);
    const depth = (1.3 * compact[3][0]) / depthScale;
    const list = createLine(1, 1);
    list.coordinates.set([0, 0, -depth]);
    // the pyramid's test of a sphere: its radius 1.2 times and 1.52 out; the member's reach 1, its stage's `scale`
    const own = 1 * 1.2 + 1.52;
    const stage = scale * 1.2 + 1.52;
    const occluder = depth - (own + stage) / 2;
    const graphics = plugin.canvas3d!.graphics;
    // the view's camera (`createView`)
    const viewMatrix = Mat4.lookAt(Mat4(), Vec3(), Vec3.create(0, 0, -1), Vec3.create(0, 1, 0));
    const proj = Mat4.perspective(Mat4(), -0.5, 0.5, 0.5, -0.5, 1, 4000);
    /** a pyramid of one texel at view distance `at` (depth reversed: 1 at the near plane) over a viewport of a pixel */
    const pyramidOf = (at: number): OcclusionPyramid => {
      const [near, far] = [1, 4000];
      const texture = graphics.resources.texture('image-float32', 'r', 'float', 'nearest');
      texture.load({ array: Float32Array.of(((near * far) / at - near) / (far - near)), width: 1, height: 1 });
      return {
        texture,
        levelCount: 1,
        minLevel: 0,
        width: 1,
        height: 1,
        view: viewMatrix,
        projection: proj,
        near,
        far,
        version: 1,
        now: 0,
        of: 0,
        isSettled: false,
      } as OcclusionPyramid;
    };
    const drawn = async (padding: number) => {
      const store = new ParticlePageStore();
      store.add(1, list, 0, placement);
      const culler = createPagedCuller(graphics.compute!, graphics.resources, { regionRoomShare: 1 });
      culler.sync(store, store.takeChanges(), [1]);
      const part = { reaches: [1], levelsOf: () => compact, largestOf: () => padding, raster: false };
      culler.setStageRows(getStoreStageRows([part], 1, stages, lod));
      const view = { ...createView(), levels: Mat4.zero(), levelCount: stages, secondPhase: false };
      culler.cull(view, pyramidOf(occluder));
      const counts = new Uint32Array(await culler.counts.readAsync(0, culler.regionCount * 4));
      culler.destroy();
      return counts[3];
    };
    // its stage's spheres reach past the occluder: drawn; without spheres larger than its reach hidden behind it
    expect(await drawn(1)).toBe(1);
    expect(await drawn(0)).toBe(0);
  }, 60_000);

  /** `levels` drawing at the stages `own` takes alone (another object's levels the others) */
  const own = (levels: LodLevelsValue, take: (j: number) => boolean) =>
    Object.assign(
      levels.map((l, j) => [l[0], l[1], take(j) ? l[2] : 0, l[3], l[4], l[5]]),
      { pixelSize: levels.pixelSize, radius: levels.radius, dimension: levels.dimension },
    ) as unknown as LodLevelsValue;

  /**
   * `n` copies within 4 Å of 20 Å deep, the targets in turn: a member's records predicted at a stage or two (its
   * copies' sphere small), a view's wants by its distance
   */
  const createCluster = (n: number, targets: number) => {
    const list = createLine(n, targets);
    for (let i = 0; i < n; ++i) list.coordinates.set([(i % 5) - 2, (Math.floor(i / 5) % 5) - 2, -20 - (i % 3)], i * 3);
    return list;
  };

  /**
   * a store of `targets` along the line drawn by merged objects of spheres sharing its cull: an object a list of its
   * members' levels (undefined: not its member, its reach below 0), dispatched by `dispatch`
   */
  function createObjects(
    targets: number,
    objects: ((m: number) => LodLevelsValue | undefined)[],
    list = createLine(1200, targets),
  ) {
    const graphics = plugin.canvas3d!.graphics;
    const store = new ParticlePageStore();
    store.add(1, list, 0, placement);
    const changes = store.takeChanges();
    const n = store.pool.count;
    const empty = () => ({
      written: [],
      released: [],
      members: new Set<number>(),
      freed: [],
      grown: false,
    });
    let shared = true;
    const token = {
      takeChanges: () => (shared ? ((shared = false), changes) : empty()),
      reaches: Array.from({ length: n }, (_, m) => (objects.some((o) => o(m)) ? 1 : -1)),
    };
    const sources: object[] = [];
    /** member `m`'s levels in object `i` set, as its owner's update does */
    const setLevels: ((m: number, levels: LodLevelsValue) => void)[] = [];
    const cullers = objects.map((levelsOf) => {
      const members: MergeableValues[] = [];
      for (let m = 0; m < n; ++m) {
        const values = Spheres.Utils.createValuesSimple(
          Spheres.createEmpty(),
          PD.getDefaultValues(Spheres.Params),
          ColorNames.orange,
          1,
        ) as unknown as MergeableValues;
        ValueCell.update(values.colorType, 'instance');
        ValueCell.update(values.markerType, 'instance');
        const levels = levelsOf(m);
        if (levels) ValueCell.update(values.lodLevels as ValueCell<LodLevelsValue>, levels);
        members.push(values);
      }
      let pending: ReturnType<typeof empty> | typeof changes = changes;
      const paged = {
        source: store,
        takeChanges: () => {
          const taken = pending;
          pending = empty();
          return taken;
        },
        reaches: Array.from({ length: n }, (_, m) => (levelsOf(m) ? 1 : -1)),
        shared: token,
      };
      sources.push(paged);
      const merged = createMergedValues('spheres', members[0], members, true, false, {
        layers: new Map([
          ['tColor', ValueCell.create(createDataArray(store.pageCapacity * StorePageSize, 4, Uint8Array))],
          ['tMarker', ValueCell.create(createDataArray(store.pageCapacity * StorePageSize, 1, Uint8Array))],
        ]),
        paged,
      });
      setLevels.push((m, levels) => {
        ValueCell.update(members[m].lodLevels as ValueCell<LodLevelsValue>, levels);
        merged.sync();
      });
      return createPagedMergedCuller(graphics.compute!, graphics.resources, merged, members, false);
    });
    return { cullers, sources, setLevels, members: n };
  }

  /** `culler`'s view of `view` culled (its kernels ready first), `plane` its camera plane's constant */
  /** the views' numbers, as the renderer's: a moved one another */
  const numberOf = createViewNumbers();
  async function dispatch(culler: MergedCuller, lod: LodView, plane = 0) {
    const { frustum } = createView();
    const cameraPlane = Plane3D.create(Vec3.create(0, 0, -1), plane);
    const view = { ...lod, version: numberOf(Float64Array.of(lod.depthScale, plane), 0) };
    for (let i = 0; i < 500 && !culler.dispatch(cameraPlane, frustum, view); ++i)
      await new Promise((r) => setTimeout(r, 10));
  }

  /**
   * per stage of member `m` the instances `culler`'s lists draw (its records listed with something to draw), those its
   * records draw (with something to draw, listed or not: what the sphere raster reads) and those in the member's region
   * (the records' instance counts)
   */
  async function drawn(culler: MergedCuller, m: number, members: number) {
    const levels = Array.from({ length: stages }, () => ({ uniforms: [] }) as unknown as MultiDrawBaseData);
    const out: { drawn: number; records: number; region: number; listed: boolean }[] = [];
    for (const l of culler.getLists(levels, false)) {
      const { buffer, byteOffset, records } = l.indirect!;
      const words = new Uint32Array(await buffer.readAsync(byteOffset, members * 16));
      const listed = Array.from(records!.subarray(0, l.count)).includes(m);
      const byRecord = words[m * 4] > 0 ? words[m * 4 + 1] : 0;
      out.push({ drawn: listed ? byRecord : 0, records: byRecord, region: words[m * 4 + 1], listed });
    }
    return out;
  }

  it("draws a member's copies by exactly one object of two, the one of each stage's row, at every distance", async () => {
    // member 0 spheres of stages 0 and 1 in object A, of every stage in object B: B's at 2 and 3 alone drawn
    const { cullers, members } = createObjects(1, [
      (m) => (m === 0 ? own(compact, (j) => j < 2) : undefined),
      (m) => (m === 0 ? compact : undefined),
    ]);
    const [a, b] = cullers;
    try {
      await dispatch(a, lod);
      await dispatch(b, lod);
      const [byA, byB] = [await drawn(a, 0, members), await drawn(b, 0, members)];
      let total = 0;
      for (let j = 0; j < stages; ++j) {
        expect(byA[j].region, `stage ${j}`).toBe(byB[j].region);
        expect(byA[j].drawn + byB[j].drawn, `stage ${j}`).toBe(byA[j].region);
        expect(byA[j].records + byB[j].records, `stage ${j}`).toBe(byA[j].region);
        expect((j < 2 ? byA : byB)[j].drawn, `stage ${j}`).toBeGreaterThan(0);
        // predicted in the stage's object alone
        expect((j < 2 ? byB : byA)[j].listed, `stage ${j}`).toBe(false);
        total += byA[j].region;
      }
      expect(total).toBeGreaterThan(700);
    } finally {
      for (const c of cullers) c.destroy();
    }
  }, 120_000);

  it("lets go of an object's stages only while it predicts, another object's view moving", async () => {
    const cooldown = PagedStageTimes.letGoCooldownMs;
    PagedStageTimes.letGoCooldownMs = 100;
    // member 0 object A's, member 1 object B's; each frees the geometry of a stage let go
    const { cullers, sources } = createObjects(
      2,
      [(m) => (m === 0 ? compact : undefined), (m) => (m === 1 ? compact : undefined)],
      createCluster(100, 2),
    );
    const [a, b] = cullers;
    const freed: number[][] = [[], []];
    sources.forEach((paged, i) => setPagedStageHooks(paged, { free: (m) => freed[i].push(m) }));
    const far = { ...lod, depthScale: lod.depthScale * 50, version: 2 };
    const wait = (ms: number) => new Promise((r) => setTimeout(r, ms));
    try {
      await dispatch(a, lod);
      await dispatch(b, lod);
      // A's view moving far for three cooldowns, B not dispatched: A's near stages let go, B's kept
      for (let i = 1; i <= 15; ++i) {
        await wait(20);
        await dispatch(a, far, i * 1e-3);
      }
      expect(freed[0].length).toBeGreaterThan(0);
      expect(freed[1]).toEqual([]);
      // B dispatched again: its stages its wants', let go
      await dispatch(b, far, 0.5);
      for (let i = 1; i <= 10; ++i) {
        await wait(20);
        await dispatch(a, far, 0.5 + i * 1e-3);
      }
      expect(freed[1].length).toBeGreaterThan(0);
      expect(freed[1].every((m) => m === 1)).toBe(true);
    } finally {
      PagedStageTimes.letGoCooldownMs = cooldown;
      for (const c of cullers) c.destroy();
    }
  }, 120_000);

  /** the first `n` of `levels`, the last of them to the end */
  const firstOf = (levels: LodLevelsValue, n: number) =>
    Object.assign(
      levels.slice(0, n).map((l, j) => [l[0], j === n - 1 ? Infinity : l[1], ...l.slice(2)]),
      { pixelSize: levels.pixelSize, radius: levels.radius, dimension: levels.dimension },
    ) as unknown as LodLevelsValue;

  // the last stage of what a member has now, in a view that wants another: none (its one stage), 1, 2 levels
  it.each([
    [0, 50],
    [1, 50],
    [2, 1 / 50],
  ])(
    "never lets go of a member's last stage, made by wants while it had more (now %i levels)",
    async (n, view) => {
      const cooldown = PagedStageTimes.letGoCooldownMs;
      PagedStageTimes.letGoCooldownMs = 100;
      const { cullers, sources, setLevels } = createObjects(2, [() => compact], createCluster(100, 2));
      const [a] = cullers;
      const made: string[] = [];
      const freed: string[] = [];
      setPagedStageHooks(sources[0], {
        make(m, j) {
          made.push(`${m}:${j}`);
          return true;
        },
        free: (m, j) => freed.push(`${m}:${j}`),
      });
      const wait = (ms: number) => new Promise((r) => setTimeout(r, ms));
      try {
        // the stages made by their wants, a view each; then member 0 with the first levels alone
        for (const scale of [1 / 50, 1 / 4, 1, 4, 50])
          await dispatch(a, { ...lod, depthScale: lod.depthScale * scale });
        const last = Math.max(0, n - 1);
        expect(made).toEqual(expect.arrayContaining([`0:${last}`, `1:${last}`]));
        setLevels[0](0, firstOf(compact, n));
        for (let i = 1; i <= 15; ++i) {
          await wait(20);
          await dispatch(a, { ...lod, depthScale: lod.depthScale * view }, i * 1e-3);
        }
        // the other member's, not its last
        expect(freed).toContain(`1:${last}`);
        expect(freed).not.toContain(`0:${last}`);
      } finally {
        PagedStageTimes.letGoCooldownMs = cooldown;
        for (const c of cullers) c.destroy();
      }
    },
    120_000,
  );

  it("tells its owner a waited for view's records, another view culled meanwhile, and again where not told", async () => {
    const { cullers, sources } = createObjects(2, [() => compact], createCluster(100, 2));
    const [a] = cullers;
    const told: string[] = [];
    const wants = {
      version: 1,
      mapping: 1,
      /** the instances by level */
      tell(records: Uint32Array, blocks: number, segments: number, stride: number) {
        const counts = Array.from({ length: blocks }, (_, j) => {
          let n = 0;
          for (let s = 0; s < segments; ++s) n += records[((j * segments + s) * stride) / 4 + 1];
          return n;
        });
        told.push(counts.join());
      },
    };
    Object.assign(sources[0], { wants });
    try {
      // near alone
      await dispatch(a, lod);
      expect(await a.whenTold!()).toBe(true);
      const near = told[told.length - 1];
      expect(a.whenTold!()).toBeUndefined();
      // the read of a far view in flight, then near waited for, far culled again before its records are read back
      await dispatch(a, lod, 1e5);
      const far = a.whenTold!();
      await dispatch(a, lod);
      told.length = 0;
      const made = a.whenTold!();
      await dispatch(a, lod, 2e5);
      expect(await made).toBe(true);
      expect(await far).toBe(true);
      expect(told).toHaveLength(2);
      expect(told[0]).not.toBe(near);
      expect(told[1]).toBe(near);
      // the targets others while it is read: not told, so asked again
      await dispatch(a, lod);
      const other = a.whenTold!();
      wants.mapping += 1;
      expect(await other).toBe(false);
      expect(await a.whenTold!()).toBe(true);
      expect(told[told.length - 1]).toBe(near);
    } finally {
      a.destroy();
    }
  }, 60_000);

  it('writes the lists again where the prediction changed or a still view left some out, else not', async () => {
    const targets = 12;
    const list = createCluster(120, targets);
    // half the targets' copies beside the view on both sides: predicted by their sphere, none drawn
    for (let i = 0; i < 120; ++i) {
      if (i % targets >= targets / 2) list.coordinates[i * 3] = Math.floor(i / targets) % 2 ? 300 : -300;
    }
    const { cullers } = createObjects(targets, [() => compact], list);
    const [a] = cullers;
    // the renderer's: the same level lists every frame, so the culler's lists kept
    const levels = Array.from({ length: stages }, () => ({ uniforms: [] }) as unknown as MultiDrawBaseData);
    const listed = () =>
      a.getLists(levels, false).map((l) => Array.from(l.indirect!.records!.subarray(0, l.count)).sort((x, y) => x - y));
    const count = (of: number[][]) => of.reduce((n, l) => n + l.length, 0);
    const wait = (ms: number) => new Promise((r) => setTimeout(r, ms));
    try {
      await dispatch(a, lod);
      const predicted = listed();
      expect(count(predicted)).toBeGreaterThan(0);
      // a moved view, the same predicted: not written
      const version = a.recordsVersion;
      await dispatch(a, lod, 1e-3);
      expect(listed()).toEqual(predicted);
      expect(a.recordsVersion).toBe(version);
      // at rest: those without instances left out
      for (let i = 0; i < 200 && !a.recordsCompact; ++i) {
        await dispatch(a, lod, 1e-3);
        await wait(10);
      }
      expect(a.recordsCompact).toBe(true);
      expect(count(listed())).toBeLessThan(count(predicted));
      // moved again, the same predicted: all of them, written
      const compacted = a.recordsVersion;
      await dispatch(a, lod, 2e-3);
      expect(listed()).toEqual(predicted);
      expect(a.recordsVersion).toBeGreaterThan(compacted);
      // and nothing drawn of that view again (marks over it alone, a pick): left out once it rested
      await until(() => a.recordsCompact);
      expect(count(listed())).toBeLessThan(count(predicted));
      // from far away the coarser levels alone predicted: written
      await dispatch(a, lod, 1e5);
      expect(listed()[0]).toEqual([]);
      expect(count(listed())).toBeLessThan(count(predicted));
    } finally {
      a.destroy();
    }
  }, 60_000);

  it('counts a make once, a frame wanting its anchor alone none', async () => {
    const { cullers } = createObjects(1, [(m) => (m === 0 ? compact : undefined)], createCluster(100, 1));
    const [a] = cullers;
    // every copy past the coarsest stage's start: its anchor alone wanted, never made by wants
    const coarsest = { ...lod, depthScale: lod.depthScale * 1e4, version: 3 };
    try {
      const made = PagedShareCounts.made;
      for (let i = 0; i < 4; ++i) await dispatch(a, coarsest, i * 1e-3);
      expect(PagedShareCounts.made).toBe(made);
      // near: its stages made at one cull (one write), then nothing more while the same are wanted
      await dispatch(a, lod, 0.1);
      expect(PagedShareCounts.made).toBe(made + 1);
      for (let i = 0; i < 3; ++i) await dispatch(a, lod, 0.2 + i * 1e-3);
      expect(PagedShareCounts.made).toBe(made + 1);
    } finally {
      a.destroy();
    }
  }, 120_000);

  it("makes the view's rows again only where a member's reach changed, not where a sync wrote pages", async () => {
    const graphics = plugin.canvas3d!.graphics;
    const store = new ParticlePageStore();
    store.add(1, createLine(100, 3), 0, placement);
    const culler = createPagedCuller(graphics.compute!, graphics.resources, { regionRoomShare: 1 });
    try {
      culler.sync(store, store.takeChanges(), [1, 1, 1]);
      const version = culler.reachesVersion;
      // a page added: the same reaches
      store.add(2, createLine(100, 3), 100, placement);
      culler.sync(store, store.takeChanges(), [1, 1, 1]);
      expect(culler.reachesVersion).toBe(version);
      // a reach changed
      culler.sync(store, store.takeChanges(), [1, 2, 1]);
      expect(culler.reachesVersion).toBe(version + 1);
    } finally {
      culler.destroy();
    }
  }, 60_000);
});

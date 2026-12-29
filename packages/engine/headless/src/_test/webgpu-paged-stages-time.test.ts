/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author Alexander Rose <alexander.rose@weirdbyte.de>
 */

// @module-tag heavy

import { mkdirSync, writeFileSync } from 'node:fs';
import { join } from 'node:path';
import { afterAll, beforeAll, describe, expect, it } from 'vitest';
import { Frustum3D } from '@molstar/core/math/geometry/primitives/frustum3d';
import { Plane3D } from '@molstar/core/math/geometry/primitives/plane3d';
import { Mat4, Vec3 } from '@molstar/core/math/linear-algebra';
import { now } from '@molstar/core/util/now';
import { CustomProperties } from '@molstar/model/model/custom-property';
import type { ParticleList } from '@molstar/model/model/particles/particle-list';
import { LevelSpread, type LodLevelsValue, type LodView } from '@molstar/graphics/gl/renderable';
import { createPagedCuller } from '@molstar/graphics/gl/compute/paged-cull';
import { getStoreStageRows } from '@molstar/graphics/gl/renderable/paged-stage-rows';
import { getLodPixelLevelsValue, LodNominalRadius } from '@molstar/graphics/geo/geometry/lod-levels';
import {
  ParticlePageStore,
  type StorePlacement,
} from '@molstar/graphics/repr/particles/representation/target/page-store';
import type { HeadlessPluginContext } from '@molstar/engine-headless/context';
import { DefaultPluginSpec } from '@molstar/engine/default-spec';
import { createWebGPUPlugin } from './webgpu-plugin.js';
import { WebGPU } from './webgpu-module.js';

// The cull's time on a store of several kinds (a compact target's sphere levels, a sheet's, a mesh's own ranges): its
// members' stages by the view's four ranges each, by their own levels' ranges with the mesh's, by sphere levels alone
// (the mesh's member a third target's), and by those with a member's stages of two kinds (its near stages one object's,
// its far ones another's: one cull). Bounded: the members' own within 10 % of the view's, the two kinds' within 10 % of
// one's.
// The figures: `MOLSTAR_STAGES_OUT=<folder> pnpm test:native -- webgpu <this file> --mode all`.

const Out = process.env.MOLSTAR_STAGES_OUT;
let plugin: HeadlessPluginContext;

/** `n` particles in a 2,000 Å box (a deterministic scatter), three targets in turn */
function createField(n: number): ParticleList {
  const coordinates = new Float32Array(n * 3);
  for (let i = 0; i < n; ++i) {
    coordinates.set([((i * 7919) % 20011) / 10, ((i * 104729) % 19997) / 10, -((i * 1299709) % 20021) / 10], i * 3);
  }
  return {
    count: n,
    targets: Int32Array.from({ length: n }, (_, i) => 1 + (i % 3)),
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
const pixelSize = 3;
const depthScale = 0.05;
const lod: LodView = { depthScale, pixelSize: 0, version: 1, still: false, spread: 0.5 };
const sphere = (d: number) => getLodPixelLevelsValue(100_000, pixelSize, 1, LodNominalRadius, 1, d);
const mesh = Object.assign(
  [
    [0, 40, 100, 1, 1, 0],
    [40, 300, 50, 1, 1, 100],
    [300, 900, 10, 1, 1, 150],
    [900, Infinity, 4, 1, 1, 160],
  ] as LodLevelsValue[0][],
  { ranges: true },
) as LodLevelsValue;

/** a view from `eye` down -z, a 90° frustum to 6,000 Å; four ranges by distance (the compact target's) */
function createView(eye: Vec3) {
  const view = Mat4.lookAt(Mat4(), eye, Vec3.add(Vec3(), eye, Vec3.create(0, 0, -1)), Vec3.create(0, 1, 0));
  const proj = Mat4.perspective(Mat4(), -1, 1, 1, -1, 1, 6000);
  const frustum = Frustum3D.fromProjectionMatrix(Frustum3D(), Mat4.mul(Mat4(), proj, view));
  const cameraPlane = Plane3D.create(Vec3.create(0, 0, -1), eye[2]);
  const levels = Mat4.zero();
  const ranges = sphere(3);
  for (let j = 0; j < 4; ++j) {
    levels[j * 4] = ranges[j][0] / depthScale;
    levels[j * 4 + 1] = Math.min(ranges[j][1] / depthScale, 1e9);
  }
  return { frustum, cameraPlane, levels, levelCount: 4, spread: LevelSpread };
}

describe.skipIf(!WebGPU.module)("the cull's time by members' stages", () => {
  beforeAll(async () => {
    plugin = await createWebGPUPlugin(DefaultPluginSpec(), { width: 16, height: 16 });
    await plugin.init();
  });
  afterAll(() => plugin?.dispose());

  it("culls by members' own ranges within 10 % of the view's four ranges a member", async () => {
    const graphics = plugin.canvas3d!.graphics;
    const store = new ParticlePageStore();
    store.add(1, createField(3_000_000), 0, placement);
    const reaches = [1, 1, 1];
    const culler = createPagedCuller(graphics.compute!, graphics.resources);
    culler.sync(store, store.takeChanges(), reaches);
    const rowsOf = (kinds: LodLevelsValue[], other?: LodLevelsValue) =>
      getStoreStageRows(
        [
          { reaches, levelsOf: (m) => kinds[m], largestOf: () => 0, raster: false },
          ...(other ? [{ reaches: [1, -1, -1], levelsOf: () => other, largestOf: () => 0, raster: false }] : []),
        ],
        3,
        4,
        lod,
      );
    /** `levels` drawing at the stages `own` takes alone (another object's levels the others) */
    const of = (levels: LodLevelsValue, own: (j: number) => boolean) =>
      Object.assign(
        levels.map((l, j) => [l[0], l[1], own(j) ? l[2] : 0, l[3], l[4], l[5]]),
        { pixelSize: levels.pixelSize, radius: levels.radius, dimension: levels.dimension },
      ) as unknown as LodLevelsValue;
    const scenarios = {
      ranges: undefined,
      'spheres and a mesh': rowsOf([sphere(3), sphere(2), mesh]),
      spheres: rowsOf([sphere(3), sphere(2), sphere(2.5)]),
      'two kinds': rowsOf(
        [of(sphere(3), (j) => j < 2), sphere(2), sphere(2.5)],
        of(sphere(3), (j) => j >= 2),
      ),
    };
    /** the median of a cull's time over a path of views (each culled and finished), after a warm-up */
    const time = async () => {
      const times: number[] = [];
      for (let i = 0; i < 40; ++i) {
        const view = createView(Vec3.create(1000, 1000, 400 + (i % 10) * 30));
        await graphics.waitForGpuCommandsComplete();
        const t = now();
        culler.cull(view);
        await graphics.waitForGpuCommandsComplete();
        if (i >= 10) times.push(now() - t);
      }
      times.sort((a, b) => a - b);
      return times[times.length >> 1];
    };
    const figures: Record<string, number> = {};
    // in turns, each twice: the best of its medians
    for (let round = 0; round < 2; ++round) {
      for (const [name, rows] of Object.entries(scenarios)) {
        culler.setStageRows(rows);
        const ms = await time();
        figures[name] = Math.min(figures[name] ?? Infinity, ms);
      }
    }
    culler.destroy();
    if (Out) {
      mkdirSync(Out, { recursive: true });
      writeFileSync(join(Out, 'cull-time.json'), JSON.stringify(figures, undefined, 2));
    }
    expect(figures['spheres and a mesh']).toBeLessThanOrEqual(figures.ranges * 1.1);
    expect(figures.spheres).toBeLessThanOrEqual(figures.ranges * 1.1);
    expect(figures['two kinds']).toBeLessThanOrEqual(figures.spheres * 1.1);
  }, 300_000);
});

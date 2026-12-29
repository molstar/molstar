/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author Alexander Rose <alexander.rose@weirdbyte.de>
 */

import { Mat4, Vec3, Vec4 } from '@molstar/core/math/linear-algebra';
import { Sphere3D } from '@molstar/core/math/geometry/primitives/sphere3d';
import { ColorNames } from '@molstar/core/util/color/names';
import { ParamDefinition as PD } from '@molstar/core/util/param-definition';
import { ValueCell } from '@molstar/core/util/value-cell';
import { DefaultPluginSpec } from '@molstar/engine/default-spec';
import { BaseGeometry } from '@molstar/graphics/geo/geometry/base';
import { Spheres } from '@molstar/graphics/geo/geometry/spheres/spheres';
import { createTransform } from '@molstar/graphics/geo/geometry/transform-data';
import type { ComputeContext, StorageBuffer } from '@molstar/graphics/gl/compute';
import type { OcclusionPyramid } from '@molstar/graphics/gl/compute/cell-cull';
import { GroupInstances } from '@molstar/graphics/gl/compute/instance-groups';
import { LodView } from '@molstar/graphics/gl/renderable';
import { createMergedValues } from '@molstar/graphics/gl/renderable/merged';
import { createMergedCuller, MergedCullerLimits } from '@molstar/graphics/gl/renderable/merged-culler';
import { afterAll, beforeAll, describe, expect, it, onTestFinished } from 'vitest';
import { cullByGroups } from './instance-groups.js';
import { createView } from './paged-store-scene.js';
import { WebGPU } from './webgpu-module.js';
import { createWebGPUPlugin } from './webgpu-plugin.js';

// The instances of a merged object tested by groups before each is (`instance-groups.ts`): the same drawn as without

let plugin: Awaited<ReturnType<typeof createWebGPUPlugin>>;

/** spheres of radius 1 `at` places, `params` besides the defaults */
function createMember(at: readonly Vec3[], params: Partial<PD.Values<Spheres.Params>> = {}) {
  const spheres = Spheres.create(new Float32Array(3), new Float32Array(1), 1);
  const transforms = new Float32Array(at.length * 16);
  at.forEach((p, i) => {
    Mat4.toArray(Mat4.fromTranslation(Mat4(), p), transforms, i * 16);
  });
  const props = { ...PD.getDefaultValues(Spheres.Params), ...params };
  const transform = createTransform(transforms, at.length, Sphere3D.create(Vec3(), 1), props.cellSize, props.batchSize);
  const simple = BaseGeometry.createSimple(ColorNames.orange as never, 1, transform);
  return Spheres.Utils.createValues(spheres, simple.transform, simple.locationIterator, simple.theme, props);
}

/** moves `member`'s spheres `at` places, as many as they are */
function place(member: ReturnType<typeof createMember>, at: readonly Vec3[]) {
  const transforms = new Float32Array(at.length * 16);
  at.forEach((p, i) => {
    Mat4.toArray(Mat4.fromTranslation(Mat4(), p), transforms, i * 16);
  });
  const { cellSize, batchSize } = PD.getDefaultValues(Spheres.Params);
  createTransform(transforms, at.length, Sphere3D.create(Vec3(), 1), cellSize, batchSize, member);
  ValueCell.update(member.boundingSphere, Sphere3D.create(Vec3.create(10, 5, -250), 300));
}

/** a culler of `members`, by groups from `least` instances on */
function createCuller(members: readonly ReturnType<typeof createMember>[], least = 1) {
  const { graphics } = plugin.canvas3d!;
  const compute = graphics.compute!;
  cullByGroups(least);
  // its records and regions
  const buffers: { [label: string]: StorageBuffer } = {};
  const own: ComputeContext = Object.create(compute, {
    createBuffer: {
      value: (bytes: number, label?: string) => {
        const buffer = compute.createBuffer(bytes, label);
        if (label) buffers[label] = buffer;
        return buffer;
      },
    },
  });
  const values = members as never[];
  const merged = createMergedValues('spheres', values[0], values, true);
  const culler = createMergedCuller(own, graphics.resources, merged, values, true);
  /** the instances drawn, by the records of both phases */
  const readDrawn = async () => {
    const records = new Uint32Array(await buffers['culled draw arguments'].readAsync());
    const indices = new Uint32Array(await buffers['culled instance indices'].readAsync());
    return members
      .flatMap((_, m) => Array.from(indices.subarray(records[m * 5 + 4], records[m * 5 + 4] + records[m * 5 + 1])))
      .sort((a, b) => a - b);
  };
  const cull = async (view: View) => {
    ValueCell.update(merged.values.uLod as ValueCell<Vec4>, Vec4.create(view.range[0], view.range[1], 0, 0));
    // (another culler's else)
    MergedCullerLimits.groupedInstances = least;
    merged.sync();
    culler.sync();
    const lod = { ...LodView(), layerScale: 1 };
    const { cameraPlane, frustum } = createView(view.eye, view.target, view.half);
    const dispatch = () =>
      culler.dispatch(
        cameraPlane,
        frustum,
        lod,
        view.first === undefined ? undefined : createPyramid(view, view.first),
      );
    for (let i = 0; i < 500 && !dispatch(); ++i) await new Promise((r) => setTimeout(r, 10));
    const first = await readDrawn();
    const firstGroups = await culler.readCulledGroups!();
    const hasSecond = culler.dispatchSecond(view.second === undefined ? undefined : createPyramid(view, view.second));
    return { first, firstGroups, hasSecond, both: await readDrawn() };
  };
  return { cull, destroy: culler.destroy };
}

interface View {
  readonly eye: Vec3;
  readonly target: Vec3;
  /** the frustum's half width at a distance of 1 */
  readonly half: number;
  /** the object's distance range (`uLod`) */
  readonly range: readonly [min: number, max: number];
  /** the depth of the frame before's pyramid and of the frame's (reversed: 1 at the near plane), none without */
  readonly first?: number;
  readonly second?: number;
}

/** a pyramid of one texel of `depth` over a viewport of a pixel */
function createPyramid({ eye, target, half }: View, depth: number) {
  const texture = plugin.canvas3d!.graphics.resources.texture('image-float32', 'r', 'float', 'nearest');
  texture.load({ array: Float32Array.of(depth), width: 1, height: 1 });
  return {
    texture,
    levelCount: 1,
    minLevel: 0,
    width: 1,
    height: 1,
    view: Mat4.lookAt(Mat4(), eye, target, Vec3.create(0, 1, 0)),
    projection: Mat4.perspective(Mat4(), -half, half, half, -half, 1, 400),
    near: 1,
    far: 400,
    version: 1,
    now: 0,
    of: 0,
    isSettled: false,
  } as OcclusionPyramid;
}

/** `n` places in rows along z, a row's next to each other */
const inRows = (n: number, x0: number) =>
  Array.from({ length: n }, (_, i) =>
    Vec3.create(x0 + (Math.floor(i / 100) % 8) * 3, Math.floor(i / 800) * 3, -(i % 100) * 2),
  );

const Front: View = { eye: Vec3.create(10, 5, 60), target: Vec3.create(10, 5, 0), half: 0.6, range: [0, 0] };

describe.skipIf(!WebGPU.module)('instances culled by groups', () => {
  beforeAll(async () => {
    plugin = await createWebGPUPlugin(DefaultPluginSpec(), { width: 16, height: 16 });
    await plugin.init();
  });
  afterAll(() => plugin?.dispose());

  it('looks at no group out of view or range, in rows of workgroups too', async () => {
    const { maxWorkgroupsPerDimension } = MergedCullerLimits;
    onTestFinished(() => {
      MergedCullerLimits.maxWorkgroupsPerDimension = maxWorkgroupsPerDimension;
    });
    const members = [createMember(inRows(3000, 0)), createMember(inRows(70, 30)), createMember(inRows(1000, 60))];
    const culler = createCuller(members);
    const groups = Math.ceil(4070 / GroupInstances);
    const all = await culler.cull({ ...Front, half: 5 });
    expect(all.first.length).toBe(4070);
    expect(all.firstGroups).toBe(groups);
    for (const row of [maxWorkgroupsPerDimension, 7, 1]) {
      MergedCullerLimits.maxWorkgroupsPerDimension = row;
      // a part of the rows' depth
      const near = await culler.cull({ ...Front, half: 5, range: [0, 100] });
      expect(near.first.length).toBeGreaterThan(500);
      expect(near.first.length).toBeLessThan(2500);
      expect(near.firstGroups).toBeGreaterThan(near.first.length / GroupInstances);
      expect(near.firstGroups).toBeLessThan(groups);
      const never = await culler.cull({ ...Front, half: 5, range: [1e6, 0] });
      expect(never.first).toEqual([]);
      expect(never.firstGroups).toBe(0);
    }
    culler.destroy();
    expect(plugin.canvas3d!.graphics.takeErrors?.() ?? []).toEqual([]);
  }, 60_000);

  it('draws in the second phase what a group hidden whole in the first holds, drawn a frame before too', async () => {
    const members = [createMember(inRows(1000, 0))];
    const culler = createCuller(members);
    const shown = await culler.cull(Front);
    expect(shown.first.length).toBeGreaterThan(200);
    // all behind the last frame's depth, then all in front of this one's
    const hidden = await culler.cull({ ...Front, first: 1, second: 0 });
    expect(hidden.first.length).toBeLessThan(shown.first.length / 2);
    expect(hidden.firstGroups).toBeLessThan(shown.firstGroups!);
    expect(hidden.both).toEqual(shown.first);
    culler.destroy();
  }, 60_000);

  it('looks for its instances where they moved to', async () => {
    const member = createMember(inRows(1000, 0));
    const culler = createCuller([member]);
    // of each of ten rows those in range
    expect((await culler.cull({ ...Front, half: 5, range: [0, 150] })).first.length).toBe(460);
    // away from the camera, past the range; then the first half of them back
    for (const moved of [1000, 500]) {
      const at = inRows(1000, 0).map((p, i) => (i < moved ? Vec3.create(p[0], p[1], p[2] - 300) : p));
      place(member, at);
      const { first } = await culler.cull({ ...Front, half: 5, range: [0, 150] });
      expect(first.length).toBe(moved === 1000 ? 0 : 230);
    }
    culler.destroy();
  }, 60_000);

  it('tests by groups an object grown past the least for it, not one shrunk below, all drawn', async () => {
    const view: View = { ...Front, half: 5, range: [0, 100], first: 0.01, second: 0 };
    const [a, b] = [createMember(inRows(1000, 0)), createMember(inRows(1000, 0))];
    const [culler, plain] = [createCuller([a], 3000), createCuller([b], Infinity)];
    // more groups than a workgroup of their kernel takes (64), then buffers of less than half as many
    for (const count of [1000, 9000, 20_000, 3100, 500, 5000]) {
      for (const member of [a, b]) place(member, inRows(count, 0));
      const drawn = await culler.cull(view);
      const groups = Math.ceil(count / GroupInstances);
      if (count < 3000) expect(drawn.firstGroups).toBeUndefined();
      else expect(drawn.firstGroups).toBeLessThan(groups);
      const expected = await plain.cull(view);
      expect(expected.both.length).toBeGreaterThan(count / 5);
      expect({ ...drawn, firstGroups: undefined }, `${count}`).toEqual(expected);
    }
    culler.destroy();
    plain.destroy();
    expect(plugin.canvas3d!.graphics.takeErrors?.() ?? []).toEqual([]);
  }, 60_000);

  it('draws what it draws without groups, for views, ranges and depths one after another', async () => {
    let seed = 7;
    const random = () => (seed = (seed * 16807) % 2147483647) / 2147483647;
    const pick = <T>(...of: T[]) => of[Math.floor(random() * of.length)];
    const clip = {
      variant: 'pixel' as const,
      objects: [
        {
          type: 'plane' as const,
          invert: false,
          position: Vec3.create(8, 6, -60),
          rotation: { axis: Vec3.create(1, 0, 0), angle: 35 },
          scale: Vec3.create(1, 1, 1),
          transform: Mat4.identity(),
        },
      ],
    };
    let drawnInSecond = 0;
    for (const params of [{}, { clip }]) {
      const scattered = Array.from({ length: 700 }, () => Vec3.create(random() * 40, random() * 30, -random() * 200));
      const members = [
        createMember(inRows(1500, 0), params),
        createMember(scattered, params),
        createMember(inRows(3, 20), params),
        createMember(inRows(900, 30), params),
      ];
      const [grouped, plain] = [createCuller(members), createCuller(members, Infinity)];
      for (let i = 0; i < 60; ++i) {
        const eye = Vec3.create(random() * 60 - 10, random() * 40, 80 - random() * 160);
        const first = pick(undefined, 0, 0.005, 0.01, 0.03, 1);
        const view: View = {
          eye,
          target: Vec3.create(eye[0] + random() * 20 - 10, eye[1] + random() * 20 - 10, eye[2] - 40),
          half: pick(0.05, 0.4, 1, 5),
          range: pick([0, 0], [0, 60], [40, 90], [100, 0], [1e6, 0], [0, 1e6]),
          first,
          second: pick(undefined, 0, 0.004, 0.02, 1),
        };
        const a = await grouped.cull(view);
        const b = await plain.cull(view);
        expect(b.firstGroups).toBeUndefined();
        expect({ ...a, firstGroups: undefined }, `view ${i}`).toEqual(b);
        if (b.both.length > b.first.length) drawnInSecond += 1;
      }
      grouped.destroy();
      plain.destroy();
    }
    expect(drawnInSecond).toBeGreaterThan(10);
    expect(plugin.canvas3d!.graphics.takeErrors?.() ?? []).toEqual([]);
  }, 120_000);
});

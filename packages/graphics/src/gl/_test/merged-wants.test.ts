/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author Alexander Rose <alexander.rose@weirdbyte.de>
 */

import { afterEach, beforeEach, describe, expect, it, vi } from 'vitest';
import { ValueCell } from '@molstar/core/util';
import { Mat4, Vec3, Vec4 } from '@molstar/core/math/linear-algebra';
import { Frustum3D } from '@molstar/core/math/geometry/primitives/frustum3d';
import { Plane3D } from '@molstar/core/math/geometry/primitives/plane3d';
import { Sphere3D } from '@molstar/core/math/geometry/primitives/sphere3d';
import type { CullKind } from '@molstar/graphics/gl/compute/latest-reads';
import { LodView } from '@molstar/graphics/gl/renderable';
import {
  createMergedWantsTeller,
  type MergedWantsHost,
  MergedWantsTimes,
} from '@molstar/graphics/gl/renderable/merged-wants';
import { createFakeBuffers } from '../compute/_test/fake-buffers.js';

/** a finer level to 1,000 Å, a coarser one from there on */
const TwoLevels = Object.assign(
  [
    [0, 1000, 0, 1, 1],
    [1000, Infinity, 0, 1, 1],
  ],
  { ranges: true, fade: 0 },
);

/** the levels told of one member with copies at `distances` from the camera, in an object drawn from `min` to `max` */
function tell(distances: readonly number[], max: number, min = 0) {
  const told: { level: number; distance: number }[] = [];
  const spheres = Float32Array.from(distances.flatMap((d) => [0, 0, -d, 1]));
  const far = Math.max(...distances);
  const host = {
    merged: {
      values: {
        uLod: ValueCell.create(Vec4.create(min, max, 0, 0)),
        uObjectTransform: ValueCell.create(Mat4.identity()),
      },
      cullLevels: () => undefined,
      wants: {
        finest: Uint8Array.of(1),
        count: 1,
        version: 1,
        made: false,
        byInstance: true,
        levels: TwoLevels,
        want: (_: number[], levels: number[], ds: number[]) =>
          levels.forEach((level, i) => told.push({ level, distance: ds[i] })),
      },
    },
    members: [{ instanceCount: ValueCell.create(distances.length) }],
    memberCull: [
      {
        boundingSphere: ValueCell.create(Sphere3D.create(Vec3.create(0, 0, -far / 2), far / 2 + 1)),
        uObjectTransform: ValueCell.create(Mat4.identity()),
      },
    ],
    getMemberGrid: () => undefined,
    getCutSpheres: () => spheres,
    getCutSpreads: () => new Float32Array(distances.length).fill(1),
  } as unknown as MergedWantsHost;
  const frustum = Frustum3D.fromProjectionMatrix(Frustum3D(), Mat4.perspective(Mat4(), -1, 1, 1, -1, 1, 10000));
  const plane = Plane3D.create(Vec3.create(0, 0, -1), 0);
  createMergedWantsTeller(host).tellWants(plane, frustum, LodView());
  return told;
}

describe('what a view wants of an object with a lod range', () => {
  it('is told by a copy in the range, whichever comes first', () => {
    // both within the finest level, the first one past the object's end
    expect(tell([800, 50], 300)).toEqual([{ level: 0, distance: 49 }]);
    expect(tell([50, 800], 300)).toEqual([{ level: 0, distance: 49 }]);
  });

  it('is not told by copies past it alone', () => {
    expect(tell([800, 600], 300)).toEqual([]);
  });

  it('is not told by a copy before it', () => {
    // the one drawn is past the finest level's end: nothing finer wanted
    expect(tell([50, 1200], 5000, 1100)).toEqual([]);
    expect(tell([50, 900], 5000, 800)).toEqual([{ level: 0, distance: 899 }]);
  });
});

describe('what a view the GPU culled wants', () => {
  beforeEach(() => void vi.useFakeTimers({ toFake: ['setTimeout', 'clearTimeout', 'performance', 'hrtime'] }));
  afterEach(() => void vi.useRealTimers());

  /** an object culled on the GPU, a still view's lists kept till another is culled into the same buffer */
  function createCulled() {
    const { compute, pending, createBuffer, land } = createFakeBuffers();
    const buffer = createBuffer(4);
    let version = 0;
    let lists = '';
    /** the frames asked for */
    let asked = 0;
    pending.settled.subscribe(() => void ++asked);
    const told: { distance: number; level: number }[] = [];
    const wants = {
      finest: Uint8Array.of(1),
      count: 1,
      version: 1,
      made: false,
      byInstance: true,
      drawn: true,
      levels: TwoLevels,
      want: (_: number[], levels: number[], distances: number[]) =>
        void told.push({ distance: distances[0], level: levels[0] }),
    };
    const members = [{ instanceCount: ValueCell.create(1) }];
    const teller = createMergedWantsTeller({
      merged: {
        values: {
          uLod: ValueCell.create(Vec4.create(0, 0, 0, 0)),
          uObjectTransform: ValueCell.create(Mat4.identity()),
        },
        cullLevels: () => undefined,
        wants,
      },
      members,
      culler: {
        nearest: {
          get version() {
            return version;
          },
          range: { buffer, byteOffset: 0, byteLength: 4 },
          getDistances: (data: ArrayBuffer) => new Float32Array(data),
        },
      },
      rasterOnly: false,
      compute,
      pending,
    } as unknown as MergedWantsHost);
    /** a view of copies at `distance` culled, a while after the one before */
    const cull = (distance: number, kind: CullKind = 'frame') => {
      vi.advanceTimersByTime(MergedWantsTimes.byInstanceMs);
      teller.dispatchTold(kind, LodView(), () => {
        if (lists === `${distance},${kind}`) return true;
        lists = `${distance},${kind}`;
        version += 1;
        new Float32Array(buffer.words.buffer)[0] = distance;
        return true;
      });
    };
    return {
      teller,
      told,
      wants,
      members,
      cull,
      land,
      /** what the frame drawn asked for read, and what that asks for */
      async settle() {
        await Promise.resolve();
        await land();
        await land();
      },
      get asked() {
        return asked;
      },
    };
  }

  it('is told of the frame alone, a frame of two culls too, and asks for none', async () => {
    const culled = createCulled();
    // a view reached in one step: illumination culls it for its input, then again for its thickness
    culled.cull(50);
    culled.cull(70, 'view');
    await culled.settle();
    expect(culled.told).toEqual([{ distance: 50, level: 0 }]);
    expect(culled.asked).toBe(0);
  });

  it('is told of the last frame, those before replaced where a read is under way', async () => {
    const culled = createCulled();
    for (const d of [50, 60, 70, 80]) {
      culled.cull(d);
      await Promise.resolve();
    }
    await culled.settle();
    expect(culled.told.map((t) => t.distance)).toEqual([50, 80]);
    expect(culled.asked).toBe(0);
  });

  it('is told once while the view stands, and again by another version of the wants or once let go', async () => {
    const { cull, settle, told, wants, teller } = createCulled();
    for (let i = 0; i < 3; ++i) {
      cull(50);
      await settle();
    }
    expect(told.length).toBe(1);
    // the levels made or let go since
    wants.version += 1;
    cull(50);
    await settle();
    expect(told.length).toBe(2);
    teller.forgetCulled();
    cull(50);
    await settle();
    expect(told.length).toBe(3);
  });

  it('is not told of where nothing is wanted any more', async () => {
    const { cull, settle, told, wants } = createCulled();
    cull(50);
    wants.count = 0;
    cull(60);
    await settle();
    expect(told).toEqual([]);
  });

  it('is told by the next frame, asked for, where the members are others by then', async () => {
    const culled = createCulled();
    culled.cull(50);
    culled.members.push({ instanceCount: ValueCell.create(1) });
    await culled.settle();
    expect(culled.told).toEqual([]);
    expect(culled.asked).toBe(1);
    culled.members.pop();
    culled.cull(50);
    await culled.settle();
    expect(culled.told.length).toBe(1);
    expect(culled.asked).toBe(1);
  });

  it('is told of a primed view where asked, not of an image or another view else', async () => {
    const { cull, settle, told, teller, land } = createCulled();
    cull(80, 'view');
    cull(90, 'image');
    await settle();
    expect(told).toEqual([]);
    const primed = teller.whenCullTold();
    await land();
    expect(await primed).toBe(true);
    expect(told.map((t) => t.distance)).toEqual([90]);
    expect(teller.whenCullTold()).toBeUndefined();
  });
});

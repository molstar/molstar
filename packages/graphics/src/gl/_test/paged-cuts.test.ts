/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author Alexander Rose <alexander.rose@weirdbyte.de>
 */

import { describe, expect, it } from 'vitest';
import { Mat4, Quat, Vec3 } from '@molstar/core/math/linear-algebra';
import { Plane3D } from '@molstar/core/math/geometry/primitives/plane3d';
import { Clip } from '@molstar/core/util/clip';
import type { InstanceCut } from '../renderable.js';
import { cutsPages } from '../renderable/paged-cuts.js';

type Box = readonly [number, number, number, number, number, number];

function createPages(pages: readonly (Box | undefined)[], reach: number, transform = Mat4.identity()) {
  const boxes = new Float32Array(pages.length * 6).fill(NaN);
  pages.forEach((b, p) => b && boxes.set(b, p * 6));
  return { boxes, pageCount: pages.length, reach, transform };
}

/** a camera at the origin along `direction`, its near plane at `distance` */
const near = (direction: Vec3, distance: number) =>
  ({
    ownPlane: Plane3D.create(Vec3.normalize(Vec3(), direction), 0),
    distance,
    clipObjects: undefined,
    clipIndex: -1,
  }) as unknown as InstanceCut;

describe("a cap's cut of a page store's copies", () => {
  const z = Vec3.create(0, 0, 1);
  // a slab of particles from 100 to 110 along z, wide across: its sphere reaches far before it
  const slab: Box = [-500, -500, 100, 500, 500, 110];

  it('is by the boxes of the pages and the reach of the copies, not their spheres', () => {
    const pages = createPages([undefined, slab], 5);
    expect(cutsPages(pages, near(z, 90))).toBe(false);
    expect(cutsPages(pages, near(z, 96))).toBe(true);
    expect(cutsPages(pages, near(z, 114))).toBe(true);
    expect(cutsPages(pages, near(z, 116))).toBe(false);
    // askew it reaches the box's corners
    expect(cutsPages(pages, near(Vec3.create(1, 0, 1), 90))).toBe(true);
  });

  it('does not take the space between two pages', () => {
    const pages = createPages([slab, [-500, -500, 300, 500, 500, 310]], 5);
    expect(cutsPages(pages, near(z, 200))).toBe(false);
    expect(cutsPages(pages, near(z, 305))).toBe(true);
  });

  it('follows the transform of the object, its scale the reach too', () => {
    const transform = Mat4.fromTranslation(Mat4(), Vec3.create(0, 0, 50));
    Mat4.scale(transform, transform, Vec3.create(2, 2, 2));
    // 250 to 270, the reach 10
    const pages = createPages([slab], 5, transform);
    for (const [d, cut] of [
      [105, false],
      [239, false],
      [241, true],
      [279, true],
      [281, false],
    ] as const) {
      expect(cutsPages(pages, near(z, d)), `${d}`).toBe(cut);
    }
    // turned: along x
    const turned = Mat4.fromQuat(Mat4(), Quat.setAxisAngle(Quat(), Vec3.create(0, 1, 0), Math.PI / 2));
    expect(cutsPages(createPages([slab], 5, turned), near(Vec3.create(1, 0, 0), 90))).toBe(false);
    expect(cutsPages(createPages([slab], 5, turned), near(Vec3.create(1, 0, 0), 105))).toBe(true);
  });

  it('is by the spheres of the pages at a clip object, inverted or not', () => {
    const objects = (at: number, invert: boolean) =>
      Clip.getClip({
        variant: 'pixel',
        objects: [
          {
            type: 'sphere',
            invert,
            position: Vec3.create(0, 0, at),
            rotation: { axis: Vec3.create(1, 0, 0), angle: 0 },
            scale: Vec3.create(20, 20, 20),
            transform: Mat4.identity(),
          },
        ],
      }).objects;
    const pages = createPages([[-5, -5, 100, 5, 5, 110]], 5);
    const cut = (at: number, invert: boolean) =>
      cutsPages(pages, { ...near(z, -1), clipObjects: objects(at, invert), clipIndex: 0 } as InstanceCut);
    for (const invert of [false, true]) {
      expect(cut(105, invert)).toBe(true);
      expect(cut(400, invert)).toBe(false);
    }
  });
});

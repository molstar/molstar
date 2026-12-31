/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author Alexander Rose <alexander.rose@weirdbyte.de>
 */

import { describe, expect, it } from 'vitest';
import { ValueCell } from '@molstar/core/util';
import { Mat4, Vec3 } from '@molstar/core/math/linear-algebra';
import { Sphere3D } from '@molstar/core/math/geometry';
import { createMemberInstanceSpheres, type MemberInstanceSpheresHost } from '../renderable/merged-instance-spheres.js';
import { getLevelSpread, LevelSpread } from '../renderable.js';

describe("a merged object's members' instances", () => {
  it("are spread by the view's share, made again where it changes", () => {
    const at = [Vec3.create(3.0625, 7.0625, 0.0625), Vec3.create(40.0625, 0.0625, 9.0625)];
    const transform = new Float32Array(32);
    at.forEach((p, i) => Mat4.toArray(Mat4.fromTranslation(Mat4(), p), transform, i * 16));
    const member = {
      aTransform: ValueCell.create(transform),
      instanceCount: ValueCell.create(2),
      invariantBoundingSphere: ValueCell.create(Sphere3D.create(Vec3(), 1)),
    };
    const { getCutSpreads } = createMemberInstanceSpheres({
      merged: { values: { uObjectTransform: ValueCell.create(Mat4.identity()) } },
      members: [member],
      memberCull: [],
      pending: [false],
      indexOrders: [undefined],
      isIndexBuilt: () => false,
    } as unknown as MemberInstanceSpheresHost);
    for (const spread of [LevelSpread, 1, 0, LevelSpread]) {
      const expected = at.map((p) => Math.fround(getLevelSpread(p[0], p[1], p[2], spread)));
      expect([...getCutSpreads(0, spread)], `${spread}`).toEqual(expected);
      if (spread > 0) expect(expected[0]).not.toBe(expected[1]);
    }
  });
});

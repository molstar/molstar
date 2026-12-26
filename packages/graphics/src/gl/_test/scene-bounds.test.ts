/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

import { Sphere3D } from '@molstar/core/math/geometry/primitives/sphere3d';
import { Vec3 } from '@molstar/core/math/linear-algebra';
import { ValueCell } from '@molstar/core/util/value-cell';
import { describe, expect, it } from 'vitest';
import type { GraphicsRenderable } from '../renderable.js';
import { calculateBoundingSphere } from '../scene.js';

const renderable = (x: number, y: number, z: number, radius: number, addition = false, visible = true) =>
  ({
    state: { visible, addition },
    values: {
      drawCount: ValueCell.create(1),
      boundingSphere: ValueCell.create(Sphere3D.create(Vec3.create(x, y, z), radius)),
    },
  }) as unknown as GraphicsRenderable;

const bounds = (rs: GraphicsRenderable[], onlyVisible = false) => calculateBoundingSphere(rs, Sphere3D(), onlyVisible);

describe('the scene’s bounds', () => {
  const content = [renderable(0, 0, 0, 20), renderable(35, 5, 0, 12), renderable(-10, 30, 8, 9)];

  it('an addition never makes them smaller, nor moves their center; gone, they are as before', () => {
    const before = bounds(content);
    // axes through the content, a little out of it on each side (where one boundary of all came out smaller)
    for (const r of [5, 20, 30, 45, 90]) {
      const s = bounds([...content, renderable(8, 8, 2, r, true)]);
      expect(Vec3.distance(s.center, before.center)).toBe(0);
      expect(s.radius).toBeGreaterThanOrEqual(before.radius);
      // it is in them whole
      expect(Vec3.distance(s.center, Vec3.create(8, 8, 2)) + r).toBeLessThanOrEqual(s.radius + 1e-6);
    }
    const after = bounds(content);
    expect([after.radius, ...after.center]).toEqual([before.radius, ...before.center]);
  });

  it('additions alone are the bounds; a hidden one is none of the visible ones', () => {
    const alone = bounds([renderable(5, 0, 0, 10, true)]);
    expect(alone.radius).toBeCloseTo(10, 5);
    expect(alone.center[0]).toBeCloseTo(5, 5);
    const hidden = bounds([...content, renderable(0, 0, 0, 500, true, false)], true);
    expect(hidden.radius).toBe(bounds(content, true).radius);
  });
});

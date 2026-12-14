/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author Alexander Rose <alexander.rose@weirdbyte.de>
 */

import { describe, expect, it } from 'vitest';
import { OrderedSet } from '../../../data/int/ordered-set.js';
import { Vec3 } from '../../linear-algebra/3d/vec3.js';
import { getBoundary } from '../boundary.js';
import { BoundaryHelper } from '../boundary-helper.js';
import { Sphere3D } from '../primitives/sphere3d.js';

/** `n` points on a jittered line along x (elongated: tight spheres need the points), radii 1 to 2 */
function points(n: number, offset = 0) {
  const x: number[] = [];
  const y: number[] = [];
  const z: number[] = [];
  const radius: number[] = [];
  let seed = 7;
  const rand = () => {
    seed = (seed * 16807) % 2147483647;
    return seed / 2147483647;
  };
  for (let i = 0; i < n; ++i) {
    x.push(offset + i * 1.5);
    y.push(rand() - 0.5);
    z.push(rand() - 0.5);
    radius.push(1 + rand());
  }
  return { x, y, z, radius, indices: OrderedSet.ofBounds(0, n) };
}

/** Whether `s` covers every ball of `data` (within float tolerance) */
function coversBalls(s: Sphere3D, data: ReturnType<typeof points>, withRadius = true) {
  for (let i = 0; i < data.x.length; ++i) {
    const d = Vec3.distance(s.center, Vec3.create(data.x[i], data.y[i], data.z[i]));
    if (d + (withRadius ? data.radius[i] : 0) > s.radius + 1e-4) return false;
  }
  return true;
}

describe('boundary extrema', () => {
  it('keeps few points with radii as extrema, with their largest radius', () => {
    const data = points(6);
    const { sphere } = getBoundary(data);
    expect(sphere.extrema?.length).toBe(6);
    expect(sphere.extremaRadius).toBe(Math.max(...data.radius));
    expect(coversBalls(sphere, data)).toBe(true);
  });

  it('keeps few points without radii as extrema, without a radius', () => {
    const data = points(6);
    const { sphere } = getBoundary({ ...data, radius: undefined });
    expect(sphere.extrema?.length).toBe(6);
    expect(sphere.extremaRadius).toBeUndefined();
  });

  it("bounds few points by their balls' box, its center the sphere's, about as tight as the directions' sphere", () => {
    for (const n of [1, 6, 50, 98]) {
      const data = points(n);
      const { box, sphere } = getBoundary(data);
      const lo = (c: number[]) => Math.min(...c.map((v, i) => v - data.radius[i]));
      const hi = (c: number[]) => Math.max(...c.map((v, i) => v + data.radius[i]));
      expect(Array.from(box.min)).toEqual([lo(data.x), lo(data.y), lo(data.z)]);
      expect(Array.from(box.max)).toEqual([hi(data.x), hi(data.y), hi(data.z)]);
      expect(Array.from(sphere.center)).toEqual([0, 1, 2].map((i) => (box.min[i] + box.max[i]) / 2));
      expect(coversBalls(sphere, data)).toBe(true);
      expect(sphere.extrema?.length).toBe(n);
      // the sphere of the helper's 49 directions (what units of more points get)
      const helper = new BoundaryHelper('98');
      helper.reset();
      const p = Vec3();
      for (let i = 0; i < n; ++i)
        helper.includePositionRadius(Vec3.set(p, data.x[i], data.y[i], data.z[i]), data.radius[i]);
      helper.finishedIncludeStep();
      for (let i = 0; i < n; ++i)
        helper.radiusPositionRadius(Vec3.set(p, data.x[i], data.y[i], data.z[i]), data.radius[i]);
      expect(sphere.radius).toBeLessThanOrEqual(helper.getSphere().radius * 1.05);
    }
  });

  it('keeps no more extrema than distinct points', () => {
    // 300 points, many of them extreme in several directions
    const data = points(300);
    const { sphere } = getBoundary({ ...data, radius: undefined });
    const extrema = sphere.extrema!;
    expect(extrema.length).toBeLessThanOrEqual(98);
    const keys = new Set(extrema.map((e) => `${e[0]},${e[1]},${e[2]}`));
    expect(keys.size).toBe(extrema.length);
  });

  it('keeps equal points once, -0 as 0, in their first order', () => {
    const helper = new BoundaryHelper('98');
    helper.reset();
    const ps = [Vec3.create(1, 2, 3), Vec3.create(-0, 0, 0), Vec3.create(0, -0, 0), Vec3.create(1, 2, 3)];
    for (const p of ps) helper.includePosition(p);
    helper.finishedIncludeStep();
    for (const p of ps) helper.radiusPosition(p);
    const extrema = helper.getSphere().extrema!;
    expect(extrema.length).toBe(2);
    const keys = extrema.map((e) => `${e[0] + 0},${e[1] + 0},${e[2] + 0}`).sort();
    expect(keys).toEqual(['0,0,0', '1,2,3']);
  });

  it('a union of spheres of few points with radii covers their balls', () => {
    const a = points(6);
    const b = points(5, 30);
    const sa = getBoundary(a).sphere;
    const sb = getBoundary(b).sphere;
    const helper = new BoundaryHelper('98');
    helper.reset();
    helper.includeSphere(sa);
    helper.includeSphere(sb);
    helper.finishedIncludeStep();
    helper.radiusSphere(sa);
    helper.radiusSphere(sb);
    const union = helper.getSphere();
    expect(coversBalls(union, a)).toBe(true);
    expect(coversBalls(union, b)).toBe(true);
    // tighter than the union of the two spheres
    const loose = Sphere3D.expandBySphere(Sphere3D(), sa, sb);
    expect(union.radius).toBeLessThan(loose.radius);
  });
});

describe("a boundary helper's sphere extents", () => {
  it('include a sphere as the sphere itself does, with extrema, an extrema radius or neither', () => {
    const a = getBoundary(points(40)).sphere;
    const b = getBoundary(points(25, 30)).sphere;
    const plain = Sphere3D.create(Vec3.create(4, 9, -3), 5);
    const balls = Sphere3D.setExtrema(
      Sphere3D.create(Vec3.create(-8, 0, 0), 6),
      [Vec3.create(-12, 0, 0), Vec3.create(-4, 1, 0)],
      2,
    );
    const spheres = [a, b, plain, balls];

    const direct = new BoundaryHelper('98');
    for (const s of spheres) direct.includeSphere(s);
    direct.finishedIncludeStep();
    for (const s of spheres) direct.radiusSphere(s);

    const kept = new BoundaryHelper('98');
    const extents = spheres.map((s) => kept.getSphereExtents(s));
    // read again into the same extents: as made anew
    kept.getSphereExtents(a, extents[1]);
    kept.getSphereExtents(b, extents[1]);
    for (const e of extents) kept.includeExtents(e);
    kept.finishedIncludeStep();
    for (const s of spheres) kept.radiusSphere(s);

    const x = direct.getSphere();
    const y = kept.getSphere();
    expect(Array.from(y.center)).toEqual(Array.from(x.center));
    expect(y.radius).toBe(x.radius);
    expect(y.extrema).toEqual(x.extrema);
  });
});

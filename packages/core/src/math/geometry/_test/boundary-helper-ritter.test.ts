/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

import { describe, expect, it } from 'vitest';
import { isBounded, itWithin } from '@molstar/test-harness/timing';
import { Vec3 } from '../../linear-algebra/3d/vec3.js';
import { BoundaryHelper } from '../boundary-helper.js';
import type { Sphere3D } from '../primitives/sphere3d.js';

interface Cloud {
  readonly x: Float64Array;
  readonly y: Float64Array;
  readonly z: Float64Array;
  readonly radius?: Float64Array;
}

function random(seed: number) {
  let s = seed;
  return () => {
    s = (s * 16807) % 2147483647;
    return s / 2147483647;
  };
}

type Shape = 'box' | 'slab' | 'ball' | 'one' | 'collinear' | 'duplicates';

/** `n` points of `shape`, offset from the origin, seeded; radii 0.5 to 2.5 when `withRadius` */
function cloud(shape: Shape, n: number, seed: number, withRadius: boolean): Cloud {
  const rand = random(seed);
  const x = new Float64Array(n);
  const y = new Float64Array(n);
  const z = new Float64Array(n);
  const radius = withRadius ? new Float64Array(n) : undefined;
  const [ox, oy, oz] = [rand() * 100 - 50, rand() * 100 - 50, rand() * 100 - 50];
  // the collinear cloud's direction, along no axis
  const dir = Vec3.normalize(Vec3(), Vec3.create(rand() + 0.1, rand() + 0.1, rand() + 0.1));
  for (let i = 0; i < n; ++i) {
    let a = 0;
    let b = 0;
    let c = 0;
    switch (shape) {
      case 'box':
        [a, b, c] = [rand() * 40, rand() * 30, rand() * 20];
        break;
      case 'slab':
        [a, b, c] = [rand() * 80, rand() * 60, rand() * 0.5];
        break;
      case 'ball':
        // rejection sampling in the unit ball, scaled
        do {
          [a, b, c] = [rand() * 2 - 1, rand() * 2 - 1, rand() * 2 - 1];
        } while (a * a + b * b + c * c > 1);
        [a, b, c] = [a * 25, b * 25, c * 25];
        break;
      case 'one':
        break;
      case 'collinear': {
        const t = rand() * 50;
        [a, b, c] = [dir[0] * t, dir[1] * t, dir[2] * t];
        break;
      }
      case 'duplicates': {
        // four distinct points, each many times
        const k = Math.floor(rand() * 4);
        [a, b, c] = [k * 3, (k % 2) * 5, k === 3 ? 7 : 0];
        break;
      }
    }
    x[i] = a + ox;
    y[i] = b + oy;
    z[i] = c + oz;
    if (radius) radius[i] = 0.5 + rand() * 2;
  }
  return { x, y, z, radius };
}

const p = Vec3();

/** The helper's two passes over `data`, as its callers make them */
function bound(helper: BoundaryHelper, data: Cloud) {
  const { x, y, z, radius } = data;
  const n = x.length;
  helper.reset();
  // a pass per case, the position set in place: the loop as lean as a caller's
  if (radius) {
    for (let i = 0; i < n; ++i) {
      p[0] = x[i];
      p[1] = y[i];
      p[2] = z[i];
      helper.includePositionRadius(p, radius[i]);
    }
  } else {
    for (let i = 0; i < n; ++i) {
      p[0] = x[i];
      p[1] = y[i];
      p[2] = z[i];
      helper.includePosition(p);
    }
  }
  helper.finishedIncludeStep();
  if (radius) {
    for (let i = 0; i < n; ++i) {
      p[0] = x[i];
      p[1] = y[i];
      p[2] = z[i];
      helper.radiusPositionRadius(p, radius[i]);
    }
  } else {
    for (let i = 0; i < n; ++i) {
      p[0] = x[i];
      p[1] = y[i];
      p[2] = z[i];
      helper.radiusPosition(p);
    }
  }
  return { sphere: helper.getSphere(), box: helper.getBox() };
}

/** The most a point (or ball) of `data` reaches outside `s` (≤ 0: all inside) */
function overreach(s: Sphere3D, data: Cloud) {
  let worst = -Infinity;
  for (let i = 0; i < data.x.length; ++i) {
    Vec3.set(p, data.x[i], data.y[i], data.z[i]);
    const d = Vec3.distance(s.center, p) + (data.radius ? data.radius[i] : 0) - s.radius;
    if (d > worst) worst = d;
  }
  return worst;
}

const Shapes: Shape[] = ['box', 'slab', 'ball', 'one', 'collinear', 'duplicates'];
const Seeds = [1, 7, 42, 1234, 99991];
/** Float tolerance for coordinates up to ~150 */
const Eps = 1e-9;

describe("BoundaryHelper('ritter')", () => {
  const ritter = new BoundaryHelper('ritter');
  const fine = new BoundaryHelper('98');

  it('holds every point and ball of seeded clouds, degenerate ones included', () => {
    for (const shape of Shapes) {
      for (const withRadius of [false, true]) {
        for (const seed of Seeds) {
          for (const n of [1, 2, 17, 1000]) {
            const data = cloud(shape, n, seed, withRadius);
            const { sphere } = bound(ritter, data);
            expect(overreach(sphere, data), `${shape} n=${n} seed=${seed} radius=${withRadius}`).toBeLessThan(Eps);
          }
        }
      }
    }
  });

  it("has a radius within 20 % of the 98 directions' sphere", () => {
    for (const shape of Shapes) {
      for (const withRadius of [false, true]) {
        for (const seed of Seeds) {
          const data = cloud(shape, 1000, seed, withRadius);
          const r = bound(ritter, data).sphere.radius;
          const r98 = bound(fine, data).sphere.radius;
          const what = `${shape} seed=${seed} radius=${withRadius}: ${r} against ${r98}`;
          expect(r, what).toBeLessThanOrEqual(r98 * 1.2 + Eps);
          expect(r, what).toBeGreaterThanOrEqual(r98 * 0.8 - Eps);
        }
      }
    }
  });

  it('bounds one point by a zero sphere about it, one ball by itself', () => {
    const one = cloud('one', 1, 3, false);
    const at = Vec3.create(one.x[0], one.y[0], one.z[0]);
    const { sphere } = bound(ritter, one);
    expect(sphere.radius).toBe(0);
    expect(Vec3.distance(sphere.center, at)).toBe(0);

    const s = bound(ritter, { ...one, radius: new Float64Array([2]) }).sphere;
    expect(s.radius).toBeCloseTo(2, 12);
    expect(Vec3.distance(s.center, at)).toBeLessThan(1e-12);
  });

  it('boxes the cloud and its balls exactly, keeps its extrema inside the sphere, and forgets a cloud on reset', () => {
    for (const withRadius of [false, true]) {
      const data = cloud('box', 500, 5, withRadius);
      const { sphere, box } = bound(ritter, data);
      const min = [Infinity, Infinity, Infinity];
      const max = [-Infinity, -Infinity, -Infinity];
      for (let i = 0; i < data.x.length; ++i) {
        const q = [data.x[i], data.y[i], data.z[i]];
        const ri = data.radius ? data.radius[i] : 0;
        for (let k = 0; k < 3; ++k) {
          min[k] = Math.min(min[k], q[k] - ri);
          max[k] = Math.max(max[k], q[k] + ri);
        }
      }
      for (let k = 0; k < 3; ++k) {
        expect(box.min[k]).toBeCloseTo(min[k], 9);
        expect(box.max[k]).toBeCloseTo(max[k], 9);
      }
      for (const e of sphere.extrema ?? []) {
        expect(Vec3.distance(e, sphere.center)).toBeLessThanOrEqual(sphere.radius + Eps);
      }
      expect(sphere.extrema?.length).toBeGreaterThan(0);
    }

    bound(ritter, cloud('ball', 100, 11, true));
    expect(bound(ritter, cloud('one', 1, 11, false)).sphere.radius).toBe(0);
  });

  itWithin('bounds 100 k positions in under 2 ms', (within) => {
    const data = cloud('box', 100_000, 17, false);
    const helper = new BoundaryHelper('ritter');
    // the paths warmed up before the timed run
    if (isBounded(within)) for (let i = 0; i < 5; ++i) bound(helper, data);
    const { sphere } = within(2, () => bound(helper, data));
    expect(overreach(sphere, data)).toBeLessThan(Eps);
  });
});

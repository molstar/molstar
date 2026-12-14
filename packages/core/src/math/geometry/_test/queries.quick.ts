/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

// The geometry queries made once per item in a loop allocate nothing warm. By hand, never in CI:
// `npx vitest run -c packages/core/vitest.perf.config.ts`.

import { quickCase } from '@molstar/test-harness/quick';
import { describe, expect, inject, it } from 'vitest';
import { PCG } from '@molstar/core/data/util/hash-functions';
import { Vec3 } from '../../linear-algebra/3d/vec3.js';
import { DistanceFieldRayHit, intersectDistanceField } from '../distance-field-ray.js';
import { SphereGrid } from '../lookup3d/sphere-grid.js';
import { MeshRayHit, MeshRayLookup } from '../mesh-ray.js';
import { Ray3D } from '../primitives/ray3d.js';

const zero = () => inject('perfThreshold');

describe('queries allocate nothing', () => {
  it('SphereGrid overlaps', ({ task }) => {
    const rng = new PCG(1);
    // whole numbers: the engine boxes a fraction passed to a call it does not inline, which is not the query's
    const at = Int32Array.from({ length: 3000 }, () => 60 * rng.float());
    const grid = new SphereGrid(2);
    for (let i = 0; i < 1000; ++i) grid.add(at[3 * i], at[3 * i + 1], at[3 * i + 2], i % 100 === 0 ? 8 : 1);
    let hits = 0;
    const { r } = quickCase(task, 'SphereGrid overlaps', (i) => {
      const k = 3 * (i % 999);
      if (grid.overlaps(at[k] + 1, at[k + 4], at[k + 2], 1, 0.5)) hits++;
    });
    expect(hits).toBeGreaterThan(0);
    expect(r.bytesPerStep, r.note).toBeLessThanOrEqual(zero());
  });
  it('MeshRayLookup intersect', ({ task }) => {
    const rng = new PCG(2);
    const count = 1000;
    const vertices = new Float32Array(9 * count);
    for (let i = 0; i < count; ++i) {
      const at = [0, 1, 2].map(() => 20 * rng.float());
      for (let k = 0; k < 9; ++k) vertices[9 * i + k] = at[k % 3] + 3 * rng.float();
    }
    const indices = Uint32Array.from({ length: 3 * count }, (_, i) => i);
    const lookup = new MeshRayLookup({ vertices, indices, triangleCount: count });
    const at = () => Vec3.create(20 * rng.float(), 20 * rng.float(), 20 * rng.float());
    const rays = Array.from({ length: 500 }, () => Ray3D.create(at(), at()));
    const hit = MeshRayHit();
    let hits = 0;
    const { r } = quickCase(task, 'MeshRayLookup intersect', (i) => {
      if (lookup.intersect(hit, rays[i % 500])) hits++;
    });
    expect(hits).toBeGreaterThan(0);
    expect(r.bytesPerStep, r.note).toBeLessThanOrEqual(zero());
  });
  it('intersectDistanceField', ({ task }) => {
    const rng = new PCG(3);
    const size = [17, 17, 17];
    const values = Float32Array.from(
      { length: 17 ** 3 },
      (_, i) => Math.hypot((i % 17) - 8, (Math.floor(i / 17) % 17) - 8, Math.floor(i / 289) - 8) - 5,
    );
    const grid = { size, origin: [0, 0, 0], spacing: [1, 1, 1], values };
    const at = () => Vec3.create(30 * rng.float() - 7, 30 * rng.float() - 7, 30 * rng.float() - 7);
    const center = Vec3.create(9, 7, 8);
    const rays = Array.from({ length: 500 }, (_, i) => {
      const origin = at();
      return Ray3D.create(origin, Vec3.sub(Vec3(), i % 2 === 0 ? center : at(), origin));
    });
    const hit = DistanceFieldRayHit();
    let hits = 0;
    const { r } = quickCase(task, 'intersectDistanceField', (i) => {
      if (intersectDistanceField(hit, rays[i % 500], grid)) hits++;
    });
    expect(hits).toBeGreaterThan(0);
    expect(r.bytesPerStep, r.note).toBeLessThanOrEqual(zero());
  });
});

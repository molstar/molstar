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
import { SphereGrid } from '../lookup3d/sphere-grid.js';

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
});

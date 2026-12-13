/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author Alexander Rose <alexander.rose@weirdbyte.de>
 */

import { describe, expect, it } from 'vitest';
import { Box3D } from '@molstar/core/math/geometry/primitives/box3d';
import { Vec3 } from '@molstar/core/math/linear-algebra';
import { getDenseFieldResolution, getReasonableResolution } from '../common.js';

describe('getDenseFieldResolution', () => {
  it("keeps a small box's resolution", () => {
    const box = Box3D.create(Vec3.create(0, 0, 0), Vec3.create(100, 80, 60));
    expect(getDenseFieldResolution(box, 0.5)).toBe(0.5);
  });

  it("coarsens a sparse structure's box to at most 1e8 cells", () => {
    // a 2000 Å box at auto quality's 3 Å of a sparse structure: 3e8 cells, about 1.2 GB a f32 array
    const box = Box3D.create(Vec3.create(0, 0, 0), Vec3.create(2000, 2000, 2000));
    expect(getReasonableResolution(box, 3)).toBe(3);
    const resolution = getDenseFieldResolution(box, 3);
    const cells = Math.ceil(2000 / resolution + 2) ** 3;
    expect(cells).toBeLessThanOrEqual(1e8);
    expect(cells).toBeGreaterThan(0.99e8);
  });

  it('counts the padded grid: a box past 1e8 cells only with its padding', () => {
    // 1500 × 1500 × 200 Å at 2 Å (its largest slice within `getReasonableResolution`'s): 5.8e7 cells with a cell a
    // side; padded by 60 Å a side 1.07e8
    const box = Box3D.create(Vec3.create(0, 0, 0), Vec3.create(1500, 1500, 200));
    expect(getDenseFieldResolution(box, 2)).toBe(2);
    const resolution = getDenseFieldResolution(box, 2, 60);
    expect(resolution).toBeGreaterThan(2);
    const cells = [1500, 1500, 200].reduce((c, s) => c * Math.ceil((s + 2 * (60 + resolution)) / resolution), 1);
    expect(cells).toBeLessThanOrEqual(1e8);
  });
});

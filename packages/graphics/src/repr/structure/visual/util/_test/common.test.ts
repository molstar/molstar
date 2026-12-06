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
    expect(resolution).toBeCloseTo(Math.cbrt(80), 10);
    expect(Box3D.volume(box) / resolution ** 3).toBeCloseTo(1e8, 0);
  });
});

/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author Alexander Rose <alexander.rose@weirdbyte.de>
 */

import { describe, expect, it } from 'vitest';
import { Box3D } from '@molstar/core/math/geometry/primitives/box3d';
import { Vec3 } from '@molstar/core/math/linear-algebra';
import {
  getBlobClusteringBytes,
  getBlobClusteringSize,
  getBlobGridSegmentRecords,
  getBlobVec4s,
} from '../blob-surface.js';

describe('getBlobClusteringBytes', () => {
  const box = Box3D.create(Vec3.create(0, 0, 0), Vec3.create(100, 60, 40));

  it("counts the cells of the clustering's grid", () => {
    const size = getBlobClusteringSize(box, 5000, 8);
    const { cellCount } = getBlobGridSegmentRecords([{ atomStart: 0, atomCount: 5000, box }], 8);
    expect(size).toEqual({ cells: cellCount, atoms: 5000 });
    expect(getBlobClusteringSize(box, 0, 8)).toEqual({ cells: 0, atoms: 0 });
  });

  it('bounds the atoms, the cells and the blobs of the shape', () => {
    // as many groups as the fewer of cells and atoms
    expect(getBlobClusteringBytes({ cells: 10, atoms: 1000 })).toBe(16 * 1000);
    expect(getBlobClusteringBytes({ cells: 100_000, atoms: 1000 })).toBe(4 * 100_001);
    // spherical harmonics of degree 6: 288 B a blob
    expect(16 * getBlobVec4s(6)).toBe(288);
    expect(getBlobClusteringBytes({ cells: 2000, atoms: 1000 }, 6)).toBe(288 * 1000);
  });
});

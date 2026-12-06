/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author Alexander Rose <alexander.rose@weirdbyte.de>
 */

import { describe, expect, it } from 'vitest';
import { OrderedSet } from '@molstar/core/data/int/ordered-set';
import { SortedArray } from '@molstar/core/data/int/sorted-array';
import { Box3D } from '@molstar/core/math/geometry/primitives/box3d';
import { getBlobSurfaceAtoms } from '../blob-surface-gpu.js';

describe('getBlobSurfaceAtoms', () => {
  const x = [0, 1, 2, 3, 4];
  const y = [10, 11, 12, 13, 14];
  const z = [20, 21, 22, 23, 24];
  const radius = (i: number) => 1 + i / 10;
  const box = Box3D();

  it('packs the positions and radii of an interval, no groups where the ids are the places', () => {
    const atoms = getBlobSurfaceAtoms({ indices: OrderedSet.ofBounds(1, 4), x, y, z, id: [0, 1, 2] }, box, radius);
    expect(atoms.count).toBe(3);
    expect(Array.from(atoms.data)).toEqual([1, 11, 21, 1.1, 2, 12, 22, 1.2, 3, 13, 23, 1.3].map(Math.fround));
    expect(atoms.maxRadius).toBeCloseTo(1.3);
    expect(atoms.groups).toBeUndefined();
  });

  it('packs the atoms of a sorted array, the groups their ids by place where any differs', () => {
    const indices = SortedArray.ofSortedArray([0, 2, 4]);
    const atoms = getBlobSurfaceAtoms({ indices, x, y, z, id: [0, 1, 7] }, box, radius);
    expect(Array.from(atoms.data)).toEqual([0, 10, 20, 1, 2, 12, 22, 1.2, 4, 14, 24, 1.4].map(Math.fround));
    expect(Array.from(atoms.groups!)).toEqual([0, 1, 7]);
    expect(getBlobSurfaceAtoms({ indices, x, y, z }, box, radius).groups).toBeUndefined();
  });
});

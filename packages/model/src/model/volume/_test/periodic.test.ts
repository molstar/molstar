/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

import { describe, expect, it } from 'vitest';
import { Mat4, Vec3 } from '@molstar/core/math/linear-algebra';
import { CustomProperties } from '../../custom-property.js';
import { Volume } from '../volume.js';
import { Dims, grid } from './grid-test-util.js';

const spacing = Vec3.create(2, 3, 4);
const orthogonal = Mat4.fromScaling(Mat4(), spacing);
const at = (m: Mat4, x: number, y: number, z: number) => Mat4.setTranslation(Mat4.clone(m), Vec3.create(x, y, z));
const skewed = Mat4.fromBasis(Mat4(), Vec3.create(2, 0, 0), Vec3.create(-3, 3, 0), Vec3.create(1, -2, 4));
const Transforms: Record<string, Mat4> = {
  'at 0': orthogonal,
  'from an origin': at(orthogonal, 1000, -700, 350),
  // a grid centred on 0 along x, and one that ends there: no size left of it
  'from a negative origin': at(orthogonal, -Dims[0], -3 * Dims[1], -4 * Dims[2]),
  skewed,
  'skewed, from an origin': at(skewed, 55, 66, -77),
};

/** Unit cells given out of order, none at the range's first corner */
const Cells = [Vec3.create(1, 0, 0), Vec3.create(0, 1, 0), Vec3.create(-1, 0, 2), Vec3.create(0, 0, 1)];

function createVolume(transform: Mat4): Volume {
  const linear = Mat4.setTranslation(Mat4.clone(transform), Vec3.zero());
  return {
    grid: { ...grid([2, 1, 0]), transform: { kind: 'matrix', matrix: transform }, periodicity: 'xyz' },
    instances: Cells.map((c) => {
      const t = Vec3.transformMat4(Vec3(), Vec3.mul(Vec3(), c, Vec3.ofArray(Dims)), linear);
      return { transform: Mat4.fromTranslation(Mat4(), t) };
    }),
    sourceData: { kind: 'test', name: 'test', data: {} } as never,
    customProperties: new CustomProperties(),
    _propertyData: Object.create(null),
    _localPropertyData: Object.create(null),
  };
}

describe('the unit cells of a periodic volume', () => {
  for (const [name, transform] of Object.entries(Transforms)) {
    it(`are those its instances are moved by: a grid ${name}`, () => {
      const volume = createVolume(transform);
      const { min, max } = Volume.getPeriodicRange(volume)!;
      expect([...min].map((v) => v + 0)).toEqual([-1, 0, 0]);
      expect([...max].map((v) => v + 0)).toEqual([2, 2, 3]);

      const mapping = Volume.getPeriodicMapping(volume)!;
      const [nx, ny, nz] = Dims;
      const local = [nx - 1, 2, 3] as const;
      const { space } = volume.grid.cells;
      for (let i = 0; i < Cells.length; ++i) {
        const [a, b, c] = Vec3.sub(Vec3(), Cells[i], min);
        expect(mapping.get(a * nx + local[0], b * ny + local[1], c * nz + local[2]), `instance ${i}`).toEqual({
          instance: i,
          cell: space.dataOffset(...local),
        });
      }
      // a unit cell of the range without an instance
      expect(mapping.get(0, 0, 0)).toBeUndefined();
    });
  }
});

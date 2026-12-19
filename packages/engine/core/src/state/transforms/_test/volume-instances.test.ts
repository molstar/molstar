/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

import { expect, it } from 'vitest';
import { Mat4, Vec3 } from '@molstar/core/math/linear-algebra';
import { Grid, Volume } from '@molstar/model/model/volume';
import { PluginStateObject as SO } from '../../objects.js';
import { VolumeInstances } from '../volume/ops.js';

it("a periodic range's instances are whole grids apart along its axes, whatever its origin", () => {
  const matrix = Mat4.fromBasis(Mat4(), Vec3.create(2, 0, 0), Vec3.create(-1, 3, 0), Vec3.create(0, 0, 4));
  Mat4.setTranslation(matrix, Vec3.create(100, -50, 25));
  const grid: Grid = { ...Grid.One, transform: { kind: 'matrix', matrix }, periodicity: 'xyz' };
  const volume = { grid, instances: [], _localPropertyData: {} } as unknown as Volume;
  const params = {
    mode: 'periodicRange',
    transforms: [],
    periodicRange: { min: Vec3.create(-1, 0, 0), max: Vec3.create(1, 2, 1) },
  };
  const { data } = (VolumeInstances.definition.apply as any)({ a: new SO.Volume.Data(volume), params }, {}) as {
    data: Volume;
  };
  const [nx, ny] = grid.cells.space.dimensions;
  const translations = data.instances.map((i) => [...Mat4.getTranslation(Vec3(), i.transform)].map((v) => v + 0));
  expect(translations).toEqual([
    [-2 * nx, 0, 0],
    [-2 * nx - ny, 3 * ny, 0],
    [0, 0, 0],
    [-ny, 3 * ny, 0],
  ]);
  // and read back as the range asked for
  const { min, max } = Volume.getPeriodicRange(data)!;
  expect([[...min], [...max]].map((v) => v.map((x) => x + 0))).toEqual([
    [-1, 0, 0],
    [1, 2, 1],
  ]);
});

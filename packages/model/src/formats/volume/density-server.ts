/**
 * Copyright (c) 2018-2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 * @author Alexander Rose <alexander.rose@weirdbyte.de>
 */

import type { DensityServer_Data_Database } from '@molstar/io/reader/cif/schema/density-server';
import type { Volume } from '@molstar/model/model/volume';
import { Task } from '@molstar/core/task';
import { SpacegroupCell, Box3D } from '@molstar/core/math/geometry';
import { Mat4, Tensor, Vec3 } from '@molstar/core/math/linear-algebra';
import type { ModelFormat } from '../format.js';
import { CustomProperties } from '@molstar/model/model/custom-property';

/** A block of a density server's answer as its samples and where they stand, with no `Volume` made of it */
export interface DensityServerGrid {
  /** How many samples there are along the cell's a, b and c */
  dimensions: Vec3;
  /** Which of a, b and c (0, 1, 2) the values run along, the fastest first */
  axisOrder: Vec3;
  cell: SpacegroupCell;
  /** The box of the samples in the cell's fractional coordinates, along a, b and c */
  fractionalBox: Box3D;
  /** `'xyz'` where the box is of whole cells, so the samples repeat */
  periodicity: 'none' | 'xyz';
  /** The samples, in `axisOrder` */
  values: Float32Array;
}

export function getDensityServerGrid(source: DensityServer_Data_Database): DensityServerGrid {
  const { volume_data_3d_info: info, volume_data_3d: data } = source;
  const cell = SpacegroupCell.create(
    info.spacegroup_number.value(0) || 'P 1',
    Vec3.ofArray(info.spacegroup_cell_size.value(0)),
    Vec3.scale(Vec3.zero(), Vec3.ofArray(info.spacegroup_cell_angles.value(0)), Math.PI / 180),
  );

  // the sample count, the origin and the dimensions are in "axis order" and need to be reordered
  const axisOrder = Vec3.ofArray(info.axis_order.value(0));
  const normalizeOrder = Tensor.convertToCanonicalAxisIndicesFastToSlow(axisOrder);
  const origin = Vec3.ofArray(normalizeOrder(info.origin.value(0)));
  const size = Vec3.ofArray(normalizeOrder(info.dimensions.value(0)));

  return {
    dimensions: Vec3.ofArray(normalizeOrder(info.sample_count.value(0))),
    axisOrder,
    cell,
    fractionalBox: Box3D.create(origin, Vec3.add(Vec3.zero(), origin, size)),
    periodicity: Vec3.isInteger(size) ? 'xyz' : 'none',
    values: data.values.toArray({ array: Float32Array }) as Float32Array,
  };
}

export function volumeFromDensityServerData(
  source: DensityServer_Data_Database,
  params?: Partial<{ label: string; entryId: string }>,
): Task<Volume> {
  return Task.create<Volume>('Create Volume', async (ctx) => {
    const { volume_data_3d_info: info } = source;
    const { dimensions, axisOrder, cell, fractionalBox, periodicity, values } = getDensityServerGrid(source);
    const space = Tensor.Space(dimensions, Tensor.invertAxisOrder(axisOrder), Float32Array);

    return {
      label: params?.label,
      entryId: params?.entryId,
      grid: {
        transform: { kind: 'spacegroup', cell, fractionalBox },
        cells: Tensor.create(space, Tensor.Data1(values)),
        stats: {
          min: info.min_sampled.value(0),
          max: info.max_sampled.value(0),
          mean: info.mean_sampled.value(0),
          sigma: info.sigma_sampled.value(0),
        },
        periodicity,
      },
      instances: [{ transform: Mat4.identity() }],
      sourceData: DscifFormat.create(source),
      customProperties: new CustomProperties(),
      _propertyData: Object.create(null),
      _localPropertyData: Object.create(null),
    };
  });
}

//

export { DscifFormat };

type DscifFormat = ModelFormat<DensityServer_Data_Database>;

namespace DscifFormat {
  export function is(x?: ModelFormat): x is DscifFormat {
    return x?.kind === 'dscif';
  }

  export function create(dscif: DensityServer_Data_Database): DscifFormat {
    return { kind: 'dscif', name: dscif._name, data: dscif };
  }
}

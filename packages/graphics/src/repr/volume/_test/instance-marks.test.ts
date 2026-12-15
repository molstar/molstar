/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

import { describe, expect, it } from 'vitest';
import { OrderedSet, SortedArray } from '@molstar/core/data/int';
import { Mat4, Tensor, Vec3 } from '@molstar/core/math/linear-algebra';
import { MarkerAction } from '@molstar/core/util/marker-action';
import { ParamDefinition as PD } from '@molstar/core/util/param-definition';
import { CustomProperties } from '@molstar/model/model/custom-property';
import { Volume } from '@molstar/model/model/volume';
import { getIsosurfaceParams, IsosurfaceRepresentation } from '../isosurface.js';

function createTestVolume(instanceCount: number): Volume {
  const space = Tensor.Space([4, 4, 4], [2, 1, 0], Float32Array);
  const data = space.create();
  space.set(data, 2, 2, 2, 1);
  return {
    grid: {
      transform: { kind: 'matrix', matrix: Mat4.identity() },
      cells: Tensor.create(space, data),
      stats: { min: 0, max: 1, mean: 0, sigma: 1 },
    },
    instances: Array.from({ length: instanceCount }, (_, i) => ({
      transform: Mat4.fromTranslation(Mat4(), Vec3.create(10 * i, 0, 0)),
    })),
    sourceData: { kind: 'test', name: 'test', data: {} } as any,
    customProperties: new CustomProperties(),
    _propertyData: Object.create(null),
    _localPropertyData: Object.create(null),
  };
}

// a mark an instance (`instanceGranularity`)
describe('the instances marked of a volume', () => {
  const isoValue = Volume.IsoValue.absolute(0.5);
  const instances = (...i: number[]) => SortedArray.ofSortedArray(i) as unknown as OrderedSet<Volume.InstanceIndex>;

  it.each([
    ['an isosurface', (volume: Volume) => Volume.Isosurface.Loci(volume, isoValue, instances(1, 4))],
    ['a whole volume', (volume: Volume) => Volume.Loci(volume, instances(1, 4))],
  ])('are those of the loci, not next to each other: %s', async (_, getLoci) => {
    const volume = createTestVolume(5);
    const repr = IsosurfaceRepresentation({} as any, getIsosurfaceParams);
    const props = {
      ...PD.getDefaultValues(getIsosurfaceParams({} as any, volume)),
      isoValue,
      visuals: ['solid' as const],
      tryUseGpu: false,
      instanceGranularity: true,
    };
    await repr.createOrUpdate(props, volume).run();
    expect(repr.mark(getLoci(volume), MarkerAction.Select)).toBe(true);
    const { tMarker } = repr.renderObjects[0].values;
    expect([...tMarker.ref.value.array.slice(0, 5)].map((m) => m > 0)).toEqual([false, true, false, false, true]);
    repr.destroy();
  });
});

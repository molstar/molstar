/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

// The kinds' adapters (plugin › Selection › A selection of any kind): a part kept across a rebuild only on the same
// data (a volume's cell array, a shape's source and groups), never on other data of the same size.

import { Mat4, Tensor } from '@molstar/core/math/linear-algebra';
import { Shape } from '@molstar/model/model/shape';
import { Volume } from '@molstar/model/model/volume/volume';
import { describe, expect, it } from 'vitest';
import { KindAdapters } from '../kinds.js';

function volume(n = 4, data?: Float32Array): Volume {
  const space = Tensor.Space([n, n, n], [0, 1, 2], Float32Array);
  const cells = Tensor.create(space, data ?? (space.create() as Float32Array));
  return {
    ...Volume.One,
    grid: {
      transform: { kind: 'matrix', matrix: Mat4.identity() },
      cells,
      stats: { min: 0, max: 1, mean: 0, sigma: 1 },
    },
    instances: [{ transform: Mat4.identity() }],
    _propertyData: Object.create(null),
    _localPropertyData: Object.create(null),
  };
}
const shape = (source: unknown, groups = 5) =>
  Shape.create(
    's',
    source,
    {} as never,
    () => 0 as never,
    () => 1,
    () => '',
    groups,
    [Mat4.identity()],
  );

const V = KindAdapters.volume;
const S = KindAdapters.shape;

describe('remap on a rebuild', () => {
  it('a volume: kept on a copy sharing its cells (a decorator); dropped on another volume of the same size', () => {
    const v = volume();
    const part = V.fromInput({ node: 'm', cells: [[0, 3]] }, v, 'cell')!;
    const copy = { ...v, instances: [...v.instances] };
    expect(V.count(V.remap(part, copy)!).words).toBe('4 volume cells');
    expect(V.remap(part, volume())).toBeUndefined();
  });

  it('a shape: kept from the same source and groups; dropped from new data, or other groups', () => {
    const source = {};
    const part = S.fromInput({ node: 's', groups: [1] }, shape(source), 'group')!;
    expect(S.count(S.remap(part, shape(source))!).words).toBe('1 shape group');
    expect(S.remap(part, shape({}))).toBeUndefined();
    expect(S.remap(part, shape(source, 7))).toBeUndefined();
  });
});

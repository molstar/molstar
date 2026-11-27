/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

// The kinds' adapters (plugin › Selection › A selection of any kind): a part kept across a rebuild only on the same
// data (a volume's cell array, a shape's source and groups), never on other data of the same size; parts validated
// against their data's size; a whole volume less a few cells kept as intervals.

import { Mat4 } from '@molstar/core/math/linear-algebra';
import { Tensor } from '@molstar/core/math/linear-algebra';
import { OrderedSet } from '@molstar/core/data/int/ordered-set';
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

describe('parts within their data', () => {
  it('indices past the data refused; a huge range never expanded', () => {
    const v = volume();
    expect(() => V.fromInput({ node: 'm', cells: [[0, 1e9]] }, v, 'cell')).toThrow(
      expect.objectContaining({ code: 'struct.selection.bad-part' }),
    );
    expect(() => S.fromInput({ node: 's', groups: [5] }, shape({}), 'group')).toThrow(
      expect.objectContaining({ code: 'struct.selection.bad-part' }),
    );
    // a range is an interval, whatever its length
    const all = V.fromInput({ node: 'm', cells: [[0, 62]] }, v, 'cell')!;
    expect(V.count(all).words).toBe('63 volume cells');
  });

  it('a whole volume less one cell: intervals, not a cells-sized array', () => {
    const v = volume(64);
    const whole = V.whole(v);
    const less = V.subtract(whole, V.fromInput({ node: 'm', cells: [1000] }, v, 'cell')!);
    expect(V.count(less).words).toBe(`${64 ** 3 - 1} volume cells`);
    // two runs, each an interval: no array of the volume's size
    const elements = (less as Volume.Cell.Loci).elements;
    expect(elements).toHaveLength(2);
    for (const e of elements) expect(typeof e.indices).toBe('number');
  });
});

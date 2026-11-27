/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

import { describe, expect, it } from 'vitest';
import { OrderedSet, SortedArray } from '@molstar/core/data/int';
import { Mat4 } from '@molstar/core/math/linear-algebra';
import { Loci } from '../loci.js';
import { Particle, type ParticleList } from '../particles/particle-list.js';
import { Shape, ShapeGroup } from '../shape/shape.js';
import { Volume } from '../volume/volume.js';
import { grid } from '../volume/_test/grid-test-util.js';

describe('Loci.GranularityOptions', () => {
  it('lists only the instance granularities under With Symmetry (perf-audit-2 04/B6)', () => {
    // an option is [value, label] or [value, label, group]
    const groups = new Map(Loci.GranularityOptions.map((o) => [o[0], (o as string[])[2]]));
    for (const k of ['residue', 'chain', 'entity', 'model', 'operator', 'element', 'structure'] as const) {
      expect(groups.get(k), k).toBeUndefined();
    }
    for (const k of ['residueInstances', 'chainInstances', 'elementInstances'] as const) {
      expect(groups.get(k), k).toBe('With Symmetry');
    }
  });
});

// The levels of the other kinds (selection's per-kind granularities): each acts on its kind only
describe('Loci.applyGranularity, a volume, a shape and a particle list', () => {
  const volume = (segmented = false): Volume => {
    const g = grid([0, 1, 2], Float32Array, [4, 4, 4], (i) => (i < 2 ? 1 : 2));
    const v: Volume = {
      ...Volume.One,
      grid: g,
      instances: [{ transform: Mat4.identity() }, { transform: Mat4.identity() }],
      _propertyData: Object.create(null),
      _localPropertyData: Object.create(null),
    };
    if (segmented) {
      // value 1: segment 7; value 2: segments 8 and 9
      Volume.Segmentation.set(v, {
        segments: new Map(),
        sets: new Map([
          [1, new Set([7 as Volume.SegmentIndex])],
          [2, new Set([8, 9] as Volume.SegmentIndex[])],
        ]),
        bounds: {},
        labels: {},
      });
    }
    return v;
  };
  const cells = (v: Volume, indices: number[], instance = 0) =>
    Volume.Cell.Loci(v, [
      {
        indices: SortedArray.ofSortedArray(indices) as OrderedSet<Volume.CellIndex>,
        instances: OrderedSet.ofSingleton(instance as Volume.InstanceIndex),
      },
    ]);

  it('a volume: cell as picked; segment its segments (as it is without a segmentation); volume the whole', () => {
    const v = volume(true);
    const picked = cells(v, [0, 63]);
    expect(Loci.applyGranularity(picked, 'cell')).toBe(picked);
    const seg = Loci.applyGranularity(picked, 'segment') as Volume.Segment.Loci;
    expect(seg.kind).toBe('segment-loci');
    expect(OrderedSet.toArray(seg.elements[0].segments)).toEqual([7, 8, 9]);
    const plain = cells(volume(), [0]);
    expect(Loci.applyGranularity(plain, 'segment')).toBe(plain);
    const whole = Loci.applyGranularity(picked, 'volume') as Volume.Loci;
    expect(whole.kind).toBe('volume-loci');
    expect(OrderedSet.size(whole.instances)).toBe(2);
    expect(Loci.applyGranularity(seg, 'volume').kind).toBe('volume-loci');
  });

  it('a shape: group as picked; instance every group of the picked instances; shape the whole', () => {
    const shape = Shape.create(
      's',
      {},
      {} as never,
      () => 0 as never,
      () => 1,
      () => '',
      5,
      [Mat4.identity(), Mat4.identity()],
    );
    const picked = ShapeGroup.Loci(shape, [{ ids: OrderedSet.ofSingleton(2), instance: 1 }]);
    expect(Loci.applyGranularity(picked, 'group')).toBe(picked);
    const inst = Loci.applyGranularity(picked, 'instance') as ShapeGroup.Loci;
    expect(inst.groups).toHaveLength(1);
    expect(inst.groups[0].instance).toBe(1);
    expect(OrderedSet.size(inst.groups[0].ids)).toBe(5);
    expect(Loci.applyGranularity(picked, 'shape')).toEqual(Shape.Loci(shape));
  });

  it('a particle list: particle as picked; particleList every particle', () => {
    const particles = { count: 6 } as ParticleList;
    const picked = Particle.Loci(particles, OrderedSet.ofSingleton(4));
    expect(Loci.applyGranularity(picked, 'particle')).toBe(picked);
    const all = Loci.applyGranularity(picked, 'particleList') as Particle.Loci;
    expect(OrderedSet.size(all.indices)).toBe(6);
  });

  it('each level returns the other kinds as they are; the structure levels leave a volume’s cells and particles', () => {
    const v = cells(volume(), [1]);
    const particles = Particle.Loci({ count: 3 } as ParticleList, OrderedSet.ofSingleton(1));
    for (const level of ['group', 'instance', 'shape', 'particle', 'particleList'] as const) {
      expect(Loci.applyGranularity(v, level), level).toBe(v);
    }
    for (const level of ['cell', 'segment', 'volume', 'group', 'instance', 'shape', 'residue', 'chain'] as const) {
      expect(Loci.applyGranularity(particles, level), level).toBe(particles);
    }
  });

  it('the picking options stay the structure levels (v5’s menu)', () => {
    const values = Loci.GranularityOptions.map((o) => o[0]);
    for (const k of ['cell', 'segment', 'volume', 'group', 'instance', 'shape', 'particle', 'particleList'])
      expect(values).not.toContain(k);
  });
});

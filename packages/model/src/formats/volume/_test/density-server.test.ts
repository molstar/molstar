/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

import { describe, expect, it } from 'vitest';
import { CIF } from '@molstar/io/reader/cif';
import { getDensityServerGrid, volumeFromDensityServerData } from '../density-server.js';

/** What the block says along a, b and c */
const Samples = [2, 3, 4];
const Origin = [0.25, 0.5, -0.125];
const Size = [0.5, 0.25, 0.75];

const vector = (name: string, v: number[]) => v.map((x, i) => `_volume_data_3d_info.${name}[${i}] ${x}`);

/** A sample's value, by its place along a, b and c */
const sample = (a: number, b: number, c: number) => 100 * a + 10 * b + c;

/** A block whose values run along `order`, the fastest axis first */
async function block(order: number[], size = Size) {
  const along = (v: number[]) => order.map((axis) => v[axis]);
  const [n0, n1, n2] = along(Samples);
  const values: number[] = [];
  for (let k = 0; k < n2; k++) {
    for (let j = 0; j < n1; j++) {
      for (let i = 0; i < n0; i++) {
        const at = [0, 0, 0];
        at[order[0]] = i;
        at[order[1]] = j;
        at[order[2]] = k;
        values.push(sample(at[0], at[1], at[2]));
      }
    }
  }
  const text = [
    'data_em',
    ...vector('axis_order', order),
    ...vector('origin', along(Origin)),
    ...vector('dimensions', along(size)),
    ...vector('sample_count', along(Samples)),
    '_volume_data_3d_info.spacegroup_number 1',
    ...vector('spacegroup_cell_size', [10, 20, 30]),
    ...vector('spacegroup_cell_angles', [90, 90, 120]),
    '_volume_data_3d_info.min_sampled 0',
    '_volume_data_3d_info.max_sampled 123',
    '_volume_data_3d_info.mean_sampled 60',
    '_volume_data_3d_info.sigma_sampled 5',
    'loop_',
    '_volume_data_3d.values',
    ...values,
  ].join('\n');
  const parsed = await CIF.parseText(text).run();
  if (parsed.isError) throw new Error(parsed.message);
  return CIF.schema.densityServer(parsed.result.blocks[0]);
}

describe('a density server block', () => {
  it.each([[[0, 1, 2]], [[2, 1, 0]], [[1, 2, 0]]])('is the same volume in the axis order %j', async (order) => {
    const source = await block(order);
    const grid = getDensityServerGrid(source);

    expect(Array.from(grid.dimensions)).toEqual(Samples);
    expect(Array.from(grid.axisOrder)).toEqual(order);
    expect(Array.from(grid.cell.size)).toEqual([10, 20, 30]);
    expect(Array.from(grid.fractionalBox.min)).toEqual(Origin);
    expect(Array.from(grid.fractionalBox.max)).toEqual([0.75, 0.75, 0.625]);
    expect(grid.periodicity).toBe('none');
    expect(grid.values).toHaveLength(24);

    const volume = await volumeFromDensityServerData(source, { label: 'A', entryId: 'B' }).run();
    expect(volume).toMatchObject({ label: 'A', entryId: 'B', sourceData: { kind: 'dscif', data: source } });
    const { cells, transform, stats, periodicity } = volume.grid;
    expect(transform).toEqual({ kind: 'spacegroup', cell: grid.cell, fractionalBox: grid.fractionalBox });
    expect(stats).toEqual({ min: 0, max: 123, mean: 60, sigma: 5 });
    expect(periodicity).toBe('none');
    expect(cells.data).toEqual(grid.values);
    expect(Array.from(cells.space.dimensions)).toEqual(Samples);
    for (let a = 0; a < 2; a++) {
      for (let b = 0; b < 3; b++) {
        for (let c = 0; c < 4; c++) expect(cells.space.get(cells.data, a, b, c)).toBe(sample(a, b, c));
      }
    }
  });

  it('repeats where its box is of whole cells', async () => {
    const source = await block([2, 0, 1], [1, 2, 1]);
    expect(getDensityServerGrid(source).periodicity).toBe('xyz');
    expect((await volumeFromDensityServerData(source).run()).grid.periodicity).toBe('xyz');
  });
});

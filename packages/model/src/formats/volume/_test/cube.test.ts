/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author Andrej Lisal <211375156+andrejlisal@users.noreply.github.com>
 */

import { describe, expect, it } from 'vitest';
import { parseCube } from '@molstar/io/reader/cube/parser';
import { volumeFromCube } from '../cube.js';

/** A 1x2x2 grid with three orbitals (ids 5, 6 and 7): the values of a grid point are next to each other. */
const orbitals = `comment 1
comment 2
   -1    0.000000    0.000000    0.000000
    1    1.000000    0.000000    0.000000
    2    0.000000    1.000000    0.000000
    2    0.000000    0.000000    1.000000
    1    1.000000    0.000000    0.000000    0.000000
    3    5    6    7
  1.0  10.0  100.0  2.0  20.0  200.0
  3.0  30.0  300.0  4.0  40.0  400.0
`;

/** The same grid with one value a grid point. */
const density = `comment 1
comment 2
    1    0.000000    0.000000    0.000000
    1    1.000000    0.000000    0.000000
    2    0.000000    1.000000    0.000000
    2    0.000000    0.000000    1.000000
    1    1.000000    0.000000    0.000000    0.000000
  1.0  2.0  3.0  4.0
`;

async function cells(text: string, dataIndex?: number) {
  const parsed = await parseCube(text, 'test').run();
  if (parsed.isError) throw new Error(parsed.message);
  const volume = await volumeFromCube(parsed.result, { dataIndex }).run();
  return Array.from(volume.grid.cells.data);
}

describe('volumeFromCube', () => {
  it('takes the values of the data set at dataIndex', async () => {
    expect(await cells(orbitals)).toEqual([1, 2, 3, 4]);
    expect(await cells(orbitals, 0)).toEqual([1, 2, 3, 4]);
    expect(await cells(orbitals, 1)).toEqual([10, 20, 30, 40]);
    expect(await cells(orbitals, 2)).toEqual([100, 200, 300, 400]);
  });

  it('takes every value of a file with one data set', async () => {
    expect(await cells(density)).toEqual([1, 2, 3, 4]);
  });
});

/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

// A table of ranges over a genome (_spec/data.md "Data", Records): its rows at level 1 and at the level whose one tile
// holds the longest sequence, the same items at both.

import { expect, it } from 'vitest';
import { DefaultMaxColumnLength, readRecords } from '../records.js';

const read = (text: string) =>
  readRecords({ format: 'tsv', text }, { fields: { target: 'chromosome' } }, {
    system: 'own',
    limits: { maxRows: 1000, maxColumnLength: DefaultMaxColumnLength },
  } as never).data!;

it('a table over chromosomes is served whole at one coarse level, each row the same item', () => {
  const data = read('chromosome\tstart\tend\nchr1\t67685048\t67691165\nchr1\t100\t200\nchr2\t5\t9\n');
  const { levels } = data.coverage;
  expect(levels).toHaveLength(2);
  expect(levels[1] * 1024).toBeGreaterThan(67691165);
  const rows = data.pairs
    .filter((p) => p.request.system === 'chr1')
    .map((p) => [p.request.level, p.answer.ok && [...(p.answer.tables.ranges as { row: Int32Array }).row]]);
  expect(rows).toEqual([
    [1, [1, 0]],
    [levels[1], [1, 0]],
  ]);
});

it('one within a tile, or with values, is served at level 1 alone', () => {
  expect(read('chromosome\tstart\tend\np\t3\t90\n').coverage.levels).toEqual([1]);
});

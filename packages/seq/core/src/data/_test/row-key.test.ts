/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

// A list row's key (_spec/data.md "Data", Protocol: a row's identity) through what a table goes through: its check, a
// file and back, a cut, a join, and the counts by bin.

import { categoryColumn } from '@molstar/core/repr/tree';
import { describe, expect, it } from 'vitest';
import { densityOf } from '../../runtimes/internal/levels.js';
import type { RangesList } from '../protocol.js';
import { hasTextIds, rowKey } from '../row-key.js';
import { inlineSeq, readSeq, seqToValue } from '../seq-format.js';
import { checkTables, joinTables, sliceTable } from '../tables.js';

const list = (over: Partial<RangesList> = {}): RangesList => ({
  form: 'list',
  start: Int32Array.of(0, 0, 10, 20),
  end: Int32Array.of(5, 5, 15, 25),
  id: categoryColumn(['7', '7', '720575940623626001', null]),
  idNumber: Uint8Array.of(1, 0, 0, 0),
  row: Int32Array.of(0, 1, 2, 7),
  ...over,
});
const keys = (t: RangesList) => Array.from(t.start, (_, i) => rowKey(t, i));
const Keys = [7, '7', '720575940623626001', '#7'];

describe('a list row’s key', () => {
  it('is its id as written, else its row, which is no id’s number', () => {
    expect(keys(list())).toEqual(Keys);
    expect(keys(list({ idNumber: undefined }))).toEqual(['7', '7', '720575940623626001', '#7']);
    expect(keys(list({ id: undefined, idNumber: undefined }))).toEqual([0, 1, 2, 7]);
    expect(keys(list({ id: undefined, idNumber: undefined, row: undefined }))[0]).toBeUndefined();
    expect(
      [list(), list({ idNumber: undefined }), list({ id: undefined, idNumber: undefined })].map(hasTextIds),
    ).toEqual([false, true, false]);
  });

  it('is kept by a file, a cut and a join', () => {
    const back = readSeq(seqToValue(inlineSeq({ name: 's', length: 30 }, { ranges: list() } as never)));
    expect(back.issues).toEqual([]);
    const answer = back.data!.pairs[0].answer as unknown as { tables: { ranges: RangesList } };
    expect(keys(answer.tables.ranges)).toEqual(Keys);
    const cut = (start: number, end: number) => sliceTable(list(), 1, { start, end });
    expect(keys(cut(0, 8))).toEqual(Keys.slice(0, 2));
    expect(keys(joinTables([cut(0, 8), cut(8, 30)] as never, 1) as RangesList)).toEqual(Keys);
  });

  it('counts 7 and "7" as two items', () => {
    expect([...densityOf(list(), { start: 0, end: 30, level: 10 }).count]).toEqual([2, 1, 1]);
  });

  it('is refused where a number’s mark is on an id that is none', () => {
    expect(checkTables({ ranges: list() })).toBeUndefined();
    for (const id of ['x', '07', null])
      expect(checkTables({ ranges: list({ id: categoryColumn([id, '7', '8', '9']) }) })).toContain('idNumber');
  });
});

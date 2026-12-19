/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

import { State } from '@molstar/core/reactive';
import { describe, expect, it } from 'vitest';
import { createRoot } from '../../../dom/index.js';
import {
  columnWidth,
  DefaultColumnWidth,
  DefaultMinWidth,
  fitWidth,
  nextSort,
  sortRows,
  type TableSort,
  tableModel,
} from '../table-model.js';

// The table's model (table §1): the sort's cycle, a stable sort of a copy computed once a change, the widths.

describe('nextSort', () => {
  it('cycles a column ascending, descending, none; another column starts ascending', () => {
    let s: TableSort | undefined;
    s = nextSort(s, 'a');
    expect(s).toEqual({ id: 'a', dir: 'asc' });
    s = nextSort(s, 'a');
    expect(s).toEqual({ id: 'a', dir: 'desc' });
    expect(nextSort(s, 'a')).toBeUndefined();
    expect(nextSort(s, 'b')).toEqual({ id: 'b', dir: 'asc' });
  });
});

describe('sortRows', () => {
  const rows = [
    { k: 'a', v: 2 },
    { k: 'b', v: 1 },
    { k: 'c', v: 2 },
    { k: 'd', v: 1 },
  ];
  const byV = (x: { v: number }, y: { v: number }) => x.v - y.v;

  it('sorts a copy, stable both ways: equal rows keep their order', () => {
    const asc = sortRows(rows, byV, 'asc');
    expect(asc.map((r) => r.k)).toEqual(['b', 'd', 'a', 'c']);
    expect(sortRows(rows, byV, 'desc').map((r) => r.k)).toEqual(['a', 'c', 'b', 'd']);
    expect(rows.map((r) => r.k)).toEqual(['a', 'b', 'c', 'd']);
    expect(asc).not.toBe(rows);
  });
});

describe('widths', () => {
  it("a column's width: the kept one, else its own, else the default; never under its least", () => {
    expect(columnWidth({ id: 'a' }, {})).toBe(DefaultColumnWidth);
    expect(columnWidth({ id: 'a', width: 80 }, {})).toBe(80);
    expect(columnWidth({ id: 'a', width: 80 }, { a: 200 })).toBe(200);
    expect(columnWidth({ id: 'a', minWidth: 60 }, { a: 10 })).toBe(60);
    expect(columnWidth({ id: 'a' }, { a: 1 })).toBe(DefaultMinWidth);
  });

  it('Fit takes the widest measured, rounded up, never under the least', () => {
    expect(fitWidth({ id: 'a' }, [31.2, 87.4, 12])).toBe(88);
    expect(fitWidth({ id: 'a', minWidth: 100 }, [31.2, 87.4])).toBe(100);
  });
});

describe('tableModel', () => {
  it('sorts once a change of the rows or the sort, never a scroll frame; the caller sorts a column without `sort`', () => {
    let compared = 0;
    const rows = new State<readonly { id: number; v: number }[]>(
      Array.from({ length: 200 }, (_, i) => ({ id: i, v: (i * 7) % 13 })),
    );
    const sort = new State<TableSort | undefined>(undefined);
    const m = createRoot(() =>
      tableModel({
        rows,
        rowKey: (r) => r.id,
        columns: [
          {
            id: 'v',
            sort: (a, b) => {
              compared++;
              return a.v - b.v;
            },
          },
          { id: 'id' },
        ],
        sort,
      }),
    );
    expect(m.shown.value).toBe(rows.value);
    sort.set({ id: 'v', dir: 'asc' });
    const sorted = m.shown.value;
    expect(sorted.map((r) => r.v)).toEqual(rows.value.map((r) => r.v).sort((a, b) => a - b));
    const once = compared;
    expect(once).toBeGreaterThan(0);
    // reads and scrolls compare nothing again
    m.window.top.offer(1200);
    expect(m.shown.value).toBe(sorted);
    expect(compared).toBe(once);
    // the column without `sort`: the rows as given (the caller sorts them)
    sort.set({ id: 'id', dir: 'desc' });
    expect(m.shown.value).toBe(rows.value);
    expect(m.keys()[0]).toBe(0);
    expect(m.indexOf(199)).toBe(199);
  });
});

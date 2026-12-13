/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

import { describe, expect, it } from 'vitest';
import { DetailEntry, HeadEntry, type LayoutSource, ListLayout, RowEntry } from '../list-layout.js';

// The column (list §2): heads, rows and open bodies of their own heights.

function source(rows: number[], o: Partial<LayoutSource> & { fold?: number[]; open?: [number, number][] } = {}) {
  return {
    groups: rows.length,
    rows: (g: number) => rows[g],
    folded: (g: number) => !!o.fold?.includes(g),
    opened: (g: number, r: number) => !!o.open?.some(([a, b]) => a === g && b === r),
    headHeight: 20,
    rowHeight: 24,
    detailHeight: () => 100,
    ...o,
  } satisfies LayoutSource;
}

describe('ListLayout', () => {
  it('lays heads, rows and open bodies in one column of their heights', () => {
    const l = new ListLayout();
    l.build(source([2, 1], { open: [[0, 1]] }));
    expect(l.count).toBe(6);
    expect([...l.kinds.subarray(0, 6)]).toEqual([HeadEntry, RowEntry, RowEntry, DetailEntry, HeadEntry, RowEntry]);
    expect([...l.offsets.subarray(0, 7)]).toEqual([0, 20, 44, 68, 168, 188, 212]);
    expect(l.total).toBe(212);
    expect([...l.heads.subarray(0, 2)]).toEqual([0, 4]);
  });

  it('a folded group is its head alone', () => {
    const l = new ListLayout();
    l.build(source([3, 2], { fold: [0] }));
    expect([...l.kinds.subarray(0, l.count)]).toEqual([HeadEntry, HeadEntry, RowEntry, RowEntry]);
    expect(l.total).toBe(20 + 20 + 48);
  });

  it('gives its offsets as a window takes them: each entry’s top and the column’s height', () => {
    const l = new ListLayout();
    l.build(source([1, 1], { open: [[1, 0]] }));
    expect([...l.column()]).toEqual([0, 20, 44, 64, 88, 188]);
  });

  it('resizes an entry in place: the offsets after it move by the difference', () => {
    const l = new ListLayout();
    l.build(source([1, 1], { open: [[0, 0]] }));
    expect([...l.column()]).toEqual([0, 20, 44, 144, 164, 188]);
    expect(l.resize(2, 60)).toBe(true);
    expect([...l.column()]).toEqual([0, 20, 44, 104, 124, 148]);
    expect(l.resize(2, 60)).toBe(false);
  });
});

/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

import { describe, expect, it } from 'vitest';
import { DetailEntry, HeadEntry, type LayoutSource, ListLayout, RowEntry } from '../list-layout.js';

// The column (list §2): heads, rows and open bodies of their own heights; the keyboard's entries; the window.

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
    // the keyboard walks heads and rows, not bodies
    expect([...l.nav.subarray(0, l.navCount)]).toEqual([0, 1, 2, 4, 5]);
    expect([...l.heads.subarray(0, 2)]).toEqual([0, 4]);
  });

  it('a folded group is its head alone', () => {
    const l = new ListLayout();
    l.build(source([3, 2], { fold: [0] }));
    expect([...l.kinds.subarray(0, l.count)]).toEqual([HeadEntry, HeadEntry, RowEntry, RowEntry]);
    expect(l.total).toBe(20 + 20 + 48);
  });

  it('finds the entry at a height', () => {
    const l = new ListLayout();
    l.build(source([2, 1], { open: [[0, 1]] }));
    expect(l.indexAt(-5)).toBe(0);
    expect(l.indexAt(19)).toBe(0);
    expect(l.indexAt(20)).toBe(1);
    expect(l.indexAt(100)).toBe(3);
    expect(l.indexAt(10_000)).toBe(5);
  });

  it('keeps the window while a scroll stays in it, moves it a screenful each way past it', () => {
    const l = new ListLayout();
    l.build(source([1000]));
    expect(l.place(0, 240, 96, false)).toBe(true);
    expect(l.first).toBe(0);
    const last = l.last;
    expect(l.offsets[last]).toBeGreaterThanOrEqual(240 * 2);
    // within the window: nothing moves
    expect(l.place(48, 240, 96, false)).toBe(false);
    expect(l.place(100, 240, 96, false)).toBe(false);
    // past it: a screenful behind, two ahead
    expect(l.place(2400, 240, 96, false)).toBe(true);
    expect(l.offsets[l.first]).toBeLessThanOrEqual(2400 - 240);
    expect(l.offsets[l.last]).toBeGreaterThanOrEqual(2400 + 480);
  });

  it('an empty column has an empty window', () => {
    const l = new ListLayout();
    l.build(source([]));
    l.place(0, 240, 96, true);
    expect([l.count, l.first, l.last, l.total]).toEqual([0, 0, 0, 0]);
  });
});

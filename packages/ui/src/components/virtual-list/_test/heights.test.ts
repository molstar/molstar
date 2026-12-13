/** @vitest-environment jsdom */

/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

import { State } from '@molstar/core/reactive';
import { afterEach, describe, expect, it, vi } from 'vitest';
import { createRoot, flushFrame } from '../../../dom/index.js';
import { type ListRange, listWindow } from '../list-window.js';

// `listWindow`'s window over its rows: of one height (every list's), the window a scroll places, a jump and the rest.

afterEach(() => {
  vi.useRealTimers();
});

const range = (r: ListRange) => [r.first, r.last];

describe('listWindow, rows of one height', () => {
  it('places the window for a scroll within it, a jump and the rest, and brings a row into view', () => {
    vi.useFakeTimers();
    const items = new State<readonly unknown[]>(Array.from({ length: 1000 }));
    let dispose!: () => void;
    const win = createRoot((d) => {
      dispose = d;
      return listWindow({ items, rowHeight: 24 });
    });
    // no height yet: a screenful (800 px) and a screenful past it
    expect(range(win.range.value)).toEqual([0, 68]);
    win.top.offer(240);
    flushFrame();
    expect(range(win.range.value)).toEqual([0, 68]);
    // a jump: what shows and two rows each way
    win.top.offer(12_000);
    flushFrame();
    expect(range(win.range.value)).toEqual([498, 536]);
    // at rest: a screenful each way
    vi.advanceTimersByTime(200);
    expect(range(win.range.value)).toEqual([466, 568]);
    win.handle.scrollToIndex(900);
    expect(win.top.value).toBe(901 * 24 - 800);
    dispose();
  });
});

describe('listWindow, rows of their own heights', () => {
  // 1000 rows, every tenth 100 px high, the others 24
  const column = () => {
    const o = new Float64Array(1001);
    for (let i = 0; i < 1000; i++) o[i + 1] = o[i] + (i % 10 === 0 ? 100 : 24);
    return o;
  };

  it('finds the window by the offsets, and brings a row into view clear of an inset at the top', () => {
    vi.useFakeTimers();
    const o = column();
    const offsets = new State<ArrayLike<number>>(o);
    let dispose!: () => void;
    const win = createRoot((d) => {
      dispose = d;
      return listWindow({ offsets });
    });
    const shows = (top: number, view = 800) => {
      const r = win.range.value;
      return o[r.first] <= top && o[r.last] >= Math.min(o[1000], top + view);
    };
    expect(shows(0)).toBe(true);
    win.top.offer(20_000);
    flushFrame();
    expect(shows(20_000)).toBe(true);
    vi.advanceTimersByTime(200);
    expect(shows(20_000 - 800, 3 * 800)).toBe(true);
    // a row above: its top below a 24 px inset
    win.handle.scrollToIndex(500, 24);
    expect(win.top.value).toBe(o[500] - 24);
    // a row below: its bottom at the view's
    win.handle.scrollToIndex(900);
    expect(win.top.value).toBe(o[901] - 800);
    // fewer rows: the window within them
    offsets.set(o.subarray(0, 11));
    expect(win.range.value.last).toBeLessThanOrEqual(10);
    dispose();
  });
});

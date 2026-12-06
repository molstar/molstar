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

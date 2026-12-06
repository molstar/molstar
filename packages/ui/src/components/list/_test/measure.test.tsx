/** @vitest-environment jsdom */
/** @jsxImportSource @molstar/ui/dom */

/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

import { afterEach, describe, expect, it } from 'vitest';
import { flush } from '../../../dom/index.js';
import { state } from '../../../state.js';
import { fakeResizeObserver, mountList } from './mount.js';

// A grouped list's measured heights (list §2): a body measured each, a head and a row from the first laid out; what
// leaves is unobserved, a closed body's height dropped.

afterEach(() => {
  document.body.innerHTML = '';
});

const top = (el: HTMLElement | null) => el!.closest<HTMLElement>('[data-entry]')!.style.transform;

describe('GroupedList measured heights', () => {
  it('a body’s measured height moves the rows under it', () => {
    const sizes = fakeResizeObserver();
    const opened = state<ReadonlySet<string>>(new Set(['a0']));
    const t = mountList({ a: 3 }, { opened, detail: () => 'body' });
    // until measured, a row's height
    expect(top(t.item('a1'))).toBe('translateY(48px)');
    sizes.resize(t.detail('a0')!, 100);
    expect(top(t.item('a1'))).toBe('translateY(124px)');
    t.dispose();
  });

  it('unobserves a body that closes or leaves, and drops its height once closed', () => {
    const sizes = fakeResizeObserver();
    const opened = state<ReadonlySet<string>>(new Set(['a0']));
    const t = mountList({ a: 3 }, { opened, detail: () => 'body' });
    const body = t.detail('a0')!;
    expect(sizes.observed.has(body)).toBe(true);
    sizes.resize(body, 100);
    opened.set(new Set());
    flush();
    expect(sizes.observed.has(body)).toBe(false);
    expect(sizes.unobserved).toContain(body);
    // opened again: estimated a row high until measured anew (the old height was dropped)
    opened.set(new Set(['a0']));
    flush();
    expect(top(t.item('a1'))).toBe('translateY(48px)');
    t.dispose();
  });

  it('a measured row that leaves is unobserved and the next row made is measured', () => {
    const sizes = fakeResizeObserver();
    const t = mountList({ a: 2, b: 1 });
    const first = t.item('a0')!.closest<HTMLElement>('[data-entry]')!;
    expect(sizes.observed.has(first)).toBe(true);
    t.groups.set([{ key: 'b', label: 'B', rows: [{ id: 'b0' }] }]);
    flush();
    expect(sizes.observed.has(first)).toBe(false);
    expect(sizes.observed.has(t.item('b0')!.closest('[data-entry]')!)).toBe(true);
    t.dispose();
  });
});

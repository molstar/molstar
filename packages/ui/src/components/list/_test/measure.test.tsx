/** @vitest-environment jsdom */
/** @jsxImportSource @molstar/ui/dom */

/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

import { afterEach, describe, expect, it, vi } from 'vitest';
import { flush } from '../../../dom/index.js';
import { state } from '../../../state.js';
import type { GroupedListHandle } from '../grouped-list.js';
import { ListLayout } from '../list-layout.js';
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

  describe('scroll anchoring: what is at the top of the view stays there', () => {
    const scrolled = (t: ReturnType<typeof mountList>) => {
      const viewport = t.list.parentElement!;
      let top = 0;
      Object.defineProperty(viewport, 'scrollTop', {
        configurable: true,
        get: () => top,
        set: (v: number) => (top = v),
      });
      return () => top;
    };

    it('a body opened above the view', () => {
      let handle!: GroupedListHandle;
      const opened = state<ReadonlySet<string>>(new Set());
      const t = mountList({ a: 1000 }, { opened, detail: () => 'body', ref: (h) => (handle = h) });
      const top = scrolled(t);
      handle.scrollToRow('a500');
      const at = top();
      expect(at).toBeGreaterThan(0);
      opened.set(new Set(['a10']));
      flush();
      // estimated a row high until measured
      expect(top()).toBe(at + 24);
      t.dispose();
    });

    it('a body above the view measured anew', () => {
      const sizes = fakeResizeObserver();
      let handle!: GroupedListHandle;
      const t = mountList(
        { a: 200 },
        { opened: state<ReadonlySet<string>>(new Set(['a1'])), detail: () => 'body', ref: (h) => (handle = h) },
      );
      const top = scrolled(t);
      // the body still made (in the window), above the view's top
      handle.scrollToRow('a40');
      const at = top();
      expect(at).toBeGreaterThan(72);
      sizes.resize(t.detail('a1')!, 100);
      expect(top()).toBe(at + 76);
      t.dispose();
    });

    it('a group folded and opened by the host above the view', () => {
      let handle!: GroupedListHandle;
      const folded = state<ReadonlySet<string>>(new Set());
      const t = mountList({ a: 10, b: 1000 }, { folded, ref: (h) => (handle = h) });
      const top = scrolled(t);
      handle.scrollToRow('b500');
      const at = top();
      folded.set(new Set(['a']));
      flush();
      expect(top()).toBe(at - 240);
      folded.set(new Set());
      flush();
      expect(top()).toBe(at);
      t.dispose();
    });
  });

  it('a body measured while a fold plays applies when the fold ends', async () => {
    const sizes = fakeResizeObserver();
    let finish!: () => void;
    const finished = new Promise<void>((r) => (finish = r));
    Element.prototype.animate = (() => ({ finished, cancel() {}, reverse() {} })) as unknown as Element['animate'];
    try {
      const t = mountList(
        { a: 2, b: 2 },
        {
          folded: state<ReadonlySet<string>>(new Set(['b'])),
          opened: state<ReadonlySet<string>>(new Set(['a0'])),
          detail: () => 'body',
        },
      );
      t.head('b')!.click();
      flush();
      sizes.resize(t.detail('a0')!, 100);
      // the fold holds the layout
      expect(top(t.item('a1'))).toBe('translateY(48px)');
      finish();
      await finished;
      await Promise.resolve();
      flush();
      expect(top(t.item('a1'))).toBe('translateY(124px)');
      t.dispose();
    } finally {
      delete (Element.prototype as Partial<Element>).animate;
    }
  });

  it('a body resized moves the offsets after it in place: no column built', () => {
    const sizes = fakeResizeObserver();
    const t = mountList({ a: 3, b: 2 }, { opened: state<ReadonlySet<string>>(new Set(['a0'])), detail: () => 'body' });
    const build = vi.spyOn(ListLayout.prototype, 'build');
    sizes.resize(t.detail('a0')!, 100);
    sizes.resize(t.detail('a0')!, 140);
    expect(build).not.toHaveBeenCalled();
    build.mockRestore();
    expect(top(t.item('a1'))).toBe('translateY(164px)');
    // the next group's box under it
    expect(t.head('b')!.parentElement!.style.top).toBe(`${24 + 24 + 140 + 48}px`);
    t.dispose();
  });
});

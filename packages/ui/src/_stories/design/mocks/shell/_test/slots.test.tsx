/** @vitest-environment jsdom */
/** @jsxImportSource @molstar/ui/dom */

/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

import { afterEach, beforeEach, describe, expect, it, vi } from 'vitest';
import { flush } from '../../../../../dom/index.js';
import { naturalWidth, slotText, SlotsMock, slotWidths } from '../slots.js';
import { button, mount, press, unmountAll } from './support.js';

// The Slots mock's twin: the corner stack (two shown, "3 more", "Fewer"); each slot one line with its whole text on
// hover; the order of yielding.

beforeEach(() => {
  vi.stubGlobal('matchMedia', () => ({ matches: false, addEventListener() {}, removeEventListener() {} }));
});
afterEach(unmountAll);

const parts = (root: HTMLElement) => root.querySelectorAll('[data-stack-part]').length;

describe('Slots mock', () => {
  it('a corner stack of five parts: two shown, "3 more", then all and "Fewer"', () => {
    const root = mount(() => <SlotsMock />);
    expect(parts(root)).toBe(2);
    press(button(root, '3 more'));
    flush();
    expect(parts(root)).toBe(5);
    press(button(root, 'Fewer'));
    flush();
    expect(parts(root)).toBe(2);
  });

  it('one shown while compact', () => {
    const root = mount(() => <SlotsMock width={400} />);
    expect(parts(root)).toBe(1);
    expect(button(root, '4 more')).toBeTruthy();
  });

  it('each slot is one line, cut with its whole text on hover', () => {
    const root = mount(() => <SlotsMock width={480} />);
    for (const id of ['top', 'lead', 'status', 'rowA', 'rowB', 'corner', 'chip'] as const) {
      const el = root.querySelector<HTMLElement>(`[data-slot="${id}"]`)!;
      expect(el.style.whiteSpace).toBe('nowrap');
      expect(el.style.textOverflow).toBe('ellipsis');
      expect(el.title).toBe(slotText[id]);
    }
    expect(root.querySelector('[data-slot="status"]')!.hasAttribute('data-cut')).toBe(true);
    expect(root.querySelector('[data-slot="corner"]')!.hasAttribute('data-cut')).toBe(false);
    expect(root.querySelector('[data-slot="chip"]')!.hasAttribute('data-cut')).toBe(false);
  });

  it('the order of yielding: the status first, then the lead, then the row slots; the corner and the chip never', () => {
    // Without the row slots the status shares the corner's line: wider than the lead's room, it cuts first.
    const at = (w: number) => slotWidths(w, false);
    const firstCut = Array.from({ length: 64 }, (_, i) => 960 - 10 * i).find(
      (w) => at(w).status < naturalWidth('status'),
    );
    expect(firstCut).toBeDefined();
    expect(at(firstCut!).lead).toBe(naturalWidth('lead'));
    // Narrower, the lead gives too.
    expect(at(firstCut! - 60).lead).toBeLessThan(naturalWidth('lead'));
    const narrow = slotWidths(360, true);
    expect(narrow.rowA).toBeLessThan(naturalWidth('rowA'));
    expect(narrow.corner).toBe(naturalWidth('corner'));
    expect(narrow.chip).toBe(naturalWidth('chip'));
    // On the row's line the first row slot gives before the second.
    const mid = slotWidths(760, true);
    expect(mid.rowA).toBeLessThan(naturalWidth('rowA'));
    expect(mid.rowB).toBe(naturalWidth('rowB'));
  });
});

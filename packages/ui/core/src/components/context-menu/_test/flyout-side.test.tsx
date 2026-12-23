/** @vitest-environment jsdom */

/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

import { afterEach, describe, expect, it, vi } from 'vitest';
import { styleText } from '../../../styles/registry.js';
import { classes } from '../_generated/context-menu.module.css.js';
import { placeFloat } from '../../popover/place.js';
import { openMenu } from '../context-menu.js';

afterEach(() => {
  document
    .querySelector('[role="menu"]')
    ?.dispatchEvent(new KeyboardEvent('keydown', { key: 'Escape', bubbles: true }));
  document.body.innerHTML = '';
});

describe('a submenu’s side', () => {
  it('right unless it would leave the window, then left; neither whole: the roomier side, narrowed, never over the parent', () => {
    const beside = (left: number, right: number, width: number, end: number) => {
      const anchor = { left, right, top: 10, bottom: 34 };
      const bounds = { left: 0, top: 0, right: end, bottom: 700 };
      const at = placeFloat({ anchor, bounds, width, height: 40, side: 'right', align: 'start', gap: 2, shift: 6 });
      return { side: at.side, x: at.x, room: at.room };
    };
    // room on the right
    expect(beside(100, 260, 160, 1000)).toEqual({ side: 'right', x: 262, room: 734 });
    // none on the right, room on the left
    expect(beside(200, 360, 160, 400)).toEqual({ side: 'left', x: 38, room: 194 });
    // neither: the left is roomier, the flyout as wide as it, its right edge clear of the parent
    expect(beside(150, 310, 160, 400)).toMatchObject({ side: 'left', room: 144 });
    expect(beside(150, 310, 144, 400)).toEqual({ side: 'left', x: 4, room: 144 });
    // neither: the right is roomier
    expect(beside(60, 220, 300, 400)).toMatchObject({ side: 'right', room: 174 });
  });

  it('at a narrow window, a flyout opens on the side with room and never over its parent menu', () => {
    const window400 = vi.spyOn(window, 'innerWidth', 'get').mockReturnValue(400);
    const width = Object.getOwnPropertyDescriptor(HTMLElement.prototype, 'offsetWidth');
    Object.defineProperty(HTMLElement.prototype, 'offsetWidth', { configurable: true, get: () => 160 });
    try {
      const root = document.createElement('div');
      document.body.append(root);
      const open = (left: number) => {
        root.innerHTML = '';
        const close = openMenu(
          { x: left, y: 10 },
          [{ id: 'color', label: 'Color', run() {}, items: [{ id: 'red', label: 'Red', run() {} }] }],
          { root },
        );
        const parent = root.querySelector<HTMLElement>('[role="menu"]')!;
        parent.getBoundingClientRect = () =>
          ({ left, right: left + 160, top: 10, bottom: 50, width: 160, height: 40 }) as DOMRect;
        const row = parent.querySelector('[role="menuitem"]')!;
        row.getBoundingClientRect = () =>
          ({ left: left + 6, right: left + 154, top: 10, bottom: 34, width: 148, height: 24 }) as DOMRect;
        row.dispatchEvent(new KeyboardEvent('keydown', { key: 'ArrowRight', bubbles: true, cancelable: true }));
        const flyout = root.querySelectorAll<HTMLElement>('[role="menu"]')[1];
        const result = { transform: flyout.style.transform, maxWidth: flyout.style.maxWidth };
        close();
        return result;
      };
      // the parent at 200–360: no room on the right, the flyout to its left
      expect(open(200)).toEqual({ transform: 'translate(38px, 4px)', maxWidth: '' });
      // at 150–310: neither side holds it; the left is roomier, the flyout narrowed to it
      expect(open(150)).toEqual({ transform: 'translate(4px, 4px)', maxWidth: '144px' });
      // at 10–170: room on the right
      expect(open(10)).toEqual({ transform: 'translate(172px, 4px)', maxWidth: '' });
    } finally {
      window400.mockRestore();
      if (width) Object.defineProperty(HTMLElement.prototype, 'offsetWidth', width);
    }
  });
});

describe('a narrowed flyout', () => {
  it('clips: nothing drawn past its edge, its rows’ labels cut with an ellipsis', () => {
    const window400 = vi.spyOn(window, 'innerWidth', 'get').mockReturnValue(400);
    const width = Object.getOwnPropertyDescriptor(HTMLElement.prototype, 'offsetWidth');
    Object.defineProperty(HTMLElement.prototype, 'offsetWidth', { configurable: true, get: () => 160 });
    try {
      const root = document.createElement('div');
      document.body.append(root);
      openMenu(
        { x: 150, y: 10 },
        [{ id: 'color', label: 'Color', run() {}, items: [{ id: 'long', label: 'A long label to cut', run() {} }] }],
        { root },
      );
      const parent = root.querySelector<HTMLElement>('[role="menu"]')!;
      parent.getBoundingClientRect = () =>
        ({ left: 150, right: 310, top: 10, bottom: 50, width: 160, height: 40 }) as DOMRect;
      parent
        .querySelector('[role="menuitem"]')!
        .dispatchEvent(new KeyboardEvent('keydown', { key: 'ArrowRight', bubbles: true, cancelable: true }));
      const flyout = root.querySelectorAll<HTMLElement>('[role="menu"]')[1];
      expect(flyout.style.maxWidth).toBe('144px');
      expect(flyout.style.overflowX).toBe('hidden');
      const label = flyout.querySelector<HTMLElement>(`.${classes.label}`)!;
      // jsdom computes no layered styles: the registered rules that cut text, and whether one matches the label
      const cutting = [...styleText().matchAll(/([^{}]+)\{([^{}]*)\}/g)]
        .filter(([, , body]) => /text-overflow:\s*ellipsis/.test(body) && /overflow:\s*hidden/.test(body))
        .map(([, selector]) => selector.trim());
      expect(cutting.some((sel) => label.matches(sel))).toBe(true);
      // not cut in a flyout with room
      delete flyout.dataset.narrow;
      expect(cutting.some((sel) => label.matches(sel))).toBe(false);
    } finally {
      window400.mockRestore();
      if (width) Object.defineProperty(HTMLElement.prototype, 'offsetWidth', width);
    }
  });
});

/** @vitest-environment jsdom */

/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

import { afterEach, describe, expect, it, vi } from 'vitest';
import { styleText } from '../../../styles/registry.js';
import { classes } from '../_generated/context-menu.module.css.js';
import { flyoutSide, openContextMenu } from '../context-menu.js';

afterEach(() => {
  document
    .querySelector('[role="menu"]')
    ?.dispatchEvent(new KeyboardEvent('keydown', { key: 'Escape', bubbles: true }));
  document.body.innerHTML = '';
});

describe('a submenu’s side', () => {
  it('right unless it would leave the window, then left; neither whole: the roomier side, narrowed, never over the parent', () => {
    // room on the right
    expect(flyoutSide({ left: 100, right: 260 }, 160, 1000)).toEqual({ x: 262 });
    // none on the right, room on the left
    expect(flyoutSide({ left: 200, right: 360 }, 160, 400)).toEqual({ x: 38 });
    // neither: the left is roomier, the flyout as wide as it, its right edge clear of the parent
    const left = flyoutSide({ left: 150, right: 310 }, 160, 400);
    expect(left).toEqual({ x: 4, width: 144 });
    expect(left.x + left.width!).toBeLessThanOrEqual(150 - 2);
    // neither: the right is roomier
    expect(flyoutSide({ left: 60, right: 220 }, 300, 400)).toEqual({ x: 222, width: 174 });
  });

  it('at a narrow window, a flyout opens on the side with room and never over its parent menu', () => {
    vi.stubGlobal('innerWidth', 400);
    const width = Object.getOwnPropertyDescriptor(HTMLElement.prototype, 'offsetWidth');
    Object.defineProperty(HTMLElement.prototype, 'offsetWidth', { configurable: true, get: () => 160 });
    try {
      const root = document.createElement('div');
      document.body.append(root);
      const open = (left: number) => {
        root.innerHTML = '';
        const close = openContextMenu(root, { x: left, y: 10 }, [
          { id: 'color', label: 'Color', run() {}, items: [{ id: 'red', label: 'Red', run() {} }] },
        ]);
        const parent = root.querySelector<HTMLElement>('[role="menu"]')!;
        parent.getBoundingClientRect = () =>
          ({ left, right: left + 160, top: 10, bottom: 50, width: 160, height: 40 }) as DOMRect;
        parent
          .querySelector('[role="menuitem"]')!
          .dispatchEvent(new KeyboardEvent('keydown', { key: 'ArrowRight', bubbles: true, cancelable: true }));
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
      if (width) Object.defineProperty(HTMLElement.prototype, 'offsetWidth', width);
    }
  });
});

describe('a narrowed flyout', () => {
  it('clips: nothing drawn past its edge, its rows’ labels cut with an ellipsis', () => {
    vi.stubGlobal('innerWidth', 400);
    const width = Object.getOwnPropertyDescriptor(HTMLElement.prototype, 'offsetWidth');
    Object.defineProperty(HTMLElement.prototype, 'offsetWidth', { configurable: true, get: () => 160 });
    try {
      const root = document.createElement('div');
      document.body.append(root);
      openContextMenu(root, { x: 150, y: 10 }, [
        { id: 'color', label: 'Color', run() {}, items: [{ id: 'long', label: 'A long label to cut', run() {} }] },
      ]);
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
      if (width) Object.defineProperty(HTMLElement.prototype, 'offsetWidth', width);
    }
  });
});

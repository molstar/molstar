// @vitest-environment jsdom

/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

import { afterEach, beforeEach, describe, expect, it } from 'vitest';
import { type MenuPoint, rightClick } from '../views/selection/canvas-menu.js';

// The canvas's menu gesture (viewer › Selection): a right click within the click slop opens it, a right drag (a pan)
// never does, whichever moment the browser sends `contextmenu` (at the press: macOS; at the release: Windows); the
// browser's own menu suppressed on the canvas either way; a touch's menu is the long press's.
let el: HTMLElement;
let opened: MenuPoint[];
let off: () => void;
beforeEach(() => {
  el = document.createElement('div');
  document.body.append(el);
  opened = [];
  off = rightClick(el, 4, (at) => opened.push(at));
});
afterEach(() => {
  off();
  el.remove();
});

const pointer = (type: string, x: number, y = 10, pointerType = 'mouse') =>
  el.dispatchEvent(
    new PointerEvent(type, { button: 2, buttons: 2, clientX: x, clientY: y, pointerType, bubbles: true }),
  );
/** `contextmenu`: true when its default (the browser's menu) went through. */
const menu = (x: number, y = 10) =>
  el.dispatchEvent(new MouseEvent('contextmenu', { clientX: x, clientY: y, bubbles: true, cancelable: true }));

describe('the canvas menu gesture', () => {
  it('a right click opens it (contextmenu at the release); the browser’s menu suppressed', () => {
    pointer('pointerdown', 10);
    pointer('pointermove', 12);
    pointer('pointerup', 12);
    expect(menu(12)).toBe(false);
    expect(opened).toEqual([{ x: 12, y: 10 }]);
  });

  it('a right drag past the slop opens nothing, its menu suppressed too', () => {
    pointer('pointerdown', 10);
    pointer('pointermove', 60);
    pointer('pointerup', 60);
    expect(menu(60)).toBe(false);
    expect(opened).toEqual([]);
  });

  it('contextmenu at the press (macOS): the menu waits for the release, a drag cancels it', () => {
    pointer('pointerdown', 10);
    expect(menu(10)).toBe(false);
    expect(opened).toEqual([]);
    pointer('pointermove', 80);
    pointer('pointerup', 80);
    expect(opened).toEqual([]);
    pointer('pointerdown', 10);
    menu(10);
    pointer('pointerup', 11);
    expect(opened).toEqual([{ x: 11, y: 10 }]);
  });

  it('a menu key (no press) opens it; a touch’s contextmenu is left to the long press', () => {
    menu(5);
    expect(opened).toEqual([{ x: 5, y: 10 }]);
    pointer('pointerdown', 10, 10, 'touch');
    expect(menu(10)).toBe(false);
    expect(opened).toHaveLength(1);
  });

  it('a right press released off the canvas is forgotten: the next menu key opens at once', () => {
    pointer('pointerdown', 10);
    document.body.dispatchEvent(
      new PointerEvent('pointerup', { button: 2, clientX: 300, clientY: 10, pointerType: 'mouse', bubbles: true }),
    );
    expect(menu(5)).toBe(false);
    expect(opened).toEqual([{ x: 5, y: 10 }]);
    pointer('pointerdown', 10);
    document.body.dispatchEvent(new PointerEvent('pointercancel', { pointerType: 'mouse', bubbles: true }));
    menu(6);
    expect(opened).toEqual([
      { x: 5, y: 10 },
      { x: 6, y: 10 },
    ]);
  });
});

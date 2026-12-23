// @vitest-environment jsdom

/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

import { afterEach, describe, expect, it, vi } from 'vitest';
import { longPress } from '../long-press.js';

// `longPress` (dom §6): a touch held opens what a right-click opens; a mouse is left alone; a move past the slop is a pan.

const pointer = (type: string, init: { x: number; y: number; pointerType?: string }) =>
  Object.assign(new Event(type, { bubbles: true, cancelable: true }), {
    clientX: init.x,
    clientY: init.y,
    pointerType: init.pointerType ?? 'touch',
    isPrimary: true,
  });

afterEach(() => vi.useRealTimers());

describe('longPress', () => {
  it('a touch held fires at its point; the contextmenu the browser sends after is prevented', () => {
    vi.useFakeTimers();
    const el = document.createElement('div');
    const fired: { x: number; y: number }[] = [];
    const off = longPress(el, { onPress: (at) => void fired.push(at) });
    el.dispatchEvent(pointer('pointerdown', { x: 10, y: 20 }));
    vi.advanceTimersByTime(499);
    expect(fired).toEqual([]);
    vi.advanceTimersByTime(1);
    expect(fired).toEqual([{ x: 10, y: 20 }]);
    const menu = new MouseEvent('contextmenu', { bubbles: true, cancelable: true });
    el.dispatchEvent(menu);
    expect(menu.defaultPrevented).toBe(true);
    off();
  });

  it('a mouse, a move past the slop, or a release before the time: nothing', () => {
    vi.useFakeTimers();
    const el = document.createElement('div');
    const onPress = vi.fn();
    longPress(el, { onPress });
    el.dispatchEvent(pointer('pointerdown', { x: 0, y: 0, pointerType: 'mouse' }));
    vi.advanceTimersByTime(600);
    el.dispatchEvent(pointer('pointerdown', { x: 0, y: 0 }));
    el.dispatchEvent(pointer('pointermove', { x: 30, y: 0 }));
    vi.advanceTimersByTime(600);
    el.dispatchEvent(pointer('pointerdown', { x: 0, y: 0 }));
    el.dispatchEvent(pointer('pointerup', { x: 0, y: 0 }));
    vi.advanceTimersByTime(600);
    expect(onPress).not.toHaveBeenCalled();
  });
});

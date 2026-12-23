// @vitest-environment jsdom
/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

import { afterEach, beforeEach, describe, expect, it, vi } from 'vitest';
import { runInScope, ViewScope } from '../../dom/index.js';
import { countListeners, hover } from '../../testing/gestures.js';
import { type InputRest, inputRest } from '../rest.js';

let scope: ViewScope;
let rest: InputRest;
let a: HTMLElement;
let b: HTMLElement;
beforeEach(() => {
  document.body.innerHTML = '<div id="a"><i></i></div><div id="b"></div>';
  a = document.getElementById('a')!;
  b = document.getElementById('b')!;
  scope = new ViewScope();
  rest = runInScope(scope, () => inputRest());
});
afterEach(() => scope.dispose());

const at = (type: string, el: Element, x: number, y: number, pointerType = 'mouse') =>
  el.dispatchEvent(new PointerEvent(type, { bubbles: true, composed: true, clientX: x, clientY: y, pointerType }));
const key = (k: string) => document.body.dispatchEvent(new KeyboardEvent('keydown', { key: k, bubbles: true }));

describe('the pointer at rest (input §1)', () => {
  it('an event at the place the pointer was is no move, whatever its type; one elsewhere is', () => {
    at('pointermove', a, 10, 10);
    expect(rest.moved).toBe(true);
    at('pointerover', b, 10, 10);
    expect(rest.moved).toBe(false);
    at('pointermove', b, 10, 10);
    expect(rest.moved, 'a move some browsers send when the page changed').toBe(false);
    at('pointerover', a, 11, 10);
    expect(rest.moved).toBe(true);
  });

  it('with the place unknown, a pointerover may be the page’s; the move after it is a move, at the same place too', () => {
    at('pointerover', a, 10, 10);
    expect(rest.moved).toBe(false);
    at('pointermove', a, 10, 10);
    expect(rest.moved).toBe(true);
    at('pointermove', a, 10, 10);
    expect(rest.moved).toBe(false);
  });

  it('a touch has no rest, and does not say where the mouse is', () => {
    at('pointermove', a, 10, 10);
    at('pointerover', b, 50, 50, 'touch');
    expect(rest.moved).toBe(true);
    at('pointerover', b, 10, 10);
    expect(rest.moved).toBe(false);
  });
});

describe('over', () => {
  it('runs now when the pointer moved there, else at its first move over the element', () => {
    const fn = vi.fn();
    a.addEventListener('pointerover', () => rest.over(a, fn));
    hover(a);
    expect(fn).toHaveBeenCalledTimes(1);
    at('pointermove', b, 5, 5);
    at('pointerover', a, 5, 5);
    at('pointermove', a, 5, 5);
    expect(fn).toHaveBeenCalledTimes(1);
    at('pointermove', a.firstElementChild!, 6, 5);
    expect(fn).toHaveBeenCalledTimes(2);
    at('pointermove', a, 7, 5);
    expect(fn, 'once').toHaveBeenCalledTimes(2);
  });

  it('never after the pointer went elsewhere, a press, or its scope’s end', () => {
    const fn = vi.fn();
    const wait = () => {
      at('pointermove', b, 5, 5);
      at('pointerover', a, 5, 5);
      rest.over(a, fn);
    };
    wait();
    at('pointermove', b, 9, 9);
    at('pointermove', a, 8, 8);
    wait();
    at('pointerdown', a, 5, 5);
    at('pointermove', a, 8, 8);
    const other = new ViewScope();
    runInScope(other, () => inputRest());
    wait();
    scope.dispose();
    at('pointermove', a, 8, 8);
    expect(fn).not.toHaveBeenCalled();
    other.dispose();
  });
});

describe('the last key', () => {
  it('is the key pressed last, not a modifier alone; none after a press', () => {
    expect(rest.lastKey).toBeUndefined();
    key('Tab');
    key('Shift');
    expect(rest.lastKey).toBe('Tab');
    at('pointermove', a, 3, 3);
    expect(rest.lastKey).toBe('Tab');
    at('pointerdown', a, 3, 3);
    expect(rest.lastKey).toBeUndefined();
  });
});

it('one set of listeners a document, taken off with its last user; what is asked first after is unknown again', () => {
  scope.dispose();
  const count = countListeners();
  try {
    const one = new ViewScope();
    const two = new ViewScope();
    const first = runInScope(one, () => inputRest());
    const n = count.count;
    expect(n).toBeGreaterThan(0);
    runInScope(two, () => inputRest());
    expect(count.count).toBe(n);
    at('pointermove', a, 10, 10);
    one.dispose();
    expect(count.count).toBe(n);
    expect(first.moved).toBe(false);
    two.setActive(false);
    expect(count.count, 'paused').toBe(0);
    two.setActive(true);
    expect(count.count).toBe(n);
    two.dispose();
    expect(count.count).toBe(0);
    const three = new ViewScope();
    const again = runInScope(three, () => inputRest());
    at('pointerover', a, 20, 20);
    expect(again.moved).toBe(false);
    three.dispose();
  } finally {
    count.stop();
  }
});

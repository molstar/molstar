/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */
// @vitest-environment jsdom

import { afterEach, beforeEach, expect, it, vi } from 'vitest';
import { createRoot } from '../scope.js';
import { DomHost } from '../host.js';
import { restPlace } from '../rest-place.js';

// What took the place of a control that went takes no press for a moment (dom §6).

// A window of its own: what another file's control still holds back in the worker's is not in it.
let frame: HTMLIFrameElement;
let doc: Document;
let win: Window & typeof globalThis;
beforeEach(() => {
  vi.useFakeTimers();
  frame = document.body.appendChild(document.createElement('iframe'));
  doc = frame.contentDocument!;
  win = frame.contentWindow as typeof win;
});
afterEach(() => {
  vi.runAllTimers();
  frame.remove();
});

/** A ✕ at 10,10 (20 px) that goes, and the button that takes its place. */
function gone(hadFocus = false, isFocusMoved = false, rect = new DOMRect(10, 10, 20, 20)) {
  const cancel = doc.body.appendChild(doc.createElement('button'));
  cancel.getBoundingClientRect = () => rect;
  const dispose = createRoot((end) => {
    restPlace(cancel);
    return end;
  });
  if (hadFocus) cancel.focus();
  // (a tree gives a row's focus to the next one before the row goes)
  if (isFocusMoved) doc.body.appendChild(doc.createElement('button')).focus();
  dispose();
  cancel.remove();
  const next = doc.body.appendChild(doc.createElement('button'));
  const pressed = vi.fn();
  next.addEventListener('click', () => pressed('click'));
  next.addEventListener('pointerdown', () => pressed('down'));
  next.addEventListener('keydown', () => pressed('key'));
  const send = (type: string, x = 20, y = 20) =>
    next.dispatchEvent(new win.MouseEvent(type, { bubbles: true, cancelable: true, clientX: x, clientY: y }));
  const key = (type: string, k = 'Enter', repeat = false) =>
    next.dispatchEvent(new win.KeyboardEvent(type, { key: k, repeat, bubbles: true, cancelable: true }));
  return { pressed, send, key };
}

it('a press there within the time reaches nobody, one after it does', () => {
  const { pressed, send } = gone();
  vi.advanceTimersByTime(300);
  expect(send('pointerdown')).toBe(false);
  vi.advanceTimersByTime(200);
  // (its end too, past the time)
  expect(send('click')).toBe(false);
  expect(pressed).not.toHaveBeenCalled();
  send('pointerdown');
  send('click');
  expect(pressed.mock.calls.flat()).toEqual(['down', 'click']);
});

it('its time runs from the paint without it: a long frame takes none of it', () => {
  let paint = () => {};
  const frame = vi.spyOn(DomHost, 'requestAnimationFrame').mockImplementation((fn) => {
    paint = () => fn(0);
  });
  const { pressed, send } = gone();
  frame.mockRestore();
  vi.advanceTimersByTime(3000);
  paint();
  vi.advanceTimersByTime(300);
  expect(send('pointerdown')).toBe(false);
  expect(send('click')).toBe(false);
  vi.advanceTimersByTime(200);
  send('pointerdown');
  expect(pressed).toHaveBeenCalledTimes(1);
});

it('a press elsewhere is as ever', () => {
  const { pressed, send } = gone();
  send('pointerdown', 50);
  send('click', 50);
  expect(pressed).toHaveBeenCalledTimes(2);
});

it('Enter held on it stays its own until it is let go; other keys and the next press are as ever', () => {
  const { pressed, key } = gone(true);
  expect(key('keydown', 'Enter', true)).toBe(false);
  expect(key('keydown', 'ArrowDown')).toBe(true);
  vi.advanceTimersByTime(1000);
  expect(key('keydown', 'Enter', true)).toBe(false);
  expect(pressed).toHaveBeenCalledTimes(1);
  key('keyup');
  key('keydown');
  expect(pressed).toHaveBeenCalledTimes(2);
});

it('nor does Enter held reach what the focus was given to just before it went', () => {
  const { pressed, key } = gone(true, true);
  expect(key('keydown', 'Enter', true)).toBe(false);
  expect(pressed).not.toHaveBeenCalled();
});

it('a key whose release was never seen takes no click', () => {
  const { pressed, send, key } = gone(true);
  key('keydown');
  vi.advanceTimersByTime(1000);
  send('click', 50);
  send('click');
  expect(pressed).toHaveBeenCalledTimes(2);
});

it.each([
  ['a scroll begun there (a touch drag)', 'pointercancel', 0],
  ['a press begun there that ends in no click', 'pointerup', 400],
])('%s takes no later press', (_, end, wait) => {
  const { pressed, send } = gone();
  send('pointerdown');
  send(end, 20, 90);
  vi.advanceTimersByTime(600 + wait);
  send('pointerdown', 50);
  send('click', 50);
  expect(pressed.mock.calls.flat()).toEqual(['down', 'click']);
});

it('nor does one whose end was never seen, once another begins', () => {
  const { pressed, send } = gone();
  send('pointerdown');
  vi.advanceTimersByTime(1000);
  send('pointerdown');
  send('click');
  expect(pressed.mock.calls.flat()).toEqual(['down', 'click']);
});

it('a tap there is taken whole: its click comes after its end', () => {
  const { pressed, send } = gone();
  for (const type of ['pointerdown', 'pointerup', 'mousedown', 'click']) send(type);
  expect(pressed).not.toHaveBeenCalled();
});

it('one that was not drawn holds no press back, a click by code (at 0,0) included', () => {
  const { pressed, send } = gone(true, false, new DOMRect());
  expect(send('click', 0, 0)).toBe(true);
  expect(pressed).toHaveBeenCalledTimes(1);
});

it('without its focus a key is as ever', () => {
  const { pressed, key } = gone();
  key('keydown');
  expect(pressed).toHaveBeenCalledTimes(1);
});

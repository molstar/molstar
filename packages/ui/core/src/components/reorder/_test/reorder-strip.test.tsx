/** @vitest-environment jsdom */
/** @jsxImportSource @molstar/ui/dom */

/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

import { afterEach, beforeAll, beforeEach, describe, expect, it, vi } from 'vitest';
import { flushAnnouncements } from '../../../dom/announce.js';
import { flush, For, render } from '../../../dom/index.js';
import { state } from '../../../state.js';
import { announcerRegion } from '../../../testing/announcer.js';
import { type PointerAt, pointer, stubPointerCapture } from '../../../testing/gestures.js';
import { dismissable } from '../../popover/dismiss.js';
import { reorderRows } from '../drag-to-reorder.js';

// A strip reordered along its axis, and what both axes share since: Escape, a finger held, the focus of what moved
// (styles §5, reordering). Its scroll and its marks on screen are `reorder-strip.browser.ts`'s.

beforeAll(stubPointerCapture);
beforeEach(() => vi.useFakeTimers({ toFake: ['setTimeout', 'clearTimeout'] }));
afterEach(() => {
  flushAnnouncements();
  announcerRegion()?.replaceChildren();
  vi.useRealTimers();
  document.body.innerHTML = '';
});

const later = () => new Promise((r) => queueMicrotask(() => queueMicrotask(() => r(undefined))));

function strip(options: { axis?: 'x' | 'y'; grip?: boolean; async?: boolean } = {}) {
  const axis = options.axis ?? 'x';
  const ids = state<readonly string[]>(['a', 'b', 'c', 'd']);
  const moves: string[] = [];
  let answer: () => void = () => {};
  const box = document.createElement('div');
  document.body.append(box);
  let list!: HTMLElement;
  const dispose = render(
    () => (
      <div
        ref={(el: HTMLElement) => {
          list = el;
          reorderRows(
            el,
            options.grip ? '[data-grip]' : '[data-id]',
            (id, to) => {
              moves.push(`${id}${to}`);
              const set = () => {
                const rest = ids.value.filter((x) => x !== id);
                rest.splice(to, 0, id);
                ids.set(rest);
                flush();
              };
              if (!options.async) return set();
              return new Promise<void>((done) => (answer = () => (set(), done())));
            },
            { axis },
          );
        }}
      >
        <For each={ids} by={(i) => i}>
          {(id) => (
            <div data-id={id} tabIndex={0}>
              {options.grip ? <button type="button" data-grip="" /> : <span>{id}</span>}
              <input />
            </div>
          )}
        </For>
      </div>
    ),
    box,
  );
  // items 20 px along the axis with 4 between them (jsdom lays nothing out)
  HTMLElement.prototype.getBoundingClientRect = function (this: HTMLElement) {
    const i = [...list.children].indexOf(this);
    const at = i * 24;
    return (
      axis === 'x'
        ? { left: at, right: at + 20, width: 20, top: 0, height: 9 }
        : { top: at, height: 20, left: 0, right: 9, width: 9 }
    ) as DOMRect;
  };
  const item = (id: string) => list.querySelector<HTMLElement>(`[data-id=${id}]`)!;
  const at = (v: number): PointerAt => (axis === 'x' ? { x: v, y: 4 } : { x: 4, y: v });
  const send = (id: string, type: string, v: number) => {
    const el = item(id).firstElementChild!;
    const e = pointer(type, at(v));
    el.dispatchEvent(e);
    return e;
  };
  const order = () => ids.value.join('');
  const marks = () => [...list.children].map((c) => c.getAttribute('data-drop'));
  return { list, item, send, order, marks, moves, dispose, answer: () => answer(), ids };
}
// put back as it was: HTMLElement inherits the method (from Element), so the stub is deleted, never assigned back,
// which would shadow a later file's stub on Element's for the worker's files after this one
const own = Object.getOwnPropertyDescriptor(HTMLElement.prototype, 'getBoundingClientRect');
afterEach(() => {
  if (own) Object.defineProperty(HTMLElement.prototype, 'getBoundingClientRect', own);
  else delete (HTMLElement.prototype as { getBoundingClientRect?: unknown }).getBoundingClientRect;
});

const key = (el: Element, k: string, init: KeyboardEventInit = {}) => {
  const e = new KeyboardEvent('keydown', { key: k, bubbles: true, cancelable: true, composed: true, ...init });
  el.dispatchEvent(e);
  return e;
};
const said = () => {
  flushAnnouncements();
  return [...(announcerRegion()?.children ?? [])].map((c) => c.textContent);
};

describe('a strip', () => {
  it('reads the middles across it: a move up or down changes nothing, one past a neighbour’s middle lands after it', () => {
    const s = strip();
    expect(s.list.className).toBe('msui-reorder msui-reorder-x');
    s.send('a', 'pointerdown', 10);
    s.send('a', 'pointermove', 40);
    expect(s.marks()).toEqual([null, null, 'before', null]);
    // the room between two, which its line is in the middle of
    expect(s.list.style.getPropertyValue('--msui-reorder-gap')).toBe('4px');
    s.send('a', 'pointerup', 40);
    expect([s.moves, s.order(), s.marks()]).toEqual([['a1'], 'bacd', [null, null, null, null]]);
    s.dispose();
  });

  it('Alt and an arrow moves the focused item by one, its focus with it and its place said; at an end, taken too', async () => {
    const s = strip();
    s.item('b').focus();
    expect(key(s.item('b'), 'ArrowRight', { altKey: true }).defaultPrevented).toBe(true);
    await later();
    expect([s.order(), document.activeElement, said()]).toEqual(['acbd', s.item('b'), ['3 of 4']]);
    key(s.item('b'), 'ArrowRight', { altKey: true });
    await later();
    // the browser's own would be Forward
    expect(key(s.item('b'), 'ArrowRight', { altKey: true }).defaultPrevented).toBe(true);
    expect([s.order(), s.moves]).toEqual(['acdb', ['b2', 'b3']]);
    // a plain arrow, another modifier, a field's word: not its
    expect(key(s.item('b'), 'ArrowLeft').defaultPrevented).toBe(false);
    expect(key(s.item('b'), 'ArrowLeft', { altKey: true, shiftKey: true }).defaultPrevented).toBe(false);
    expect(key(s.item('b').querySelector('input')!, 'ArrowLeft', { altKey: true }).defaultPrevented).toBe(false);
    expect(s.moves.length).toBe(2);
    s.dispose();
  });

  it('down a list the keys are not its own', () => {
    const s = strip({ axis: 'y' });
    expect(key(s.item('b'), 'ArrowRight', { altKey: true }).defaultPrevented).toBe(false);
    expect(key(s.item('b'), 'ArrowDown', { altKey: true }).defaultPrevented).toBe(false);
    s.dispose();
  });
});

describe.each(['x', 'y'] as const)('a drag along %s', (axis) => {
  it.each([false, true])(
    'the focus it or its grip (%s) had is kept once the list shows it, which a host may answer later',
    async (grip) => {
      const s = strip({ axis, grip, async: true });
      const focused = () => (grip ? s.item('a').querySelector<HTMLElement>('[data-grip]')! : s.item('a'));
      focused().focus();
      s.send('a', 'pointerdown', 10);
      s.send('a', 'pointermove', 90);
      s.send('a', 'pointerup', 90);
      await later();
      expect([s.moves, s.order(), said()]).toEqual([['a3'], 'abcd', []]);
      s.answer();
      await later();
      expect([s.order(), document.activeElement, said()]).toEqual(['bcda', focused(), ['4 of 4']]);
      // a focus the person moved on meanwhile stays
      s.send('a', 'pointerdown', 90);
      s.send('a', 'pointermove', 1);
      s.send('a', 'pointerup', 1);
      const outside = document.createElement('button');
      document.body.append(outside);
      outside.focus();
      s.answer();
      await later();
      expect([s.order(), document.activeElement]).toEqual(['abcd', outside]);
      s.dispose();
    },
  );

  it('Escape cancels it and nothing else: a layer around it stays, the key held too; the next one closes the layer', () => {
    const closed = vi.fn();
    const heard = vi.fn();
    document.addEventListener('keydown', heard, true);
    const s = strip({ axis });
    const end = render(() => {
      dismissable({ layer: () => s.list, close: closed });
      return null;
    }, document.createElement('div'));
    s.send('a', 'pointerdown', 10);
    s.send('a', 'pointermove', 90);
    expect(key(document.body, 'Escape').defaultPrevented).toBe(true);
    expect([s.marks(), s.list.querySelector('[data-dragging]')]).toEqual([[null, null, null, null], null]);
    expect(key(document.body, 'Escape', { repeat: true }).defaultPrevented).toBe(true);
    s.send('a', 'pointerup', 90);
    expect([s.moves, closed.mock.calls.length, heard.mock.calls.length]).toEqual([[], 0, 0]);
    key(s.item('a'), 'Escape');
    expect([closed.mock.calls.length, heard.mock.calls.length]).toEqual([1, 1]);
    document.removeEventListener('keydown', heard, true);
    end();
    s.dispose();
    // nobody drags any more: the key is whoever's
    expect(key(document.body, 'Escape').defaultPrevented).toBe(false);
  });

  it('a finger scrolls or taps until it was held; held, it drags, the browser’s pan prevented', () => {
    const s = strip({ axis });
    const touch = (type: string, v: number) => {
      const at = axis === 'x' ? { clientX: v, clientY: 4 } : { clientX: 4, clientY: v };
      const e = new PointerEvent(type, { bubbles: true, cancelable: true, button: 0, buttons: 1, pointerId: 1, ...at });
      // jsdom's PointerEvent, or the stub's, may not take it from its init
      Object.defineProperty(e, 'pointerType', { value: 'touch' });
      s.item('a').firstElementChild!.dispatchEvent(e);
      return e;
    };
    const pan = () => {
      const e = new Event('touchmove', { bubbles: true, cancelable: true });
      s.item('a').dispatchEvent(e);
      return e.defaultPrevented;
    };
    const clicks = vi.fn();
    s.list.addEventListener('click', clicks);
    // a tap: the browser's click, not one of ours
    expect(touch('pointerdown', 10).defaultPrevented).toBe(false);
    touch('pointerup', 10);
    // a pan
    touch('pointerdown', 10);
    touch('pointermove', 40);
    expect(pan()).toBe(false);
    vi.advanceTimersByTime(1000);
    expect(s.list.querySelector('[data-dragging]')).toBeNull();
    touch('pointerup', 90);
    expect([s.moves, clicks.mock.calls.length]).toEqual([[], 0]);
    // held
    touch('pointerdown', 10);
    vi.advanceTimersByTime(400);
    expect(s.item('a').hasAttribute('data-dragging')).toBe(true);
    touch('pointermove', 90);
    expect(pan()).toBe(true);
    touch('pointerup', 90);
    expect(s.moves).toEqual(['a3']);
    s.dispose();
  });

  it('a finger held still on a row with a context menu opens it, and drags nothing', () => {
    const s = strip({ axis });
    const down = pointer('pointerdown', { x: 10, y: 10 });
    Object.defineProperty(down, 'pointerType', { value: 'touch' });
    s.item('a').firstElementChild!.dispatchEvent(down);
    vi.advanceTimersByTime(400);
    const menu = (handled: boolean) => {
      const e = new MouseEvent('contextmenu', { bubbles: true, cancelable: true });
      if (handled) s.item('a').addEventListener('contextmenu', (x) => x.preventDefault(), { once: true });
      s.item('a').dispatchEvent(e);
      vi.advanceTimersByTime(1);
    };
    menu(false);
    expect(s.item('a').hasAttribute('data-dragging')).toBe(true);
    menu(true);
    expect(s.item('a').hasAttribute('data-dragging')).toBe(false);
    s.dispose();
  });
});

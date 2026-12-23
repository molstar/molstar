/** @vitest-environment jsdom */
/** @jsxImportSource @molstar/ui/dom */

/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

import { afterEach, beforeAll, describe, expect, it } from 'vitest';
import { flushAnnouncements } from '../../../dom/announce.js';
import { flush, flushFrame, render } from '../../../dom/index.js';
import type { CropBox } from '../../../picture/crop-box.js';
import { state } from '../../../state.js';
import { announcerRegion } from '../../../testing/announcer.js';
import { axeViolations } from '../../../testing/axe.js';
import { lostReleases, stubPointerCapture } from '../../../testing/gestures.js';
import { Crop } from '../crop.js';

beforeAll(stubPointerCapture);
afterEach(() => {
  document.body.innerHTML = '';
});

const spoken = () => announcerRegion()?.textContent ?? '';

const box = { x: 0.2, y: 0.2, width: 0.4, height: 0.4 };

/** A crop over a 1000 × 500 picture shown 100 × 100, its host an undo history. */
function mount(first?: CropBox, options: { minSide?: number; gesture?: boolean; late?: boolean } = {}) {
  const value = state<CropBox | undefined>(first);
  const ready = state(true);
  const steps: (CropBox | undefined)[] = [];
  let before: CropBox | undefined;
  let changes = 0;
  const host = document.createElement('div');
  document.body.append(host);
  const dispose = render(
    () => (
      <Crop
        value={value}
        onChange={(b) => {
          changes++;
          value.set(b);
        }}
        {...(options.gesture === false
          ? {}
          : {
              gesture: {
                begin: () => void (before = value.value),
                commit: () => void steps.push(value.value),
                cancel: () => value.set(before),
              },
            })}
        size={{ width: 1000, height: 500 }}
        {...(options.minSide ? { minSide: options.minSide } : {})}
        ready={ready}
        data={{ mine: 'x' }}
      >
        <img alt="" />
      </Crop>
    ),
    host,
  );
  flush();
  const el = host.querySelector<HTMLElement>('[data-mine="x"]')!;
  el.getBoundingClientRect = () => ({ left: 0, top: 0, width: 100, height: 100 }) as DOMRect;
  const fire = (target: Element, type: string, x: number, y: number, init: PointerEventInit = {}) => {
    const e = new PointerEvent(type, {
      clientX: x,
      clientY: y,
      buttons: type === 'pointerup' ? 0 : 1,
      pointerId: 1,
      bubbles: true,
      cancelable: true,
      ...init,
    });
    target.dispatchEvent(e);
    flushFrame();
    return e;
  };
  const drag = (target: Element, from: [number, number], to: [number, number], init?: PointerEventInit) => {
    const down = fire(target, 'pointerdown', ...from, init);
    fire(el, 'pointermove', ...to, init);
    fire(el, 'pointerup', ...to, init);
    return down;
  };
  const key = (k: string, init: KeyboardEventInit = {}, type = 'keydown') => {
    const e = new KeyboardEvent(type, { key: k, bubbles: true, cancelable: true, ...init });
    (document.activeElement === el ? el : document.body).dispatchEvent(e);
    flush();
    return e;
  };
  const drawn = () => el.querySelector<HTMLElement>('[data-crop-box]');
  const handle = (h: string) => el.querySelector<HTMLElement>(`[data-crop-handle="${h}"]`)!;
  return { value, ready, steps, el, dispose, fire, drag, key, drawn, handle, changes: () => changes };
}

describe('a crop over a picture (crop §1)', () => {
  it('a drag draws the box, its handles resize it, inside moves it: each drag one step', () => {
    const m = mount();
    expect(m.drawn()).toBeNull();
    m.drag(m.el, [20, 20], [60, 60]);
    expect(m.drawn()!.getAttribute('style')).toBe('left: 20%; top: 20%; width: 40%; height: 40%');
    expect([...m.el.querySelectorAll<HTMLElement>('[data-crop-handle]')].map((h) => h.dataset.cropHandle)).toEqual([
      'nw',
      'n',
      'ne',
      'e',
      'se',
      's',
      'sw',
      'w',
    ]);
    const kept = m.drawn();
    m.drag(m.handle('se'), [60, 60], [80, 70]);
    expect(m.drawn()!.getAttribute('style')).toBe('left: 20%; top: 20%; width: 60%; height: 50%');
    m.drag(m.handle('w'), [20, 40], [10, 90]);
    expect(m.drawn()!.getAttribute('style')).toBe('left: 10%; top: 20%; width: 70%; height: 50%');
    // kept inside the picture
    m.drag(m.el, [40, 40], [90, 40]);
    expect(m.drawn()!.getAttribute('style')).toBe('left: 30%; top: 20%; width: 70%; height: 50%');
    expect(m.steps).toHaveLength(4);
    // what a press is on stays through its drag
    expect(m.drawn()).toBe(kept);
  });

  it('by touch as by mouse; a second finger is not the drag’s', () => {
    const m = mount();
    const touch = { pointerType: 'touch', pointerId: 5, buttons: 0 };
    m.fire(m.el, 'pointerdown', 20, 20, touch);
    m.fire(m.el, 'pointerdown', 90, 90, { ...touch, pointerId: 6 });
    m.fire(m.el, 'pointermove', 95, 95, { ...touch, pointerId: 6 });
    m.fire(m.el, 'pointermove', 50, 50, touch);
    m.fire(m.el, 'pointerup', 50, 50, touch);
    expect(m.drawn()!.getAttribute('style')).toBe('left: 20%; top: 20%; width: 30%; height: 30%');
    expect(m.steps).toHaveLength(1);
  });

  it('Escape in a drag gives the box back and reaches nothing else; so does a pointer lost', () => {
    const m = mount(box);
    let heard = 0;
    const listen = (e: KeyboardEvent) => void (e.key === 'Escape' && heard++);
    document.body.addEventListener('keydown', listen);
    m.fire(m.handle('e'), 'pointerdown', 60, 40);
    m.fire(m.el, 'pointermove', 90, 40);
    expect(m.value.value!.width).toBeCloseTo(0.7, 10);
    m.key('Escape');
    expect(m.value.value).toEqual(box);
    // the rest of the press changes nothing
    m.fire(m.el, 'pointermove', 95, 40);
    m.fire(m.el, 'pointerup', 95, 40);
    expect(m.value.value).toEqual(box);
    expect(heard).toBe(0);
    document.body.removeEventListener('keydown', listen);
    m.fire(m.el, 'pointerdown', 40, 40);
    m.fire(m.el, 'pointermove', 50, 40);
    m.fire(m.el, 'pointercancel', 50, 40);
    m.fire(m.el, 'pointermove', 70, 40);
    expect(m.value.value).toEqual(box);
    expect(m.steps).toHaveLength(0);
  });

  it('without a gesture Escape tells the box before; a press that moves nothing changes nothing', () => {
    const m = mount(box, { gesture: false });
    m.fire(m.el, 'pointerdown', 40, 40);
    m.fire(m.el, 'pointermove', 50, 40);
    m.key('Escape');
    expect(m.value.value).toEqual(box);
    m.fire(m.el, 'pointerup', 50, 40);
    const n = m.changes();
    m.drag(m.el, [5, 5], [5, 5]);
    // a click beside the box, not quite still, keeps it
    m.drag(m.el, [5, 5], [7, 6]);
    expect(m.changes()).toBe(n);
  });

  it('the picture’s smallest side is the caller’s; the whole picture is no box', () => {
    const m = mount(undefined, { minSide: 100 });
    m.drag(m.el, [50, 50], [55, 55]);
    // 100 px of 1000 × 500
    expect(m.drawn()!.getAttribute('style')).toBe('left: 50%; top: 50%; width: 10%; height: 20%');
    m.drag(m.handle('se'), [60, 70], [150, 150]);
    m.drag(m.handle('nw'), [50, 50], [-10, -10]);
    expect(m.value.value).toBeUndefined();
    expect(m.drawn()).toBeNull();
  });

  it('keys: an arrow is a pixel of the picture, Shift ten, Alt the right and bottom edges, Delete none', () => {
    const m = mount(box);
    m.el.focus();
    expect(m.key('ArrowRight').defaultPrevented).toBe(true);
    m.key('ArrowRight', {}, 'keyup');
    expect(m.value.value!.x).toBeCloseTo(0.2 + 1 / 1000, 10);
    m.key('ArrowDown', { shiftKey: true });
    m.key('ArrowDown', {}, 'keyup');
    expect(m.value.value!.y).toBeCloseTo(0.2 + 10 / 500, 10);
    m.key('ArrowLeft', { altKey: true });
    m.key('ArrowLeft', {}, 'keyup');
    expect(m.value.value!.x).toBeCloseTo(0.2 + 1 / 1000, 10);
    expect(m.value.value!.width).toBeCloseTo(0.4 - 1 / 1000, 10);
    m.key('Delete');
    expect(m.value.value).toBeUndefined();
    expect(m.steps).toHaveLength(4);
    // another command's
    const was = m.steps.length;
    m.value.set(box);
    expect(m.key('ArrowRight', { metaKey: true }).defaultPrevented).toBe(false);
    expect(m.steps).toHaveLength(was);
  });

  it('a key held is one step, and Escape gives the box back', () => {
    const m = mount(box);
    m.el.focus();
    for (let i = 0; i < 5; i++) m.key('ArrowRight', { repeat: i > 0 });
    expect(m.steps).toHaveLength(0);
    m.key('ArrowRight', {}, 'keyup');
    expect(m.steps).toHaveLength(1);
    expect(m.value.value!.x).toBeCloseTo(0.205, 10);
    m.key('ArrowRight', { altKey: true });
    m.key('ArrowRight', { altKey: true, repeat: true });
    m.key('Escape');
    m.key('ArrowRight', {}, 'keyup');
    expect(m.value.value!.width).toBeCloseTo(0.4, 10);
    expect(m.steps).toHaveLength(1);
  });

  it('a box is begun by keys: Alt and an arrow from the picture’s own edge; a plain arrow has nothing to move', () => {
    const m = mount();
    m.el.focus();
    m.key('ArrowLeft');
    m.key('ArrowLeft', {}, 'keyup');
    expect(m.value.value).toBeUndefined();
    expect(m.steps).toHaveLength(0);
    m.key('ArrowLeft', { altKey: true, shiftKey: true });
    m.key('ArrowLeft', {}, 'keyup');
    expect(m.value.value).toEqual({ x: 0, y: 0, width: 0.99, height: 1 });
  });

  it('what a key did is said once, when it is let go', () => {
    const m = mount(box);
    m.el.focus();
    m.key('ArrowRight');
    m.key('ArrowRight', { repeat: true });
    expect(spoken()).not.toContain('px');
    m.key('ArrowRight', {}, 'keyup');
    flushAnnouncements();
    expect(spoken()).toContain('400 × 200 px, from 202, 100');
    m.key('Delete');
    flushAnnouncements();
    expect(spoken()).toContain('No crop');
  });

  it('a press takes the focus and no selection; no stop for Tab before there is a picture', () => {
    const m = mount(box);
    expect(m.drag(m.handle('se'), [60, 60], [70, 70]).defaultPrevented).toBe(true);
    expect(document.activeElement).toBe(m.el);
    m.ready.set(false);
    flush();
    expect(m.el.hasAttribute('tabindex')).toBe(false);
  });

  it('a lost release leaves nothing behind; no violation with a box', async () => {
    const m = mount(box);
    expect(await axeViolations(m.el)).toBe('');
    const r = lostReleases({
      target: () => m.el,
      from: { x: 40, y: 40 },
      to: { x: 50, y: 40 },
      reset: () => m.value.set(box),
      worked: () => {
        flush();
        return Math.abs(m.value.value!.x - 0.3) < 1e-9;
      },
    });
    expect(r).toEqual({ grown: 0, worked: true });
  });
});

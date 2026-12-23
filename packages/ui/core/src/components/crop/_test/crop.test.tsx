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
import type { PictureSize } from '../../../picture/size.js';
import { state } from '../../../state.js';
import { announcerRegion } from '../../../testing/announcer.js';
import { axeViolations } from '../../../testing/axe.js';
import { lostReleases, stubPointerCapture } from '../../../testing/gestures.js';
import { Crop } from '../crop.js';
import { fittedRect } from '../picture-rect.js';

beforeAll(stubPointerCapture);
afterEach(() => {
  document.body.innerHTML = '';
});

const spoken = () => announcerRegion()?.textContent ?? '';

const box = { x: 0.2, y: 0.2, width: 0.4, height: 0.4 };

/** A crop over a 1000 × 500 picture shown 100 × 100, its host an undo history. */
function mount(first?: CropBox, options: { minSide?: number; gesture?: boolean; size?: PictureSize } = {}) {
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
        size={options.size ?? { width: 1000, height: 500 }}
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

  it('a box drawn where there was none and cleared again is two steps', () => {
    const m = mount();
    m.drag(m.el, [20, 20], [60, 60]);
    m.key('Delete');
    expect(m.steps.map((b) => !!b)).toEqual([true, false]);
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

  /** The picture laid out at `rect` in its 100 × 100 column (jsdom has no layout). */
  function lay(m: ReturnType<typeof mount>, rect: { left: number; top: number; width: number; height: number }) {
    const img = m.el.querySelector('img')!;
    img.getBoundingClientRect = () => rect as DOMRect;
    return img;
  }
  const frame = (m: ReturnType<typeof mount>) => m.el.querySelector<HTMLElement>('[data-crop-frame]')!;

  it('the fractions are the picture’s, whatever it lies in: a narrow image in a wide column', () => {
    const m = mount();
    lay(m, { left: 0, top: 0, width: 50, height: 80 });
    m.drag(m.el, [10, 8], [30, 40]);
    expect(m.value.value!.x).toBeCloseTo(0.2, 10);
    expect(m.value.value!.y).toBeCloseTo(0.1, 10);
    expect(m.value.value!.width).toBeCloseTo(0.4, 10);
    expect(m.value.value!.height).toBeCloseTo(0.4, 10);
    // the box is drawn over the picture, not the column
    expect(frame(m).getAttribute('style')).toBe('left: 0%; top: 0%; width: 50%; height: 80%');
    expect(frame(m).contains(m.drawn())).toBe(true);
    // beside the picture there is nothing to crop
    const was = m.value.value;
    m.drag(m.el, [70, 20], [95, 60]);
    expect(m.value.value).toBe(was);
  });

  it('a letterbox (`object-fit`) is not the picture', () => {
    const whole = { left: 0, top: 0, width: 100, height: 100 };
    // 2 : 1 in a square: a quarter empty over and under it
    const wide = { width: 200, height: 100 };
    expect(fittedRect(whole, wide, 'contain', '50% 50%')).toEqual({ left: 0, top: 25, width: 100, height: 50 });
    expect(fittedRect(whole, wide, 'contain', '0% 100%')).toEqual({ left: 0, top: 50, width: 100, height: 50 });
    expect(fittedRect(whole, wide, 'contain', '0px 10px')).toEqual({ left: 0, top: 10, width: 100, height: 50 });
    expect(fittedRect(whole, wide, 'cover', '50% 50%')).toEqual({ left: -50, top: 0, width: 200, height: 100 });
    expect(fittedRect(whole, wide, 'none', '50% 50%')).toEqual({ left: -50, top: 0, width: 200, height: 100 });
    expect(fittedRect(whole, { width: 20, height: 10 }, 'scale-down', '50% 50%')).toEqual({
      left: 40,
      top: 45,
      width: 20,
      height: 10,
    });
    expect(fittedRect(whole, wide, 'fill', '50% 50%')).toEqual(whole);
    // not loaded yet
    expect(fittedRect(whole, { width: 0, height: 0 }, 'contain', '50% 50%')).toEqual(whole);
  });

  it('a press that draws nothing, or is drawn out and back, calls nothing off: the host’s gesture is cancelled', () => {
    let cancelled = 0;
    let committed = 0;
    // a host that follows its content: any change told ends that
    let follows = true;
    // the box followed is the whole picture
    const value = state<CropBox | undefined>({ x: 0, y: 0, width: 1, height: 1 });
    const host = document.createElement('div');
    document.body.append(host);
    render(
      () => (
        <Crop
          value={value}
          size={{ width: 1000, height: 500 }}
          onChange={(b) => {
            follows = false;
            value.set(b);
          }}
          gesture={{
            begin: () => {},
            commit: () => void committed++,
            cancel: () => {
              cancelled++;
              follows = true;
              value.set(first);
            },
          }}
        />
      ),
      host,
    );
    flush();
    const el = host.firstElementChild as HTMLElement;
    el.getBoundingClientRect = () => ({ left: 0, top: 0, width: 100, height: 100 }) as DOMRect;
    const go = (...at: [string, number][]) => {
      for (const [type, x] of at) {
        el.dispatchEvent(
          new PointerEvent(type, {
            clientX: x,
            clientY: x,
            buttons: type === 'pointerup' ? 0 : 1,
            pointerId: 1,
            bubbles: true,
          }),
        );
        flushFrame();
      }
    };
    let first = value.value;
    // moved where it cannot go
    go(['pointerdown', 40], ['pointermove', 42], ['pointerup', 42]);
    expect(follows).toBe(true);
    // beside the box: under the slop, then out and back
    first = box;
    value.set(box);
    go(['pointerdown', 80], ['pointermove', 82], ['pointerup', 82]);
    expect(follows).toBe(true);
    go(['pointerdown', 80], ['pointermove', 95], ['pointermove', 81], ['pointerup', 81]);
    expect(follows).toBe(true);
    expect(value.value).toEqual(box);
    // inside: moved and back
    go(['pointerdown', 40], ['pointermove', 50], ['pointermove', 40], ['pointerup', 40]);
    expect(follows).toBe(true);
    expect([committed, cancelled]).toEqual([0, 4]);
    go(['pointerdown', 40], ['pointermove', 50], ['pointerup', 50]);
    expect(follows).toBe(false);
    expect(committed).toBe(1);
  });

  it('a picture with no size takes no arrow (never a box that is no number); Delete asks for none even with no box', () => {
    const m = mount(box, { size: { width: 0, height: 0 } });
    m.el.focus();
    for (const k of ['ArrowRight', 'ArrowDown']) {
      m.key(k);
      m.key(k, {}, 'keyup');
      m.key(k, { altKey: true });
      m.key(k, {}, 'keyup');
    }
    expect(m.value.value).toEqual(box);
    m.value.set(undefined);
    const n = m.changes();
    // a host that shows no box yet but follows its content is told
    expect(m.key('Delete').defaultPrevented).toBe(true);
    expect(m.changes()).toBe(n + 1);
    expect(m.value.value).toBeUndefined();
    expect(m.steps).toHaveLength(0);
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

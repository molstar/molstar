// @vitest-environment jsdom
/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

import { afterEach, describe, expect, it } from 'vitest';
import {
  DefaultClickSlop,
  InputObserver,
  isClickMove,
  normalizeWheel,
  type PinchInput,
  type WheelInput,
} from '../input-observer.js';

function setup() {
  const host = document.createElement('div');
  document.body.appendChild(host);
  const root = host.attachShadow({ mode: 'open' });
  const parent = document.createElement('div');
  const element = document.createElement('div');
  parent.appendChild(element);
  root.appendChild(parent);
  element.getBoundingClientRect = () => ({ left: 0, top: 0, width: 100, height: 100 }) as DOMRect;
  const other = document.createElement('input');
  root.appendChild(other);
  return { host, element, other, observer: InputObserver.fromElement(element) };
}

describe('input-observer in a shadow root', () => {
  afterEach(() => {
    document.body.innerHTML = '';
  });

  it('reports a move from inside the shadow root as on the element', () => {
    const { element, other, observer } = setup();
    const moves: boolean[] = [];
    observer.move.subscribe((m) => moves.push(m.onElement));

    // the window listener sees the event retargeted to the host
    element.dispatchEvent(new MouseEvent('mousemove', { clientX: 10, clientY: 10, bubbles: true, composed: true }));
    other.dispatchEvent(new MouseEvent('mousemove', { clientX: 10, clientY: 10, bubbles: true, composed: true }));
    expect(moves).toEqual([true, false]);
    observer.dispose();
  });

  it('reports keys from inside the shadow root as on the element', () => {
    const { element, other, observer } = setup();
    const keys: string[] = [];
    observer.keyDown.subscribe((k) => keys.push(k.key));

    element.dispatchEvent(new MouseEvent('mousemove', { clientX: 10, clientY: 10, bubbles: true, composed: true }));
    element.dispatchEvent(new KeyboardEvent('keydown', { key: 'a', bubbles: true, composed: true }));
    other.dispatchEvent(new KeyboardEvent('keydown', { key: 'b', bubbles: true, composed: true }));
    expect(keys).toEqual(['a']);
    observer.dispose();
  });

  it('keeps the behavior outside shadow roots', () => {
    const element = document.createElement('div');
    document.body.appendChild(element);
    element.getBoundingClientRect = () => ({ left: 0, top: 0, width: 100, height: 100 }) as DOMRect;
    const observer = InputObserver.fromElement(element);
    const moves: boolean[] = [];
    observer.move.subscribe((m) => moves.push(m.onElement));
    element.dispatchEvent(new MouseEvent('mousemove', { clientX: 10, clientY: 10, bubbles: true }));
    document.body.dispatchEvent(new MouseEvent('mousemove', { clientX: 10, clientY: 10, bubbles: true }));
    expect(moves).toEqual([true, false]);
    observer.dispose();
  });
});

describe('input-observer keys held and let go', () => {
  afterEach(() => {
    document.body.innerHTML = '';
  });

  /** An observer on an element with the pointer over it, and a field beside it. */
  function keys() {
    const element = document.createElement('div');
    const field = document.createElement('input');
    document.body.append(element, field);
    element.getBoundingClientRect = () => ({ left: 0, top: 0, width: 100, height: 100 }) as DOMRect;
    const observer = InputObserver.fromElement(element);
    element.dispatchEvent(new MouseEvent('mousemove', { clientX: 10, clientY: 10, bubbles: true }));
    const ups: string[] = [];
    observer.keyUp.subscribe((k) => ups.push(`${k.code}:${k.key}`));
    return { element, field, observer, ups };
  }
  const key = (type: string, code: string, k: string) => new KeyboardEvent(type, { code, key: k, bubbles: true });

  it('a key pressed on the element and let go in a field is heard let go, by its code (Shift’s R for r)', () => {
    const { element, field, observer, ups } = keys();
    element.dispatchEvent(key('keydown', 'KeyR', 'r'));
    field.dispatchEvent(key('keyup', 'KeyR', 'R'));
    expect(ups).toEqual(['KeyR:R']);
    // let go once: its next keyup in the field is a field's
    field.dispatchEvent(key('keyup', 'KeyR', 'r'));
    expect(ups).toEqual(['KeyR:R']);
    observer.dispose();
  });

  it('a key with the focus on a container of the element is heard; a field’s, a menu’s and one it took are not', () => {
    const stage = document.createElement('div');
    stage.tabIndex = 0;
    const menu = document.createElement('div');
    const { element, field, observer } = keys();
    document.body.append(stage);
    stage.append(element, menu, field);
    const down: [string, boolean | undefined][] = [];
    observer.keyDown.subscribe((k) => down.push([k.code, k.around]));
    const press = (on: Element, code: string) =>
      on.dispatchEvent(new KeyboardEvent('keydown', { code, key: code, bubbles: true, cancelable: true }));
    stage.addEventListener('keydown', (e) => e.code === 'KeyF' && e.preventDefault());
    press(stage, 'KeyW');
    press(stage, 'KeyF');
    press(menu, 'KeyA');
    press(field, 'KeyS');
    press(element, 'KeyD');
    expect(down).toEqual([
      ['KeyW', true],
      ['KeyD', undefined],
    ]);
    observer.dispose();
  });

  it('a keyup in a field for a key never pressed on the element is not heard', () => {
    const { field, observer, ups } = keys();
    field.dispatchEvent(key('keydown', 'KeyP', 'p'));
    field.dispatchEvent(key('keyup', 'KeyP', 'p'));
    expect(ups).toEqual([]);
    observer.dispose();
  });

  it('the window’s blur lets every held key go, once', () => {
    const { element, observer, ups } = keys();
    element.dispatchEvent(key('keydown', 'KeyW', 'w'));
    element.dispatchEvent(key('keydown', 'KeyA', 'a'));
    window.dispatchEvent(new Event('blur'));
    expect(ups).toEqual(['KeyW:w', 'KeyA:a']);
    window.dispatchEvent(new Event('blur'));
    expect(ups).toEqual(['KeyW:w', 'KeyA:a']);
    observer.dispose();
  });
});

describe('input-observer click slop', () => {
  afterEach(() => {
    document.body.innerHTML = '';
  });

  /** A press at (10, 10) released 5 px to the right: the clicks it reported. */
  function press5px(observer: InputObserver, element: Element) {
    const clicks: number[] = [];
    observer.click.subscribe((c) => clicks.push(c.x));
    element.dispatchEvent(new MouseEvent('mousedown', { clientX: 10, clientY: 10, buttons: 1, bubbles: true }));
    window.dispatchEvent(new MouseEvent('mousemove', { clientX: 15, clientY: 10, buttons: 1 }));
    window.dispatchEvent(new MouseEvent('mouseup', { clientX: 15, clientY: 10, buttons: 0, button: 0 }));
    return clicks;
  }

  function element() {
    const element = document.createElement('div');
    document.body.appendChild(element);
    element.getBoundingClientRect = () => ({ left: 0, top: 0, width: 100, height: 100 }) as DOMRect;
    return element;
  }

  it('defaults to Mol* 5.x values', () => {
    const observer = InputObserver.fromElement(element());
    expect(observer.clickSlop).toEqual({ pointer: 4, touch: 4, xr: 20 });
    expect(InputObserver.create().clickSlop).toEqual(DefaultClickSlop);
    observer.dispose();
  });

  /** A single touch along `path` (page coordinates), released at its end: the clicks it reported. */
  function touchAlong(observer: InputObserver, element: Element, path: readonly (readonly [number, number])[]) {
    const clicks: number[] = [];
    observer.click.subscribe((c) => clicks.push(c.x));
    const touchEvent = (type: string, at?: readonly [number, number]) => {
      const e = new Event(type, { bubbles: true, cancelable: true });
      const touches = at ? [{ clientX: at[0], clientY: at[1], pageX: at[0], pageY: at[1], target: element }] : [];
      Object.defineProperty(e, 'touches', { value: touches });
      element.dispatchEvent(e);
    };
    touchEvent('touchstart', path[0]);
    for (const at of path.slice(1)) touchEvent('touchmove', at);
    touchEvent('touchend');
    return clicks;
  }

  it('a touch: a path of exactly the slop (4 px) is a click (Mol* 5.x); a jittery 12 px path ending 3 px away a drag', () => {
    const e = element();
    const observer = InputObserver.fromElement(e);
    expect(
      touchAlong(observer, e, [
        [10, 10],
        [12, 10],
        [14, 10],
      ]),
    ).toEqual([14]);
    // the path's length counts, not where it ended: 3 px away, 12 px moved
    expect(
      touchAlong(observer, e, [
        [10, 10],
        [14, 10],
        [10, 10],
        [14, 10],
        [13, 10],
      ]),
    ).toEqual([]);
    observer.dispose();
  });

  it('a press that is a click drags nothing; one past the slop drags from where it is, told from its press', () => {
    const e = element();
    for (const k of ['clientWidth', 'clientHeight']) Object.defineProperty(e, k, { value: 100 });
    const observer = InputObserver.fromElement(e);
    const drags: [number, boolean, number][] = [];
    const clicks: number[] = [];
    observer.drag.subscribe((d) => drags.push([d.x, d.isStart, Math.round(d.dx * 100)]));
    observer.click.subscribe((c) => clicks.push(c.x));
    const mouse = (type: string, x: number, buttons: number, on: EventTarget = window) =>
      on.dispatchEvent(new MouseEvent(type, { clientX: x, clientY: 10, buttons, button: 0, bubbles: true }));
    mouse('mousedown', 10, 1, e);
    for (const x of [11, 12, 13, 12]) mouse('mousemove', x, 1);
    mouse('mouseup', 12, 0);
    expect([drags, clicks]).toEqual([[], [12]]);
    mouse('mousedown', 10, 1, e);
    for (const x of [12, 15, 17, 11]) mouse('mousemove', x, 1);
    mouse('mouseup', 11, 0);
    // back within the slop: a drag still
    expect(clicks).toEqual([12]);
    expect(drags).toEqual([
      [15, true, 5],
      [17, false, 2],
      [11, false, -6],
    ]);
    drags.length = 0;
    // a finger's by its path
    observer.clickSlop = { ...observer.clickSlop, touch: 10 };
    touchAlong(observer, e, [
      [10, 10],
      [16, 10],
      [12, 10],
    ]);
    expect(drags).toEqual([]);
    touchAlong(observer, e, [
      [10, 10],
      [16, 10],
      [11, 10],
    ]);
    expect(drags).toEqual([[11, true, 1]]);
    observer.dispose();
  });

  it('isClickMove: under the slop for a pointer and XR, at most it for a touch', () => {
    expect(isClickMove('pointer', 4, DefaultClickSlop)).toBe(false);
    expect(isClickMove('pointer', 3.9, DefaultClickSlop)).toBe(true);
    expect(isClickMove('touch', 4, DefaultClickSlop)).toBe(true);
    expect(isClickMove('touch', 4.1, DefaultClickSlop)).toBe(false);
    expect(isClickMove('xr', 20, DefaultClickSlop)).toBe(false);
  });

  it('a 5 px move is a click at slop 6 and a drag at 4', () => {
    const e = element();
    const wide = InputObserver.fromElement(e, { clickSlop: { pointer: 6 } });
    expect(press5px(wide, e)).toEqual([15]);
    wide.dispose();

    const narrow = InputObserver.fromElement(e, { clickSlop: { pointer: 4 } });
    expect(press5px(narrow, e)).toEqual([]);
    // set later: the next press reads it
    narrow.clickSlop = { ...narrow.clickSlop, pointer: 6 };
    expect(press5px(narrow, e)).toEqual([15]);
    narrow.dispose();
  });
});

describe('input-observer wheel', () => {
  afterEach(() => {
    document.body.innerHTML = '';
  });

  it('normalizeWheel: a pixel delta at its size in pixelSpin, the spins as before', () => {
    // pixel deltas without a legacy wheelDelta: the spin rounds up to a notch, the pixel spin does not
    expect(normalizeWheel({ deltaX: 0, deltaY: 4, deltaMode: 0 })).toMatchObject({ spinY: 1, pixelSpinY: 0.04 });
    expect(normalizeWheel({ deltaX: 0, deltaY: -100, deltaMode: 0 })).toMatchObject({ spinY: -1, pixelSpinY: -1 });
    expect(normalizeWheel({ deltaX: 6, deltaY: 0, deltaMode: 0 })).toMatchObject({
      spinX: 1,
      pixelSpinX: 0.06,
      spinY: 0,
      pixelSpinY: 0,
    });
    // a pixel delta with its legacy wheelDelta: the spin from it, the pixel spin the same where they agree
    expect(normalizeWheel({ deltaX: 0, deltaY: 100, deltaMode: 0, wheelDelta: -120 })).toMatchObject({
      spinY: 1,
      pixelSpinY: 1,
    });
    // a line delta: its spin
    expect(normalizeWheel({ deltaX: 0, deltaY: 3, deltaMode: 1 })).toMatchObject({ spinY: 1, pixelSpinY: 1, dy: 120 });
    // a page delta: its spin
    expect(normalizeWheel({ deltaX: 0, deltaY: -1, deltaMode: 2 })).toMatchObject({ spinY: -1, pixelSpinY: -1 });
    // a legacy event: its spin
    expect(normalizeWheel({ wheelDelta: 240 })).toMatchObject({ spinY: -2, pixelSpinY: -2, dy: -20 });
    expect(normalizeWheel({ detail: 3 })).toMatchObject({ spinY: 3, pixelSpinY: 3 });
  });

  it('emits the pixel spin of a wheel event', () => {
    const element = document.createElement('div');
    document.body.appendChild(element);
    element.getBoundingClientRect = () => ({ left: 0, top: 0, width: 100, height: 100 }) as DOMRect;
    const observer = InputObserver.fromElement(element);
    const wheels: WheelInput[] = [];
    observer.wheel.subscribe((w) => wheels.push(w));
    element.dispatchEvent(new WheelEvent('wheel', { clientX: 10, clientY: 10, deltaY: 4, deltaMode: 0 }));
    element.dispatchEvent(new WheelEvent('wheel', { clientX: 10, clientY: 10, deltaY: 3, deltaMode: 1 }));
    expect(wheels.map((w) => [w.spinY, w.pixelSpinY])).toEqual([
      [1, 0.04],
      [1, 1],
    ]);
    observer.dispose();
  });

  it('says a Ctrl wheel with no Control key held a pinch, its modifiers the held keys', () => {
    const element = document.createElement('div');
    document.body.appendChild(element);
    element.getBoundingClientRect = () => ({ left: 0, top: 0, width: 100, height: 100 }) as DOMRect;
    const observer = InputObserver.fromElement(element);
    const wheels: WheelInput[] = [];
    observer.wheel.subscribe((w) => wheels.push(w));
    const wheel = (ctrlKey: boolean) =>
      element.dispatchEvent(new WheelEvent('wheel', { clientX: 10, clientY: 10, deltaY: 4, ctrlKey }));
    // a trackpad's pinch: Ctrl on the wheel event alone
    wheel(true);
    // a plain scroll
    wheel(false);
    // Control held, then a Ctrl wheel: no pinch
    window.dispatchEvent(new KeyboardEvent('keydown', { key: 'Control', ctrlKey: true }));
    wheel(true);
    window.dispatchEvent(new KeyboardEvent('keyup', { key: 'Control', ctrlKey: false }));
    expect(wheels.map((w) => [w.isPinch, w.modifiers.control])).toEqual([
      [true, false],
      [false, false],
      [false, true],
    ]);
    observer.dispose();
  });
});

describe('input-observer pinch', () => {
  afterEach(() => {
    document.body.innerHTML = '';
  });

  it("gives the centre of a two-touch pinch in the element's pixels", () => {
    const element = document.createElement('div');
    document.body.appendChild(element);
    // the element at (40, 30) in the viewport, the page scrolled by (5, 7)
    element.getBoundingClientRect = () => ({ left: 40, top: 30, width: 200, height: 100 }) as DOMRect;
    const observer = InputObserver.fromElement(element);
    const pinches: PinchInput[] = [];
    observer.pinch.subscribe((p) => pinches.push(p));
    const touchEvent = (type: string, at: readonly (readonly [number, number])[]) => {
      const e = new Event(type, { bubbles: true, cancelable: true });
      const touches = at.map(([x, y]) => ({ clientX: x, clientY: y, pageX: x + 5, pageY: y + 7, target: element }));
      Object.defineProperty(e, 'touches', { value: touches });
      element.dispatchEvent(e);
    };
    touchEvent('touchstart', [
      [60, 50],
      [100, 70],
    ]);
    touchEvent('touchmove', [
      [50, 40],
      [130, 80],
    ]);
    expect(pinches.map((p) => [p.isStart, p.centerX, p.centerY, p.centerPageX, p.centerPageY])).toEqual([
      [true, 40, 30, 85, 67],
      [false, 50, 30, 95, 67],
    ]);
    observer.dispose();
  });
});

// @vitest-environment jsdom
/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

// An element drawn at another size than it is laid out (a CSS transform): points are in its local px.

import { afterEach, describe, expect, it } from 'vitest';
import { eventOffset } from '../event-offset.js';
import { InputObserver, type DragInput, type MoveInput, type PinchInput } from '../input-observer.js';

/** An element laid out 100 × 100 and drawn at `scale`, its corner at (10, 20) of the window. */
function scaled(scale: number) {
  const element = document.createElement('div');
  document.body.appendChild(element);
  for (const k of ['offsetWidth', 'offsetHeight', 'clientWidth', 'clientHeight'])
    Object.defineProperty(element, k, { value: 100 });
  element.getBoundingClientRect = () => ({ left: 10, top: 20, width: 100 * scale, height: 100 * scale }) as DOMRect;
  /** The window's point over the local one. */
  const at = (x: number, y: number) => ({ clientX: 10 + x * scale, clientY: 20 + y * scale });
  return { element, at };
}

const mouse = (on: EventTarget, type: string, at: { clientX: number; clientY: number }, buttons = 0) =>
  on.dispatchEvent(new MouseEvent(type, { ...at, buttons, button: 0, bubbles: true }));

afterEach(() => {
  document.body.innerHTML = '';
});

describe.each([0.5, 1, 2])('an element shown at %s', (scale) => {
  it('eventOffset gives the local point', () => {
    const { element, at } = scaled(scale);
    expect(eventOffset([0, 0], at(80, 40) as MouseEvent, element)).toEqual([80, 40]);
  });

  it('the observer: the pointer, whether it is inside, and a drag are in local px', () => {
    const { element, at } = scaled(scale);
    const observer = InputObserver.fromElement(element);
    const moves: MoveInput[] = [];
    const drags: DragInput[] = [];
    observer.move.subscribe((m) => moves.push(m));
    observer.drag.subscribe((d) => drags.push(d));
    mouse(element, 'mousemove', at(80, 40));
    mouse(element, 'mousemove', at(120, 40));
    expect(moves.map((m) => [m.x, m.y, m.inside])).toEqual([
      [80, 40, true],
      [120, 40, false],
    ]);
    mouse(element, 'mousedown', at(20, 20), 1);
    mouse(window, 'mousemove', at(50, 20), 1);
    expect(drags.map((d) => [d.x, d.dx])).toEqual([[50, 0.3]]);
    mouse(window, 'mouseup', at(50, 20));
    observer.dispose();
  });

  it('a pinch: its centre and its distance in local px', () => {
    const { element, at } = scaled(scale);
    const observer = InputObserver.fromElement(element);
    const pinches: PinchInput[] = [];
    observer.pinch.subscribe((p) => pinches.push(p));
    const touch = (type: string, points: [number, number][]) => {
      const e = new Event(type, { bubbles: true, cancelable: true });
      const touches = points.map(([x, y]) => {
        const c = at(x, y);
        return { ...c, pageX: c.clientX, pageY: c.clientY, target: element };
      });
      Object.defineProperty(e, 'touches', { value: touches });
      element.dispatchEvent(e);
    };
    touch('touchstart', [
      [20, 50],
      [60, 50],
    ]);
    touch('touchmove', [
      [10, 50],
      [90, 50],
    ]);
    expect(pinches.map((p) => [p.centerX, p.distance, p.delta, p.fraction])).toEqual([
      [40, 40, 0, 1],
      [50, 80, -40, 0.5],
    ]);
    observer.dispose();
  });

  it('the click slop stays in screen px', () => {
    const { element } = scaled(scale);
    const observer = InputObserver.fromElement(element);
    let clicks = 0;
    observer.click.subscribe(() => clicks++);
    const press = (moved: number) => {
      mouse(element, 'mousedown', { clientX: 20, clientY: 30 }, 1);
      mouse(window, 'mousemove', { clientX: 20 + moved, clientY: 30 }, 1);
      mouse(window, 'mouseup', { clientX: 20 + moved, clientY: 30 });
    };
    press(3);
    press(5);
    expect(clicks).toBe(1);
    observer.dispose();
  });
});

describe('a box within a pixel of its layout', () => {
  it('is not scaled: the layout size is rounded', () => {
    const { element } = scaled(1);
    element.getBoundingClientRect = () => ({ left: 0, top: 0, width: 100.4, height: 99.6 }) as DOMRect;
    expect(eventOffset([0, 0], { clientX: 50, clientY: 50 } as MouseEvent, element)).toEqual([50, 50]);
  });
});

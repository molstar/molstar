// @vitest-environment jsdom
/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

import { afterEach, describe, expect, it } from 'vitest';
import { DefaultClickSlop, InputObserver } from '../input-observer.js';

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

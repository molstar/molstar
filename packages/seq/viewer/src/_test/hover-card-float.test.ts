// @vitest-environment jsdom
/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

// The default card floats as the library's parts do (_spec/composition.md "Ports", Hover card): in the top layer, where
// `placeCard` says inside the canvas, past its edge where the canvas has no room clear of the anchor, and with the page.

import { afterEach, describe, expect, it, vi } from 'vitest';
import { type HoverCardPlace, placeCard } from '../hover-card.js';
import { cardDomPort } from '../hover-card-dom.js';
import { lazyCard } from '../mount-hover-card.js';

const Size = { width: 120, height: 60 };
const card = { title: 'p 12', rows: [{ label: 'Letter', value: 'A' }], text: '' };
const at = (view: { width: number; height: number }, y: number): HoverCardPlace => ({
  anchor: { x: 100, y, width: 8, height: 12 },
  pointer: { x: 104, y: y + 6 },
  view: { x: 0, y: 0, ...view },
  side: 'above',
  x: 0,
  y: 0,
});

let top = 300;
function setup() {
  top = 300;
  const host = document.createElement('div');
  document.body.append(host);
  // the canvas's element at (50, top) of the window; a seat where its transform puts it in it
  vi.spyOn(Element.prototype, 'getBoundingClientRect').mockImplementation(function (this: Element) {
    const s = (this as HTMLElement).style;
    const [, x, y] = /translate\(([-\d.]+)px, ([-\d.]+)px\)/.exec(s.transform) ?? [0, 0, 0];
    const inHost = this.className === 'seq-hover-seat';
    return inHost
      ? new DOMRect(50 + +x, top + +y, Number.parseFloat(s.width), Number.parseFloat(s.height))
      : new DOMRect(50, top, 600, 40);
  });
  // the canvas's element laid out as wide as its box: shown at 1
  vi.spyOn(HTMLElement.prototype, 'offsetWidth', 'get').mockImplementation(function (this: HTMLElement) {
    return this === host ? 600 : Size.width;
  });
  vi.spyOn(HTMLElement.prototype, 'offsetHeight', 'get').mockImplementation(function (this: HTMLElement) {
    return this === host ? 40 : Size.height;
  });
  const port = cardDomPort()(host);
  const box = host.querySelector<HTMLElement>('.seq-hover-card')!;
  const where = () => /translate\(([-\d.]+)px, ([-\d.]+)px\)/.exec(box.style.transform)!.slice(1).map(Number);
  return { host, port, box, where };
}

afterEach(() => {
  vi.restoreAllMocks();
  document.body.innerHTML = '';
});

describe('the default card’s place', () => {
  it('is `placeCard`’s in the canvas, in the top layer; a show again moves it', () => {
    const { port, box, where } = setup();
    const place = at({ width: 600, height: 400 }, 200);
    port.show(card, place);
    const p = placeCard(place.anchor, place.pointer, place.view, Size);
    expect(where()).toEqual([50 + p.x, 300 + p.y]);
    expect(box.getAttribute('popover')).toBe('manual');
    expect(box.dataset.side).toBe('above');
    expect(box.style.pointerEvents).toBe('none');
    port.show(card, at({ width: 600, height: 400 }, 240));
    expect(where()).toEqual([50 + p.x, 340 + p.y]);
    port.hide();
    expect(box.style.display).toBe('none');
    port.dispose?.();
  });

  it('is past the edge of a canvas with room on no side, never over what it is about', () => {
    const { port, box, where } = setup();
    const place = at({ width: 160, height: 40 }, 14);
    port.show(card, place);
    const [, y] = where();
    // above the anchor in the window (its top at 314), out of a canvas 40 high
    expect(y + Size.height).toBeLessThanOrEqual(314);
    expect(box.dataset.side).toBe('above');
    port.dispose?.();
  });

  it('goes with the page while shown, and with the canvas when that is taken away', async () => {
    const { host, port, box, where } = setup();
    port.show(card, at({ width: 600, height: 400 }, 200));
    const [x, y] = where();
    top -= 100;
    document.dispatchEvent(new Event('scroll'));
    expect(where()).toEqual([x, y - 100]);
    host.remove();
    await vi.waitFor(() => expect(box.style.display).toBe('none'));
    port.dispose?.();
  });

  it('hidden while its anchor is out of sight, it shows again; hidden, it holds no place in the canvas', () => {
    const { host, port, box } = setup();
    const seat = host.querySelector<HTMLElement>('.seq-hover-seat')!;
    const place = at({ width: 600, height: 400 }, 200);
    expect(seat.style.display).toBe('none');
    port.show(card, place);
    expect(seat.style.display).toBe('');
    top = -900;
    document.dispatchEvent(new Event('scroll'));
    expect(box.hasAttribute('data-float-away')).toBe(true);
    port.hide();
    expect(seat.style.display).toBe('none');
    top = 300;
    port.show(card, place);
    expect([box.hasAttribute('data-float-away'), box.style.clipPath, box.style.display]).toEqual([false, '', '']);
    port.dispose?.();
  });

  it('is not drawn over an open menu: a menu stays on top', () => {
    const { host, port, box } = setup();
    const menu = document.createElement('div');
    menu.setAttribute('role', 'menu');
    let left = 60;
    menu.getBoundingClientRect = () => new DOMRect(left, 400, 200, 200);
    host.append(menu);
    const place = at({ width: 600, height: 400 }, 200);
    port.show(card, place);
    expect(box.style.visibility).toBe('hidden');
    left = 900;
    port.show(card, place);
    expect(box.style.visibility).toBe('');
    port.dispose?.();
  });
});

describe('the card’s code', () => {
  it('that failed to load is asked for again by the next card', async () => {
    const shown: string[] = [];
    let asked = 0;
    const port = lazyCard(async () => {
      if (++asked === 1) throw new Error('offline');
      return () => ({ show: (c) => void shown.push(c.title), hide() {} });
    })(document.createElement('div'))!;
    const place = at({ width: 600, height: 400 }, 200);
    port.show(card, place);
    await expect(port.loaded!()).rejects.toThrow('offline');
    // asked for no more: nothing to wait for
    await port.loaded!();
    port.show(card, place);
    await port.loaded!();
    expect([asked, shown]).toEqual([2, [card.title]]);
  });
});

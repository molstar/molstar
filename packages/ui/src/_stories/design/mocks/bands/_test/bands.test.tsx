/** @vitest-environment jsdom */
/** @jsxImportSource @molstar/ui/dom */

/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

import { afterEach, describe, expect, it } from 'vitest';
import { flush, render } from '../../../../../dom/index.js';
import { BandsModel, DefaultArea, standInBands } from '../bands-model.js';
import { BandsDemo } from '../bands-view.js';

// The bands mock's twin: each gesture once, with the browser's event order, so the mock keeps working until the built
// `band` placement deletes it.

let dispose: (() => void) | undefined;
afterEach(() => {
  dispose?.();
  dispose = undefined;
  document.body.innerHTML = '';
});

function mount(model: BandsModel) {
  const c = document.createElement('div');
  document.body.append(c);
  dispose = render((() => <BandsDemo model={model} />) as never, c);
  flush();
  return c;
}

const band = (c: Element, id: string) => c.querySelector<HTMLElement>(`[data-band="${id}"]`)!;
const px = (el: HTMLElement, prop: 'left' | 'top' | 'width' | 'height') => Number.parseFloat(el.style[prop]);
const rows = () => [...document.querySelectorAll<HTMLElement>('[role^="menuitem"]')];
const row = (label: string) => rows().find((r) => r.textContent?.includes(label))!;
const click = (el: Element) => {
  el.dispatchEvent(new PointerEvent('pointerdown', { bubbles: true }));
  el.dispatchEvent(new MouseEvent('mousedown', { bubbles: true }));
  el.dispatchEvent(new PointerEvent('pointerup', { bubbles: true }));
  el.dispatchEvent(new MouseEvent('mouseup', { bubbles: true }));
  el.dispatchEvent(new MouseEvent('click', { bubbles: true, detail: 1 }));
  flush();
};
const rightClick = (el: Element) => {
  el.dispatchEvent(new PointerEvent('pointerdown', { bubbles: true, button: 2 }));
  el.dispatchEvent(new MouseEvent('contextmenu', { bubbles: true, cancelable: true, clientX: 40, clientY: 20 }));
  flush();
};

describe('edges', () => {
  it('lays the three bands at their edges, two at one edge in their order', () => {
    const model = new BandsModel(standInBands({ scale: { edge: 'top' } }));
    const c = mount(model);
    const track = band(c, 'track');
    const scale = band(c, 'scale');
    expect(px(track, 'top')).toBe(0);
    expect(px(scale, 'top')).toBe(px(track, 'height'));
    const bar = band(c, 'colourBar');
    expect(px(bar, 'left') + px(bar, 'width')).toBe(DefaultArea.width);
  });

  it('moves a band from its menu, a refused edge greyed with its reason', () => {
    const model = new BandsModel(standInBands());
    const c = mount(model);
    rightClick(band(c, 'track'));
    click(row('Move to'));
    const left = row('Left');
    expect(left.getAttribute('aria-disabled')).toBe('true');
    expect(left.getAttribute('aria-description')).toContain('reads across');
    click(row('Bottom'));
    expect(model.band('track').edge).toBe('bottom');
    const track = band(c, 'track');
    expect(px(track, 'top') + px(track, 'height')).toBe(DefaultArea.height - model.layout.value.bands.scale.size);
  });

  it('removes a band and puts it back from the side panel', () => {
    const model = new BandsModel(standInBands());
    const c = mount(model);
    click(c.querySelector('[data-band="scale"] [data-band-menu]')!);
    click(row('Remove'));
    expect(band(c, 'scale')).toBeNull();
    click(c.querySelector('[data-put-back="scale"]')!);
    expect(band(c, 'scale')).not.toBeNull();
  });
});

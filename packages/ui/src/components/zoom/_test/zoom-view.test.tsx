// @vitest-environment jsdom
/** @jsxImportSource @molstar/ui/dom */

/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

import { State } from '@molstar/core/reactive';
import { afterAll, afterEach, beforeEach, describe, expect, it, vi } from 'vitest';
import { frames, render } from '../../../dom/index.js';
import { axeViolations } from '../../../testing/axe.js';
import { lostReleases, pointer, stubPointerCapture } from '../../../testing/gestures.js';
import { type ZoomModel, type ZoomRect, zoomModel } from '../zoom-model.js';
import { ZoomView } from '../zoom-view.js';

// A zoomable drawing (zoom §1): the view box the view's; a drag on the ground pans past a 4 px slop, a press within it
// stays a click; `data-msui-grab` keeps its own drag; the wheel and a pinch zoom about the pointer; Fit at open, on
// bounds, on its control, on 0 and on a double-click on the ground; + and − when focused; the transform a state the
// drawing reads without a view box write per frame.

const Box = { left: 0, top: 0, width: 400, height: 300 };
const Bounds: ZoomRect = { x: 0, y: 0, width: 184, height: 134 };

// the capture stubbed on HTML elements (`stubPointerCapture`), lent to the `<svg>` for the file
const Capture = ['setPointerCapture', 'releasePointerCapture', 'hasPointerCapture'] as const;
afterAll(() => {
  for (const name of Capture) delete (SVGElement.prototype as Partial<SVGElement>)[name];
});
beforeEach(() => {
  stubPointerCapture();
  for (const name of Capture)
    (SVGElement.prototype as Partial<SVGElement>)[name] = HTMLElement.prototype[name] as never;
  vi.spyOn(Element.prototype, 'getBoundingClientRect').mockImplementation(
    () => ({ ...Box, right: Box.width, bottom: Box.height, x: 0, y: 0, toJSON: () => ({}) }) as DOMRect,
  );
});
afterEach(() => {
  document.body.innerHTML = '';
});

/** The view over a drawing of two nodes (one plain, one that keeps its own drag), measured (a microtask). */
async function mount(options: { bounds?: ZoomRect | State<ZoomRect>; model?: ZoomModel } = {}) {
  const model = options.model ?? zoomModel();
  const host = document.createElement('div');
  document.body.append(host);
  const clicks = vi.fn();
  const dispose = render(
    () => (
      <ZoomView bounds={options.bounds ?? Bounds} model={model}>
        <g>
          <circle class="node" cx="20" cy="20" r="8" onClick={clicks} />
          <circle class="grab" data-msui-grab="" cx="60" cy="20" r="8" />
        </g>
      </ZoomView>
    ),
    host,
  );
  await Promise.resolve();
  const root = host.querySelector<HTMLElement>('[role=group]')!;
  const svg = root.querySelector('svg')!;
  const button = (name: string) => root.querySelector<HTMLButtonElement>(`button[aria-label="${name}"]`)!;
  return {
    host,
    root,
    svg,
    model,
    clicks,
    dispose,
    button,
    node: svg.querySelector('.node')!,
    grab: svg.querySelector('.grab')!,
  };
}

/** The transform's numbers, copied. */
const at = (m: ZoomModel) => ({ ...m.transform.value });

describe('ZoomView', () => {
  it('a focusable group with a label, the drawing in an svg whose view box is fitted at open, three controls', async () => {
    const t = await mount();
    expect(t.root.tabIndex).toBe(0);
    expect(t.root.getAttribute('aria-label')).toBe('Drawing');
    expect(t.svg.namespaceURI).toBe('http://www.w3.org/2000/svg');
    expect(t.node.namespaceURI).toBe('http://www.w3.org/2000/svg');
    // 400 × 300 less 16 a side for 184 × 134: 2 px a unit, centred
    expect(t.model.scale.value).toBe(2);
    expect(t.svg.getAttribute('viewBox')).toBe('-8 -8 200 150');
    expect([...t.root.querySelectorAll('button')].map((b) => b.getAttribute('aria-label'))).toEqual([
      'Zoom out',
      'Zoom in',
      'Fit',
    ]);
    // ARIA's name for the plus key (`+` is its separator)
    expect(t.root.getAttribute('aria-keyshortcuts')).toBe('Plus - 0');
    expect(t.button('Zoom in').getAttribute('aria-keyshortcuts')).toBe('Plus');
    expect(await axeViolations(t.host)).toBe('');
  });

  it('a drag on the ground pans past the slop, the pointer held; its release is no click', async () => {
    const t = await mount();
    const before = at(t.model);
    t.node.dispatchEvent(pointer('pointerdown', { x: 100, y: 100 }));
    t.svg.dispatchEvent(pointer('pointermove', { x: 102, y: 101 }));
    expect(at(t.model)).toEqual(before);
    expect(t.svg.hasPointerCapture(1)).toBe(false);
    t.svg.dispatchEvent(pointer('pointermove', { x: 110, y: 100 }));
    expect(t.svg.hasPointerCapture(1)).toBe(true);
    t.svg.dispatchEvent(pointer('pointermove', { x: 130, y: 90 }));
    expect(at(t.model)).toEqual({ ...before, x: before.x + 30, y: before.y - 10 });
    expect(t.svg.getAttribute('viewBox')).toBe('-23 -3 200 150');
    t.svg.dispatchEvent(pointer('pointerup', { x: 130, y: 90 }));
    t.node.dispatchEvent(new MouseEvent('click', { bubbles: true, detail: 1 }));
    expect(t.clicks).not.toHaveBeenCalled();
    // the next click is the drawing's
    t.node.dispatchEvent(new MouseEvent('click', { bubbles: true, detail: 1 }));
    expect(t.clicks).toHaveBeenCalledTimes(1);
  });

  it('a press that moves under 4 px stays a click: no pan, the click reaches the node', async () => {
    const t = await mount();
    const before = at(t.model);
    t.node.dispatchEvent(pointer('pointerdown', { x: 100, y: 100 }));
    t.node.dispatchEvent(pointer('pointermove', { x: 102, y: 102 }));
    t.node.dispatchEvent(pointer('pointerup', { x: 102, y: 102 }));
    t.node.dispatchEvent(new MouseEvent('click', { bubbles: true }));
    expect(t.svg.hasPointerCapture(1)).toBe(false);
    expect(at(t.model)).toEqual(before);
    expect(t.clicks).toHaveBeenCalledTimes(1);
  });

  it('an element with data-msui-grab keeps its own drag', async () => {
    const t = await mount();
    const before = at(t.model);
    t.grab.dispatchEvent(pointer('pointerdown', { x: 100, y: 100 }));
    t.svg.dispatchEvent(pointer('pointermove', { x: 160, y: 140 }));
    t.svg.dispatchEvent(pointer('pointerup', { x: 160, y: 140 }));
    expect(at(t.model)).toEqual(before);
  });

  it('the wheel zooms about the pointer, its default prevented', async () => {
    const t = await mount();
    const p = { x: 300, y: 60 };
    const t0 = at(t.model);
    const underBefore = { x: (p.x - t0.x) / t0.k, y: (p.y - t0.y) / t0.k };
    const wheel = new WheelEvent('wheel', {
      deltaY: -100,
      clientX: p.x,
      clientY: p.y,
      bubbles: true,
      cancelable: true,
    });
    t.node.dispatchEvent(wheel);
    expect(wheel.defaultPrevented).toBe(true);
    const t1 = at(t.model);
    // at the range's limit the wheel is the page's: no default prevented, the scale stays
    t.model.zoomBy(100);
    const top = t.model.scale.value;
    const more = new WheelEvent('wheel', { deltaY: -100, clientX: p.x, clientY: p.y, bubbles: true, cancelable: true });
    t.node.dispatchEvent(more);
    expect(more.defaultPrevented).toBe(false);
    expect(t.model.scale.value).toBe(top);
    const back = new WheelEvent('wheel', { deltaY: 100, clientX: p.x, clientY: p.y, bubbles: true, cancelable: true });
    t.node.dispatchEvent(back);
    expect(back.defaultPrevented).toBe(true);
    expect(t1.k).toBeGreaterThan(t0.k);
    expect((p.x - t1.x) / t1.k).toBeCloseTo(underBefore.x, 9);
    expect((p.y - t1.y) / t1.k).toBeCloseTo(underBefore.y, 9);
  });

  it('two fingers pinch: the scale by their spread, about their middle', async () => {
    const t = await mount();
    const touch = (type: string, id: number, x: number, y: number) =>
      new PointerEvent(type, {
        bubbles: true,
        cancelable: true,
        clientX: x,
        clientY: y,
        pointerId: id,
        pointerType: 'touch',
        buttons: type === 'pointerup' ? 0 : 1,
      } as PointerEventInit);
    const k0 = t.model.scale.value;
    t.svg.dispatchEvent(touch('pointerdown', 1, 180, 150));
    t.svg.dispatchEvent(touch('pointerdown', 2, 220, 150));
    t.svg.dispatchEvent(touch('pointermove', 2, 260, 150));
    // the spread from 40 to 80: twice, about the middle
    expect(t.model.scale.value).toBeCloseTo(2 * k0, 9);
    // one finger lifted, one still down: it pans on from where it is, no jump
    t.svg.dispatchEvent(touch('pointerup', 2, 260, 150));
    const lifted = at(t.model);
    t.svg.dispatchEvent(touch('pointermove', 1, 190, 155));
    expect(at(t.model)).toEqual({ ...lifted, x: lifted.x + 10, y: lifted.y + 5 });
    t.svg.dispatchEvent(touch('pointerup', 1, 190, 155));
    // a finger left pans no more
    const after = at(t.model);
    t.svg.dispatchEvent(touch('pointermove', 1, 200, 150));
    expect(at(t.model)).toEqual(after);
  });

  it('keys + − 0 when focused; the focus stays on the view', async () => {
    const t = await mount();
    t.root.focus();
    const k0 = t.model.scale.value;
    const key = (k: string, init: KeyboardEventInit = {}) =>
      t.root.dispatchEvent(new KeyboardEvent('keydown', { key: k, bubbles: true, cancelable: true, ...init }));
    key('+');
    expect(t.model.scale.value).toBeCloseTo(1.5 * k0, 9);
    key('-');
    key('-');
    expect(t.model.scale.value).toBeCloseTo(k0 / 1.5, 9);
    key('+', { ctrlKey: true });
    expect(t.model.scale.value).toBeCloseTo(k0 / 1.5, 9);
    t.model.panBy(40, 40);
    key('0');
    expect(t.model.scale.value).toBe(k0);
    expect(t.svg.getAttribute('viewBox')).toBe('-8 -8 200 150');
    expect(document.activeElement).toBe(t.root);
  });

  it('the controls zoom out, zoom in and fit; a press on one leaves the focus where it was', async () => {
    const t = await mount();
    t.root.focus();
    for (const type of ['pointerdown', 'mousedown']) {
      const press = new MouseEvent(type, { bubbles: true, cancelable: true, detail: 1 });
      t.button('Zoom in').dispatchEvent(press);
      expect(press.defaultPrevented).toBe(true);
    }
    expect(document.activeElement).toBe(t.root);
    const k0 = t.model.scale.value;
    t.button('Zoom in').click();
    expect(t.model.scale.value).toBeCloseTo(1.5 * k0, 9);
    t.button('Zoom out').click();
    t.button('Zoom out').click();
    expect(t.model.scale.value).toBeCloseTo(k0 / 1.5, 9);
    t.button('Fit').click();
    expect(t.model.scale.value).toBe(k0);
  });

  it('a double-click on the ground fits; one the drawing took (its default prevented) or on a grab does not', async () => {
    const t = await mount();
    t.model.zoomBy(3);
    const zoomed = t.model.scale.value;
    t.grab.dispatchEvent(new MouseEvent('dblclick', { bubbles: true, cancelable: true }));
    expect(t.model.scale.value).toBe(zoomed);
    t.node.addEventListener('dblclick', (e) => e.preventDefault(), { once: true });
    t.node.dispatchEvent(new MouseEvent('dblclick', { bubbles: true, cancelable: true }));
    expect(t.model.scale.value).toBe(zoomed);
    t.svg.dispatchEvent(new MouseEvent('dblclick', { bubbles: true, cancelable: true }));
    expect(t.model.scale.value).toBe(2);
  });

  it('a leftover swallow (a pan whose release made no click) eats no later click: a grab’s, a keyboard’s', async () => {
    const t = await mount();
    const grabClicks = vi.fn();
    t.grab.addEventListener('click', grabClicks);
    const pan = () => {
      t.svg.dispatchEvent(pointer('pointerdown', { x: 100, y: 100 }));
      t.svg.dispatchEvent(pointer('pointermove', { x: 140, y: 100 }));
      t.svg.dispatchEvent(pointer('pointerup', { x: 140, y: 100 }));
    };
    pan();
    // no click came; a press on a grab, then its click
    t.grab.dispatchEvent(pointer('pointerdown', { x: 60, y: 20 }));
    t.grab.dispatchEvent(pointer('pointerup', { x: 60, y: 20 }));
    t.grab.dispatchEvent(new MouseEvent('click', { bubbles: true, detail: 1 }));
    expect(grabClicks).toHaveBeenCalledTimes(1);
    pan();
    // a keyboard's click (detail 0) on a node
    t.node.dispatchEvent(new MouseEvent('click', { bubbles: true, detail: 0 }));
    expect(t.clicks).toHaveBeenCalledTimes(1);
  });

  it('fits again when the bounds change', async () => {
    const bounds = new State<ZoomRect>(Bounds);
    const t = await mount({ bounds });
    t.model.zoomBy(2);
    bounds.set({ x: 100, y: 100, width: 92, height: 67 });
    expect(t.model.scale.value).toBe(4);
    expect(t.svg.getAttribute('viewBox')).toBe('96 96 100 75');
  });

  it('a person’s pan or zoom is never undone by new bounds: they fit again only after Fit', async () => {
    const bounds = new State<ZoomRect>(Bounds);
    const t = await mount({ bounds });
    t.root.focus();
    t.root.dispatchEvent(new KeyboardEvent('keydown', { key: '+', bubbles: true, cancelable: true }));
    const mine = at(t.model);
    bounds.set({ x: 100, y: 100, width: 92, height: 67 });
    expect(at(t.model)).toEqual(mine);
    t.button('Fit').click();
    expect(t.model.scale.value).toBe(4);
    bounds.set(Bounds);
    expect(t.model.scale.value).toBe(2);
    // a pan too
    t.svg.dispatchEvent(pointer('pointerdown', { x: 100, y: 100 }));
    t.svg.dispatchEvent(pointer('pointermove', { x: 140, y: 100 }));
    t.svg.dispatchEvent(pointer('pointerup', { x: 140, y: 100 }));
    const panned = at(t.model);
    bounds.set({ x: 100, y: 100, width: 92, height: 67 });
    expect(at(t.model)).toEqual(panned);
  });

  it('a drawing redrawn every frame reads the transform at each of its frames: no view box write per frame', async () => {
    const t = await mount();
    // every write of the view box, by either path (the attribute, or its numbers in `viewBox.baseVal`)
    const observer = new MutationObserver(() => {});
    observer.observe(t.svg, { attributes: true, attributeFilter: ['viewBox'] });
    let writes = 0;
    const count = () => (writes += observer.takeRecords().length);
    const read: number[] = [];
    let tick: ((time: number) => void) | undefined;
    const raf = vi.spyOn(window, 'requestAnimationFrame').mockImplementation((f) => {
      tick = f;
      return 1;
    });
    // a live drawing: each frame it reads the scale (its labels' size) and moves its nodes
    render(() => {
      const loop = frames(() => {
        read.push(t.model.transform.value.k);
        t.node.setAttribute('cx', String(20 + read.length));
        loop.request();
      });
      loop.request();
      return null;
    }, document.createElement('div'));
    for (let i = 0; i < 10; i++) tick?.(16 * i);
    expect(read).toHaveLength(10);
    expect(count()).toBe(0);
    // a pan between two frames: one write, and the next frame reads the new transform
    t.model.zoomBy(2);
    tick?.(160);
    expect(count()).toBeGreaterThan(0);
    expect(read.at(-1)).toBe(4);
    observer.disconnect();
    raf.mockRestore();
  });

  it('a press whose release is lost leaves no listener behind; the next press starts afresh', async () => {
    const t = await mount();
    let x0 = t.model.transform.value.x;
    const r = lostReleases({
      target: () => t.svg,
      from: { x: 100, y: 100 },
      to: { x: 140, y: 100 },
      reset: () => {
        x0 = t.model.transform.value.x;
      },
      worked: () => t.model.transform.value.x === x0 + 40,
    });
    expect(r).toEqual({ grown: 0, worked: true });
    // a pan whose release is lost, then a press: it starts afresh, a move within the slop pans nothing
    t.svg.dispatchEvent(pointer('pointerdown', { x: 100, y: 100 }));
    t.svg.dispatchEvent(pointer('pointermove', { x: 140, y: 100 }));
    const before = at(t.model);
    t.node.dispatchEvent(pointer('pointerdown', { x: 200, y: 100 }));
    t.node.dispatchEvent(pointer('pointermove', { x: 202, y: 100 }));
    expect(at(t.model)).toEqual(before);
    // a move with no button held after a pan: the release went missing, the pan ends there
    t.node.dispatchEvent(pointer('pointermove', { x: 240, y: 100 }));
    const panned = at(t.model);
    t.svg.dispatchEvent(pointer('pointermove', { x: 300, y: 100 }, 0));
    t.svg.dispatchEvent(pointer('pointermove', { x: 320, y: 100 }));
    expect(at(t.model)).toEqual(panned);
  });
});

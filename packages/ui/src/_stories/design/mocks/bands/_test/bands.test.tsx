/** @vitest-environment jsdom */
/** @jsxImportSource @molstar/ui/dom */

/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

import { afterEach, beforeEach, describe, expect, it } from 'vitest';
import { DomHost, flush, render } from '../../../../../dom/index.js';
import { BandsModel, DefaultArea, MaxShare, standInBands, TrackFit } from '../bands-model.js';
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
    click(c.querySelector('[data-put-back="scale"] button')!);
    expect(band(c, 'scale')).not.toBeNull();
  });
});

describe('over or push', () => {
  const box = (c: Element) => c.querySelector<HTMLElement>('[data-stage-box]')!;
  const free = (c: Element) => c.querySelector<HTMLElement>('[data-free]')!;

  it('over keeps the canvas size and insets the free rectangle, its backdrop fading and letting the pointer through', () => {
    const model = new BandsModel(standInBands());
    const c = mount(model);
    const { track, scale, colourBar } = model.layout.value.bands;
    expect(px(box(c), 'width')).toBe(DefaultArea.width);
    expect(px(box(c), 'height')).toBe(DefaultArea.height);
    expect(px(free(c), 'top')).toBe(track.size);
    expect(px(free(c), 'height')).toBe(DefaultArea.height - track.size - scale.size);
    expect(px(free(c), 'width')).toBe(DefaultArea.width - colourBar.size);
    const fade = band(c, 'track').querySelector<HTMLElement>('[data-fade]')!;
    expect(fade.style.height).toBe('8px');
    expect(fade.style.pointerEvents).toBe('none');
    // the stage's chrome keeps to the free rectangle
    const ink = box(c).querySelector<HTMLElement>('[data-msui-stage]')!.lastElementChild as HTMLElement;
    expect(ink.style.inset).toBe(`${track.size}px ${colourBar.size}px ${scale.size}px 0px`);
  });

  it('push makes a pane at the edge with its hairline, the canvas box shrinking', () => {
    const model = new BandsModel(standInBands());
    const c = mount(model);
    rightClick(band(c, 'track'));
    click(row('Pushing it'));
    expect(model.band('track').mode).toBe('push');
    const t = model.layout.value.bands.track.size;
    expect(px(box(c), 'top')).toBe(t);
    expect(px(box(c), 'height')).toBe(DefaultArea.height - t);
    expect(band(c, 'track').querySelector('[data-fade]')).toBeNull();
    expect(band(c, 'track').querySelector<HTMLElement>('[data-band-body]')!.style.boxShadow).toContain('inset');
    // the free rectangle starts where the box does
    expect(px(free(c), 'top')).toBe(t);
  });
});

describe('fit and size', () => {
  const height = (c: Element, id: string) => px(band(c, id), 'height');
  const pointer = (el: Element, type: string, x: number, y: number, buttons = 1) =>
    el.dispatchEvent(
      new PointerEvent(type, { bubbles: true, cancelable: true, clientX: x, clientY: y, buttons, pointerId: 1 }),
    );

  it('takes its content height, at most 0.4 of the main area, then scrolls inside', () => {
    const model = new BandsModel(standInBands());
    const c = mount(model);
    expect(height(c, 'track')).toBe(TrackFit(2));
    click(c.querySelector('[data-add-row] button')!);
    expect(height(c, 'track')).toBe(TrackFit(3));
    for (let i = 0; i < 12; i++) click(c.querySelector('[data-add-row] button')!);
    const max = Math.floor(MaxShare * DefaultArea.height);
    expect(height(c, 'track')).toBe(max);
    expect(model.scrolls('track')).toBe(true);
    expect(band(c, 'track').querySelector<HTMLElement>('[data-band-body]')!.style.overflow).toBe('auto');
  });

  it('a drag on its inner edge sets a kept size, a double-click fits again', () => {
    const model = new BandsModel(standInBands());
    const c = mount(model);
    const handle = band(c, 'track').querySelector('[data-resize]')!;
    pointer(handle, 'pointerdown', 100, 54);
    pointer(handle, 'pointermove', 100, 90);
    pointer(handle, 'pointerup', 100, 90, 0);
    flush();
    expect(model.band('track').kept).toBe(TrackFit(2) + 36);
    expect(height(c, 'track')).toBe(TrackFit(2) + 36);
    // kept: a row added does not change it
    click(c.querySelector('[data-add-row] button')!);
    expect(height(c, 'track')).toBe(TrackFit(2) + 36);
    handle.dispatchEvent(new MouseEvent('dblclick', { bubbles: true }));
    flush();
    expect(height(c, 'track')).toBe(TrackFit(3));
  });
});

describe('little chrome and fold', () => {
  const end = (c: Element, id: string) => band(c, id).querySelector<HTMLElement>('[data-band-end]')!;

  it('shows the title, menu and fold at its end on hover or focus, and the menu on a right-click', () => {
    const model = new BandsModel(standInBands());
    const c = mount(model);
    expect(band(c, 'track').querySelector('header, [role="heading"]')).toBeNull();
    expect(end(c, 'track').hasAttribute('data-shown')).toBe(false);
    band(c, 'track').dispatchEvent(new PointerEvent('pointerenter'));
    flush();
    expect(end(c, 'track').hasAttribute('data-shown')).toBe(true);
    band(c, 'track').dispatchEvent(new PointerEvent('pointerleave'));
    flush();
    expect(end(c, 'track').hasAttribute('data-shown')).toBe(false);
    end(c, 'track').querySelector<HTMLElement>('[data-band-menu]')!.focus();
    flush();
    expect(end(c, 'track').hasAttribute('data-shown')).toBe(true);
    rightClick(band(c, 'scale'));
    expect(rows().map((r) => r.textContent)).toContain('Fold');
  });

  it('folded, takes no room; its button joins one stack in the corner the app picks, over the bands', () => {
    const model = new BandsModel(standInBands());
    const c = mount(model);
    const before = model.layout.value.free;
    click(band(c, 'track').querySelector('[data-band-fold="fold"]')!);
    // the free rectangle gives the track's height back; the band itself is gone from the content
    expect(model.layout.value.free.y).toBe(before.y - TrackFit(2));
    expect(model.layout.value.free.height).toBe(before.height + TrackFit(2));
    expect(band(c, 'track').style.display).toBe('none');
    const stack = c.querySelector<HTMLElement>('[data-fold-stack]')!;
    const buttons = () => [...stack.querySelectorAll<HTMLElement>('[data-band-fold="unfold"]')];
    expect(buttons().map((b) => b.getAttribute('aria-label'))).toEqual(['Unfold Track']);
    expect(buttons()[0].querySelector('svg')).not.toBeNull();
    // the stack: 8 px in from the free rectangle's top right, over the bands (their fades included)
    const f = model.layout.value.free;
    expect(stack.style.top).toBe(`${f.y + 8}px`);
    expect(stack.style.right).toBe(`${DefaultArea.width - (f.x + f.width) + 8}px`);
    expect(Number(stack.style.zIndex)).toBeGreaterThan(0);
    // the colour bar folds into the same stack, after the track; its width given back
    const w = model.layout.value.free.width;
    rightClick(band(c, 'colourBar'));
    click(row('Fold'));
    expect(model.layout.value.free.width).toBeGreaterThan(w);
    expect(buttons().map((b) => b.getAttribute('aria-label'))).toEqual(['Unfold Track', 'Unfold Colour bar']);
    expect(stack.style.right).toBe('8px');
    // the app moves the stack to another corner
    model.foldCorner.set('bottom-left');
    flush();
    expect(stack.style.left).toBe(`${model.layout.value.free.x + 8}px`);
    expect(stack.style.bottom).not.toBe('');
    click(buttons()[0]);
    expect(px(band(c, 'track'), 'height')).toBe(TrackFit(2));
    expect(buttons().map((b) => b.getAttribute('aria-label'))).toEqual(['Unfold Colour bar']);
  });
});

describe('hover', () => {
  // frames run by hand (the label hides in the frame after it is emptied)
  const host = DomHost.requestAnimationFrame;
  let queue: ((t: number) => void)[] = [];
  const frame = () => {
    const run = queue;
    queue = [];
    for (const f of run) f(0);
  };
  beforeEach(() => {
    DomHost.requestAnimationFrame = (f) => {
      queue.push(f);
      return 0;
    };
  });
  afterEach(() => {
    DomHost.requestAnimationFrame = host;
    queue = [];
  });

  it("drives the stage's hover label from the Track's cells", async () => {
    const model = new BandsModel(standInBands());
    const c = mount(model);
    await Promise.resolve(); // the label's listeners attach once it is in the page
    const cell = band(c, 'track').querySelector<HTMLElement>('[data-cell="42"]')!;
    cell.dispatchEvent(new PointerEvent('pointerover', { bubbles: true, clientX: 200, clientY: 30 }));
    cell.dispatchEvent(new PointerEvent('pointerenter', { clientX: 200, clientY: 30 }));
    cell.dispatchEvent(new PointerEvent('pointermove', { bubbles: true, clientX: 200, clientY: 30 }));
    flush();
    const label = c.querySelector<HTMLElement>('[data-msui-stage] [data-placement]')!;
    expect(label.textContent).toContain('Cell 42');
    expect(label.hasAttribute('aria-hidden')).toBe(false);
    band(c, 'track').dispatchEvent(new PointerEvent('pointerleave', { clientX: 200, clientY: 300 }));
    flush();
    frame(); // the label stays a frame (a swap in place), then goes
    frame();
    expect(label.getAttribute('aria-hidden')).toBe('true');
  });
});

describe('by drag', () => {
  const pointer = (el: EventTarget, type: string, x: number, y: number) =>
    el.dispatchEvent(
      new PointerEvent(type, {
        bubbles: true,
        cancelable: true,
        clientX: x,
        clientY: y,
        buttons: 1,
        button: 0,
        pointerId: 1,
      }),
    );

  it("drags a side panel's tab over the content: the compass's guides, a drop on a band guide lays it there", () => {
    const model = new BandsModel(standInBands({ track: { where: 'off' } }));
    const c = mount(model);
    expect(band(c, 'track')).toBeNull();
    const tab = c.querySelector('[data-tab="track"]')!;
    pointer(tab, 'pointerdown', 20, 20);
    pointer(document, 'pointermove', 22, 21); // under the threshold: no drag yet
    flush();
    expect(c.querySelector('[data-compass]')).toBeNull();
    pointer(document, 'pointermove', 200, 120);
    flush();
    const guides = [...c.querySelectorAll<HTMLElement>('[data-guide]')].map((g) => g.dataset.guide);
    expect(guides).toEqual(expect.arrayContaining(['window', 'beside:top', 'band:top', 'band:left', 'band:bottom']));
    // a refused edge: greyed with its reason
    const left = c.querySelector<HTMLElement>('[data-guide="band:left"]')!;
    expect(left.hasAttribute('data-refused')).toBe(true);
    expect(left.getAttribute('aria-label')).toContain('reads across');
    const bottom = c.querySelector<HTMLElement>('[data-guide="band:bottom"]')!;
    pointer(bottom, 'pointermove', 280, 300);
    flush();
    expect(c.querySelector('[data-guide-label]')!.textContent).toBe('Band at the bottom');
    expect(c.querySelector('[data-preview]')).not.toBeNull();
    pointer(bottom, 'pointerup', 280, 300);
    flush();
    expect(c.querySelector('[data-compass]')).toBeNull();
    expect(model.band('track')).toMatchObject({ where: 'band', edge: 'bottom' });
    expect(band(c, 'track')).not.toBeNull();
  });

  it("drags a band's title to another edge; a refused guide drops nothing, Escape cancels", () => {
    const model = new BandsModel(standInBands());
    const c = mount(model);
    const title = band(c, 'colourBar').querySelector('[data-band-title]')!;
    pointer(title, 'pointerdown', 500, 300);
    pointer(document, 'pointermove', 300, 200);
    flush();
    const top = c.querySelector('[data-guide="band:top"]')!;
    pointer(top, 'pointermove', 300, 100);
    pointer(top, 'pointerup', 300, 100);
    flush();
    expect(model.band('colourBar').edge).toBe('right');
    pointer(title, 'pointerdown', 500, 300);
    pointer(document, 'pointermove', 300, 200);
    flush();
    pointer(c.querySelector('[data-guide="band:left"]')!, 'pointermove', 200, 200);
    document.dispatchEvent(new KeyboardEvent('keydown', { key: 'Escape', bubbles: true }));
    flush();
    expect(c.querySelector('[data-compass]')).toBeNull();
    expect(model.band('colourBar').edge).toBe('right');
    pointer(title, 'pointerdown', 500, 300);
    pointer(document, 'pointermove', 300, 200);
    flush();
    const left = c.querySelector('[data-guide="band:left"]')!;
    pointer(left, 'pointermove', 200, 200);
    pointer(left, 'pointerup', 200, 200);
    flush();
    expect(model.band('colourBar').edge).toBe('left');
  });
});

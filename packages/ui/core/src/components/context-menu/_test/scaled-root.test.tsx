/** @vitest-environment jsdom */
/** @jsxImportSource @molstar/ui/dom */

/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

import { afterEach, beforeEach, describe, expect, it, vi } from 'vitest';
import { flush, render } from '../../../dom/index.js';
import { Popover } from '../../popover/popover.js';
import { openMenu } from '../context-menu.js';

// Menus under a scaled root (styles §10): a root shown scaled by a transform (an app fitted to a frame) gets its menus
// and popovers on their anchors at its scale. jsdom has no boxes: the root's width as laid out and as drawn, and the
// levels' sizes, are fed by stubs.

const Scale = 0.5;

beforeEach(() => {
  // layout widths: the root 400, a menu level 180 (as laid out, before any scale)
  vi.spyOn(HTMLElement.prototype, 'offsetWidth', 'get').mockImplementation(function (this: HTMLElement) {
    if (this.classList.contains('scaled-root')) return 400;
    return this.getAttribute('role') === 'menu' ? 180 : this.hasAttribute('popover') ? 200 : 0;
  });
  vi.spyOn(HTMLElement.prototype, 'offsetHeight', 'get').mockImplementation(function (this: HTMLElement) {
    return this.getAttribute('role') === 'menu' ? 100 : this.hasAttribute('popover') ? 60 : 0;
  });
  vi.spyOn(HTMLElement.prototype, 'getBoundingClientRect').mockImplementation(function (this: HTMLElement) {
    // the root is drawn at its scale: half its layout width
    const box = (left: number, top: number, width: number, height: number) =>
      ({
        left,
        top,
        width,
        height,
        right: left + width,
        bottom: top + height,
        x: left,
        y: top,
        toJSON: () => ({}),
      }) as DOMRect;
    if (this.classList.contains('scaled-root')) return box(0, 0, 400 * Scale, 300 * Scale);
    if (this.id === 'anchor') return box(100, 60, 20, 12);
    if (this.getAttribute('role') === 'menu') return box(100, 60, 90, 50);
    if (this.id === 'row') return box(100, 70, 90, 12);
    return box(0, 0, 0, 0);
  });
});

afterEach(() => {
  document
    .querySelector('[role="menu"]')
    ?.dispatchEvent(new KeyboardEvent('keydown', { key: 'Escape', bubbles: true }));
  document.body.innerHTML = '';
  vi.restoreAllMocks();
});

/** A UI root inside a scaled frame, with the element a menu opens from. */
function scaled() {
  const frame = document.createElement('div');
  frame.style.transform = `scale(${Scale})`;
  const root = document.createElement('div');
  root.className = 'msui-root scaled-root';
  frame.append(root);
  document.body.append(frame);
  return root;
}

const translate = (el: HTMLElement) =>
  /translate\((-?\d+)px, (-?\d+)px\)/.exec(el.style.transform)!.slice(1).map(Number);

describe('a context menu under a scaled root', () => {
  it('is in its root, in the top layer, drawn at the root’s scale from its corner, on its anchor', () => {
    const root = scaled();
    openMenu({ x: 100, y: 60 }, [{ id: 'a', label: 'A', run: () => {} }], { root });
    const menu = document.querySelector<HTMLElement>('[role="menu"]')!;
    expect(menu.parentElement).toBe(root);
    expect(menu.style.transform).toBe('translate(100px, 60px) scale(0.5)');
    expect(menu.style.transformOrigin).toBe('0 0');
    // the most it may be, in its own px: the window less its edges' room, over the scale
    expect(menu.style.getPropertyValue('--msui-float-width')).toBe(`${(1024 - 8) / Scale}px`);
  });

  it('flips at the window’s edge by the drawn size: the menu’s right edge on the anchor', () => {
    const root = scaled();
    openMenu({ x: 1000, y: 60 }, [{ id: 'a', label: 'A', run: () => {} }], { root });
    const menu = document.querySelector<HTMLElement>('[role="menu"]')!;
    // drawn 90 wide: 1000 + 90 leaves the window, so its right edge is at 1000
    expect(translate(menu)).toEqual([910, 60]);
  });

  it('a flyout is placed beside its row at the same scale', () => {
    const root = scaled();
    const row = { id: 'sub', label: 'Sub', run: () => {}, items: [{ id: 'b', label: 'B', run: () => {} }] };
    openMenu({ x: 100, y: 60 }, [row], { root });
    const first = document.querySelector<HTMLElement>('[role="menu"]')!;
    const item = first.querySelector<HTMLElement>('[role="menuitem"]')!;
    item.id = 'row';
    item.focus();
    item.dispatchEvent(new KeyboardEvent('keydown', { key: 'ArrowRight', bubbles: true, cancelable: true }));
    const flyout = document.querySelectorAll<HTMLElement>('[role="menu"]')[1];
    // its parent's right edge 190 on the screen (+ 2); the row's top 70 (- 6)
    expect(translate(flyout)).toEqual([192, 64]);
    expect(flyout.style.transform).toContain('scale(0.5)');
  });

  it('a root scaled by the CSS scale property, or itself transformed, is met the same', () => {
    const frame = document.createElement('div');
    frame.style.setProperty('scale', '0.5');
    const inside = document.createElement('div');
    inside.className = 'msui-root scaled-root';
    frame.append(inside);
    const itself = document.createElement('div');
    itself.className = 'msui-root scaled-root';
    itself.setAttribute('style', `position: absolute; transform: scale(${Scale}); transform-origin: 10px 10px`);
    document.body.append(frame, itself);
    for (const root of [inside, itself]) {
      const close = openMenu({ x: 100, y: 60 }, [{ id: 'a', label: 'A', run: () => {} }], { root });
      const menu = root.querySelector<HTMLElement>('[role="menu"]')!;
      expect(menu.style.transform).toBe('translate(100px, 60px) scale(0.5)');
      close();
    }
  });
});

describe('a popover under a scaled root', () => {
  it('is drawn at the root’s scale from its corner, placed by its drawn size', async () => {
    const root = scaled();
    const anchor = document.createElement('button');
    anchor.id = 'anchor';
    root.append(anchor);
    const dispose = render(
      () => (
        <Popover anchor={anchor} onClose={() => {}} title="Settings" column={null}>
          x
        </Popover>
      ),
      root,
    );
    await new Promise((r) => setTimeout(r, 0));
    flush();
    const layer = root.querySelector<HTMLElement>('[popover]')!;
    // under the anchor (bottom 72 + 2), its end edge on the anchor's (120): drawn 100 wide, so its left at 120 - 100
    expect(layer.style.transform).toBe('translate(20px, 74px) scale(0.5)');
    expect(layer.style.transformOrigin).toBe('0 0');
    dispose();
  });
});

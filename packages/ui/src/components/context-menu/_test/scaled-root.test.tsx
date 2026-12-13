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
import { openContextMenu } from '../context-menu.js';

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
  vi.stubGlobal('innerWidth', 1024);
  vi.stubGlobal('innerHeight', 768);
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
  it('is in a wrapper in the body scaled as the root is, placed in that frame so it stays on its anchor', () => {
    const root = scaled();
    openContextMenu(root, { x: 100, y: 60 }, [{ id: 'a', label: 'A', run: () => {} }]);
    const menu = document.querySelector<HTMLElement>('[role="menu"]')!;
    const wrap = menu.parentElement!;
    expect(wrap.parentElement).toBe(document.body);
    expect(wrap.style.transform).toBe('scale(0.5)');
    expect(wrap.style.transformOrigin).toBe('0 0');
    expect(wrap.style.display).toBe('block');
    // the point (100, 60) of the screen is (200, 120) in the wrapper's frame
    expect(translate(menu)).toEqual([200, 120]);
  });

  it('flips at the window’s edge by the drawn size: the menu’s right edge on the anchor', () => {
    const root = scaled();
    openContextMenu(root, { x: 1000, y: 60 }, [{ id: 'a', label: 'A', run: () => {} }]);
    const menu = document.querySelector<HTMLElement>('[role="menu"]')!;
    // drawn 90 wide: 1000 + 90 leaves the window, so its right edge is at 1000: x = 2000 - 180 in the frame
    expect(translate(menu)).toEqual([1820, 120]);
  });

  it('a flyout is placed beside its row in the same frame', () => {
    const root = scaled();
    const row = { id: 'sub', label: 'Sub', run: () => {}, items: [{ id: 'b', label: 'B', run: () => {} }] };
    openContextMenu(root, { x: 100, y: 60 }, [row]);
    const first = document.querySelector<HTMLElement>('[role="menu"]')!;
    const item = first.querySelector<HTMLElement>('[role="menuitem"]')!;
    item.id = 'row';
    item.focus();
    item.dispatchEvent(new KeyboardEvent('keydown', { key: 'ArrowRight', bubbles: true, cancelable: true }));
    const flyout = document.querySelectorAll<HTMLElement>('[role="menu"]')[1];
    // its parent's right edge 190 on the screen is 380 in the frame (+ 2); the row's top 70 is 140 (- 6)
    expect(translate(flyout)).toEqual([382, 134]);
  });

  it('copies only the root’s custom properties to the wrapper, never its position, size or transform (a root that is itself scaled)', () => {
    const root = document.createElement('div');
    root.className = 'msui-root scaled-root';
    root.setAttribute(
      'style',
      `--msui-accent: red; position: absolute; width: 400px; transform: scale(${Scale}); transform-origin: 10px 10px`,
    );
    document.body.append(root);
    openContextMenu(root, { x: 100, y: 60 }, [{ id: 'a', label: 'A', run: () => {} }]);
    const wrap = document.querySelector<HTMLElement>('[role="menu"]')!.parentElement!;
    expect(wrap.style.getPropertyValue('--msui-accent')).toBe('red');
    expect(wrap.style.position).toBe('fixed');
    expect(wrap.style.width).toBe('0px');
    expect(wrap.style.transform).toBe('scale(0.5)');
    expect(wrap.style.transformOrigin).toBe('0 0');
  });

  it('a root scaled by the CSS scale property is met as a transformed one', () => {
    const frame = document.createElement('div');
    frame.style.setProperty('scale', '0.5');
    const root = document.createElement('div');
    root.className = 'msui-root scaled-root';
    frame.append(root);
    document.body.append(frame);
    openContextMenu(root, { x: 100, y: 60 }, [{ id: 'a', label: 'A', run: () => {} }]);
    const menu = document.querySelector<HTMLElement>('[role="menu"]')!;
    expect(root.contains(menu)).toBe(false);
    expect(menu.parentElement!.style.transform).toBe('scale(0.5)');
  });

  it('an unscaled wrapper too copies custom properties only', () => {
    const frame = document.createElement('div');
    frame.style.transform = 'translate(10px, 10px)';
    const root = document.createElement('div');
    root.className = 'msui-root';
    root.setAttribute('style', '--msui-accent: red; position: absolute; width: 400px');
    frame.append(root);
    document.body.append(frame);
    openContextMenu(root, { x: 100, y: 60 }, [{ id: 'a', label: 'A', run: () => {} }]);
    const wrap = document.querySelector<HTMLElement>('[role="menu"]')!.parentElement!;
    expect(wrap.style.getPropertyValue('--msui-accent')).toBe('red');
    expect(wrap.style.position).toBe('');
    expect(wrap.style.width).toBe('');
  });

  it('under no scale it keeps the wrapper transparent (display: contents), as an offset-only ancestor', () => {
    const frame = document.createElement('div');
    frame.style.transform = 'translate(10px, 10px)';
    const root = document.createElement('div');
    root.className = 'msui-root';
    frame.append(root);
    document.body.append(frame);
    openContextMenu(root, { x: 100, y: 60 }, [{ id: 'a', label: 'A', run: () => {} }]);
    const wrap = document.querySelector<HTMLElement>('[role="menu"]')!.parentElement!;
    expect(wrap.style.display).toBe('contents');
    expect(wrap.style.transform).toBe('');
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
    expect(layer.style.transform).toBe('scale(0.5)');
    expect(layer.style.transformOrigin).toBe('0 0');
    // under the anchor (bottom 72 + 2), its end edge on the anchor's (120): drawn 100 wide, so left = 120 - 100
    expect(layer.style.top).toBe('74px');
    expect(layer.style.left).toBe('20px');
    dispose();
  });
});

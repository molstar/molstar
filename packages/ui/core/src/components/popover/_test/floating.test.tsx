/** @vitest-environment jsdom */
/** @jsxImportSource @molstar/ui/dom */

/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

import { readFileSync } from 'node:fs';
import { resolve } from 'node:path';
import { afterAll, afterEach, beforeAll, describe, expect, it, vi } from 'vitest';
import { Select } from '../../select/select.js';
import { showPopovers } from '../../../testing/popovers.js';
import { createRoot, render } from '../../../dom/index.js';
import { float } from '../float.js';
import { Floating } from '../floating.js';

let removePopoverStyle: (() => void) | undefined;
afterAll(() => removePopoverStyle?.());

beforeAll(() => {
  removePopoverStyle = showPopovers();
});

const flush = () => new Promise((r) => setTimeout(r, 0));
/** Where a floating part was put: its transform's `translate`, px. */
const at = (el: HTMLElement) => {
  const [, x, y] = /translate\((-?[\d.]+)px, (-?[\d.]+)px\)/.exec(el.style.transform)!;
  return { x: Number(x), y: Number(y) };
};

afterEach(() => {
  document.body.innerHTML = '';
});

describe('Floating', () => {
  it('places itself again when its anchor or its column resizes (never wider than its column)', async () => {
    const observed: Element[] = [];
    let callback: (() => void) | undefined;
    vi.stubGlobal(
      'ResizeObserver',
      class {
        constructor(fn: () => void) {
          callback = fn;
        }
        observe(el: Element) {
          observed.push(el);
        }
        disconnect() {}
      },
    );
    const anchor = document.createElement('button');
    const column = document.createElement('div');
    document.body.append(column, anchor);
    let width = 200;
    column.getBoundingClientRect = () =>
      ({ top: 0, bottom: 100, left: 5, right: 5 + width, width, height: 100, x: 5, y: 0 }) as DOMRect;
    const container = document.createElement('div');
    document.body.append(container);
    render(
      () => (
        <Floating anchor={anchor} column={column}>
          <div />
        </Floating>
      ),
      container,
    );
    const floating = container.firstElementChild as HTMLElement;
    await flush();
    expect(new Set(observed)).toEqual(new Set([floating, anchor, column]));
    expect(floating.style.width).toBe('200px');
    width = 150;
    callback!();
    expect(floating.style.width).toBe('150px');
  });

  it('hides while its anchor is out of the window, and shows when it is back', async () => {
    const anchor = document.createElement('button');
    document.body.append(anchor);
    let top = 100;
    anchor.getBoundingClientRect = () =>
      ({ top, bottom: top + 20, left: 10, right: 110, width: 100, height: 20, x: 10, y: top }) as DOMRect;
    const container = document.createElement('div');
    document.body.append(container);
    render(
      () => (
        <Floating anchor={anchor}>
          <div />
        </Floating>
      ),
      container,
    );
    const floating = container.firstElementChild as HTMLElement;
    await flush();
    expect(floating.hasAttribute('data-float-away')).toBe(false);
    top = -50;
    window.dispatchEvent(new Event('scroll'));
    expect(floating.hasAttribute('data-float-away')).toBe(true);
    top = 100;
    window.dispatchEvent(new Event('scroll'));
    expect(floating.hasAttribute('data-float-away')).toBe(false);
    container.remove();
    anchor.remove();
  });

  it('ended while its anchor is out of sight, it is not left hidden: its element floats again', () => {
    const anchor = document.createElement('button');
    const el = document.createElement('div');
    document.body.append(anchor, el);
    let top = -50;
    anchor.getBoundingClientRect = () => new DOMRect(10, top, 100, 20);
    const start = () =>
      createRoot((end) => {
        float(el, { anchor, gone() {} });
        return end;
      });
    const shown = () => [el.hasAttribute('data-float-away'), el.style.clipPath];
    const end = start();
    expect(shown()).toEqual([true, 'inset(50%)']);
    end();
    expect(shown()).toEqual([false, '']);
    top = 100;
    const again = start();
    expect(shown()).toEqual([false, '']);
    again();
  });

  it('over: centers the current option on its anchor, measured once', async () => {
    const anchor = document.createElement('button');
    document.body.append(anchor);
    const rect = (top: number, height: number) =>
      ({ top, bottom: top + height, left: 10, right: 110, width: 100, height, x: 10, y: top }) as DOMRect;
    anchor.getBoundingClientRect = () => rect(100, 20);
    const container = document.createElement('div');
    document.body.append(container);
    render(
      () => (
        <Floating anchor={anchor} placement="over">
          <div role="option" aria-selected="false" />
          <div role="option" aria-selected="true" />
        </Floating>
      ),
      container,
    );
    const floating = container.firstElementChild as HTMLElement;
    floating.getBoundingClientRect = () => rect(0, 100);
    const [, current] = floating.querySelectorAll<HTMLElement>('[role=option]');
    const read = vi.fn(() => rect(52, 24));
    current.getBoundingClientRect = read;
    await flush();
    // The option's middle (52 + 12 into the list) on the anchor's (100 + 10): the list's top at 46.
    expect(at(floating)).toEqual({ x: 10, y: 46 });
    document.dispatchEvent(new Event('scroll'));
    expect(read).toHaveBeenCalledTimes(1);
    expect(at(floating).y).toBe(46);
  });

  it('below: a select’s list gets the room on its side, less than its height: it never covers its field', async () => {
    const container = document.createElement('div');
    document.body.append(container);
    const option = (i: number) => [`${i}`, `Option ${i}`] as const;
    render(
      () => <Select placement="below" options={Array.from({ length: 9 }, (_, i) => option(i))} value="4" />,
      container,
    );
    const select = container.firstElementChild as HTMLElement;
    let top = 130;
    select.getBoundingClientRect = () =>
      ({ top, bottom: top + 20, left: 10, right: 110, width: 100, height: 20, x: 10, y: top }) as DOMRect;
    // jsdom lays nothing out: a list of 240 px, or of the room the layer gives it (select.module.css)
    const given = (el: HTMLElement) => el.style.getPropertyValue('--msui-floating-room');
    const height = vi.spyOn(HTMLElement.prototype, 'offsetHeight', 'get').mockImplementation(function (
      this: HTMLElement,
    ) {
      return Math.min(240, Number.parseFloat(given(this)) || 240);
    });
    // less room above than below: the list stays under its field
    const innerHeight = vi.spyOn(window, 'innerHeight', 'get').mockReturnValue(300);
    select.querySelector('button')!.click();
    await flush();
    const floating = select.querySelector<HTMLElement>('[popover]')!;
    const box = () => [floating.dataset.side, given(floating), at(floating).y];
    // 150 under the field, less the gap and the window's room
    expect(box()).toEqual(['below', '144px', 152]);
    innerHeight.mockReturnValue(900);
    window.dispatchEvent(new Event('resize'));
    expect(box()).toEqual(['below', '', 152]);
    // more room above: over the field, its end a gap from it
    innerHeight.mockReturnValue(300);
    top = 200;
    window.dispatchEvent(new Event('resize'));
    expect(box()).toEqual(['above', '194px', 4]);
    height.mockRestore();
    innerHeight.mockRestore();
    const css = readFileSync(
      resolve(process.cwd(), 'packages/ui/core/src/components/select/select.module.css'),
      'utf8',
    );
    expect(css).toMatch(/\[data-floating\] > \.list \{\s*max-height: min\(240px, var\(--msui-floating-room\)\);/);
  });

  it('only an options list is given a room, its height read again: not a popover’s other content', async () => {
    const anchor = document.createElement('button');
    document.body.append(anchor);
    anchor.getBoundingClientRect = () =>
      ({ top: 130, bottom: 150, left: 10, right: 110, width: 100, height: 20, x: 10, y: 130 }) as DOMRect;
    const read = vi.spyOn(HTMLElement.prototype, 'offsetHeight', 'get').mockReturnValue(240);
    const innerHeight = vi.spyOn(window, 'innerHeight', 'get').mockReturnValue(300);
    const container = document.createElement('div');
    document.body.append(container);
    const dispose = render(
      () => (
        <Floating anchor={anchor}>
          <div role="dialog" />
        </Floating>
      ),
      container,
    );
    await flush();
    const floating = container.firstElementChild as HTMLElement;
    expect([floating.dataset.side, floating.style.getPropertyValue('--msui-floating-room')]).toEqual(['below', '']);
    expect(read).toHaveBeenCalledTimes(1);
    dispose();
    read.mockRestore();
    innerHeight.mockRestore();
  });

  it('places itself on page scrolls, not on scrolls of its own content, and writes its min width once', async () => {
    const anchor = document.createElement('button');
    document.body.append(anchor);
    const container = document.createElement('div');
    document.body.append(container);
    const dispose = render(
      () => (
        <Floating anchor={anchor}>
          <div class="list" />
        </Floating>
      ),
      container,
    );
    // its placements, by its own height read (once each): the anchor's place is also read once a frame, whenever one
    // falls (it follows a moved anchor)
    const floating = container.firstElementChild as HTMLElement;
    const placed = vi.fn(() => 0);
    Object.defineProperty(floating, 'offsetHeight', { get: placed });
    await flush();
    expect(placed).toHaveBeenCalledTimes(1);
    const minWidth = vi.spyOn(floating.style, 'minWidth', 'set');

    floating.querySelector('.list')!.dispatchEvent(new Event('scroll'));
    expect(placed).toHaveBeenCalledTimes(1);

    document.dispatchEvent(new Event('scroll'));
    expect(placed).toHaveBeenCalledTimes(2);
    expect(minWidth).not.toHaveBeenCalled();

    dispose();
    document.dispatchEvent(new Event('scroll'));
    expect(placed).toHaveBeenCalledTimes(2);
  });

  it('records the side it took, a flip included, for its entrance; its rise offsets are its own', async () => {
    const anchor = document.createElement('button');
    document.body.append(anchor);
    const rect = (top: number, height: number) =>
      ({ top, bottom: top + height, left: 10, right: 110, width: 100, height, x: 10, y: top }) as DOMRect;
    // Near the bottom of the window: a list asked below opens above.
    anchor.getBoundingClientRect = () => rect(window.innerHeight - 30, 20);
    const container = document.createElement('div');
    document.body.append(container);
    const dispose = render(
      () => (
        <Floating anchor={anchor}>
          <div class="list" />
        </Floating>
      ),
      container,
    );
    const floating = container.firstElementChild as HTMLElement;
    Object.defineProperty(floating, 'offsetHeight', { value: 200 });
    await flush();
    expect(floating.dataset.side).toBe('above');
    anchor.getBoundingClientRect = () => rect(40, 20);
    document.dispatchEvent(new Event('scroll'));
    expect(floating.dataset.side).toBe('below');
    dispose();
    // Custom properties inherit: the floating layer sets both offsets itself before its side's, so a layer inside
    // another (a select in a popover) never rises by its parent's.
    // The source (the generated module keeps its text in the registry); tests run from the repository's root.
    const css = readFileSync(
      resolve(process.cwd(), 'packages/ui/core/src/components/popover/floating.module.css'),
      'utf8',
    );
    const base = /\n\.floating \{[^}]*?--msui-rise-x: 0px;\s*--msui-rise-y: 0px;/;
    expect(css).toMatch(base);
  });
});

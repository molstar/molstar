/** @vitest-environment jsdom */
/** @jsxImportSource @molstar/ui/dom */

/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

import { afterEach, describe, expect, it, vi } from 'vitest';
import { createRoot, flush, render } from '../../../dom/index.js';
import { state } from '../../../state.js';
import { RowMore } from '../row-more.js';
import { installMenuPress } from '../../context-menu/context-menu.js';
import { HoldMs, installMenuRoutes } from '../../context-menu/menu-routes.js';
import { ContextMenus } from '../../context-menu/routes.js';
import { openMenu } from '../../context-menu/context-menu.js';
import { Tree } from '../../tree/tree.js';

interface Thing {
  readonly kind: string;
  readonly id: string;
}

let dispose: (() => void) | undefined;
afterEach(() => {
  document
    .querySelector('[role="menu"]')
    ?.dispatchEvent(new KeyboardEvent('keydown', { key: 'Escape', bubbles: true }));
  dispose?.();
  dispose = undefined;
  vi.useRealTimers();
  document.body.innerHTML = '';
});

const menus = () => [...document.querySelectorAll<HTMLElement>('[role="menu"]')];
const labels = () =>
  [...(menus()[0]?.querySelectorAll('[role^="menuitem"]:not([data-step])') ?? [])].map((r) => r.textContent);

describe('RowMore', () => {
  function setup() {
    const root = document.createElement('div');
    root.className = 'msui-root';
    document.body.append(root);
    const model = new ContextMenus<Thing>({ kindOf: (t) => t.kind });
    model.route('file', {
      rows: (t) => [{ id: 'open', label: `Open ${t.id}`, run() {} }],
      title: (t) => t.id,
    });
    const target: Thing = { kind: 'file', id: 'a.txt' };
    createRoot((d) => {
      dispose = d;
      installMenuPress(root);
      render(
        () => (
          <div data-row="" data-id="a.txt">
            a.txt <RowMore label="More for a.txt" menu={{ menus: model, target }} />
          </div>
        ),
        root,
      );
      installMenuRoutes(root, model, (from) =>
        (from as Element | null)?.closest?.('[data-row]') ? { target, anchor: root } : undefined,
      );
    });
    const button = root.querySelector<HTMLElement>('[data-row-more] button')!;
    button.getBoundingClientRect = () =>
      ({ left: 100, top: 10, right: 124, bottom: 34, width: 24, height: 24 }) as DOMRect;
    return { root, button };
  }

  it('opens the target’s route menu under itself: the menu a right-click on the row opens', () => {
    const { root, button } = setup();
    root
      .querySelector('[data-row]')!
      .dispatchEvent(new MouseEvent('contextmenu', { bubbles: true, cancelable: true, clientX: 5, clientY: 5 }));
    const byRightClick = labels();
    expect(byRightClick).toEqual(['Open a.txt']);
    menus()[0].dispatchEvent(new KeyboardEvent('keydown', { key: 'Escape', bubbles: true }));
    // a key's click: under the button, its first row ringed
    button.click();
    expect(labels()).toEqual(byRightClick);
    expect(menus()[0].querySelector('[role="presentation"]')?.textContent).toBe('a.txt');
    expect(menus()[0].style.transform).toBe('translate(100px, 38px)');
    expect(button.getAttribute('aria-expanded')).toBe('true');
    expect(document.activeElement?.textContent).toBe('Open a.txt');
    menus()[0].dispatchEvent(new KeyboardEvent('keydown', { key: 'Escape', bubbles: true }));
    expect(button.hasAttribute('aria-expanded')).toBe(false);
    // a press opens it at once (menus open on the press): no row ringed
    button.dispatchEvent(new PointerEvent('pointerdown', { bubbles: true, cancelable: true, button: 0 }));
    expect(labels()).toEqual(byRightClick);
    expect(document.activeElement).toBe(menus()[0]);
  });
});

describe('RowMore in a row made again', () => {
  it('keeps its menu, by the new row’s button: a tree makes a row again as its node changes', async () => {
    const root = document.createElement('div');
    root.className = 'msui-root';
    document.body.append(root);
    const items = state<readonly { key: string; n: number }[]>([{ key: 'a', n: 0 }]);
    createRoot((d) => {
      dispose = d;
      render(
        () => (
          <Tree
            rows={items}
            rowKey={(r) => r.key}
            level={() => 0}
            render={() => ({
              label: 'A',
              trailing: (
                <RowMore label="More" open={(_, at) => openMenu(at, [{ id: 'x', label: 'Remove', run() {} }])} />
              ),
            })}
            aria-label="Rows"
          />
        ),
        root,
      );
    });
    const button = () => root.querySelector<HTMLElement>('[data-row-more] button')!;
    const first = button();
    first.click();
    expect(menus()).toHaveLength(1);
    items.set([{ key: 'a', n: 1 }]);
    flush();
    await Promise.resolve();
    expect(button()).not.toBe(first);
    expect(menus()).toHaveLength(1);
    expect(button().getAttribute('aria-expanded')).toBe('true');
  });
});

describe('RowMore with a hold on a mouse', () => {
  it('a still press on ⋯ keeps its menu under the button: the row’s hold is not armed', () => {
    vi.useFakeTimers();
    const root = document.createElement('div');
    root.className = 'msui-root';
    document.body.append(root);
    const model = new ContextMenus<Thing>({ kindOf: (t) => t.kind });
    model.route('file', { rows: (t) => [{ id: 'open', label: `Open ${t.id}`, run() {} }] });
    const target: Thing = { kind: 'file', id: 'a.txt' };
    createRoot((d) => {
      dispose = d;
      installMenuPress(root);
      render(
        () => (
          <div data-row="">
            a.txt <RowMore label="More for a.txt" menu={{ menus: model, target }} />
          </div>
        ),
        root,
      );
      installMenuRoutes(
        root,
        model,
        (from) => ((from as Element | null)?.closest?.('[data-row]') ? { target, anchor: root } : undefined),
        { hold: true },
      );
    });
    const button = root.querySelector<HTMLElement>('[data-row-more] button')!;
    button.getBoundingClientRect = () =>
      ({ left: 100, top: 10, right: 124, bottom: 34, width: 24, height: 24 }) as DOMRect;
    button.dispatchEvent(
      new PointerEvent('pointerdown', {
        bubbles: true,
        cancelable: true,
        button: 0,
        pointerType: 'mouse',
        clientX: 110,
        clientY: 20,
      }),
    );
    const menu = menus()[0];
    expect(menu.style.transform).toBe('translate(100px, 38px)');
    vi.advanceTimersByTime(HoldMs);
    expect(menus()).toHaveLength(1);
    expect(menus()[0]).toBe(menu);
  });
});

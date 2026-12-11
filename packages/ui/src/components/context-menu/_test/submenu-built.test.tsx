/** @vitest-environment jsdom */
/** @jsxImportSource @molstar/ui/dom */

/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

import { afterEach, describe, expect, it, vi } from 'vitest';
import { type ContextMenuItem, openContextMenu } from '../context-menu.js';

// A submenu built when it opens (context-menu §2): `ContextMenuItem.items` as a function, called once each time the
// submenu opens, never to draw its row.

afterEach(() => {
  document
    .querySelector('[role="menu"]')
    ?.dispatchEvent(new KeyboardEvent('keydown', { key: 'Escape', bubbles: true }));
  document.body.innerHTML = '';
});

const key = (el: Element, k: string) =>
  el.dispatchEvent(new KeyboardEvent('keydown', { key: k, bubbles: true, cancelable: true }));

function setup(rows: () => readonly ContextMenuItem[]) {
  const root = document.createElement('div');
  document.body.append(root);
  const build = vi.fn(rows);
  openContextMenu(root, { x: 10, y: 20 }, [
    { id: 'hide', label: 'Hide', run: vi.fn() },
    { id: 'recent', label: 'Open recent', run: vi.fn(), items: build },
  ]);
  const menus = () => [...root.querySelectorAll<HTMLElement>('[role="menu"]')];
  const row = root.querySelector<HTMLElement>('[aria-haspopup="menu"]')!;
  return { build, menus, row };
}

describe('a submenu built when it opens', () => {
  it('its row draws its arrow without calling it; each open calls it once; the keys move the focus in and back', () => {
    const pick = vi.fn();
    const { build, menus, row } = setup(() => [
      { id: 'a', label: 'alpha', run: pick },
      { id: 'b', label: 'beta', run: vi.fn() },
    ]);
    expect(row.textContent).toBe('Open recent');
    expect(row.getAttribute('aria-expanded')).toBe('false');
    expect(row.querySelector('[data-submenu-arrow]')).not.toBeNull();
    expect(build).not.toHaveBeenCalled();
    row.focus();
    key(row, 'ArrowRight');
    expect(build).toHaveBeenCalledTimes(1);
    expect(menus()).toHaveLength(2);
    expect(menus()[1].contains(document.activeElement)).toBe(true);
    expect(document.activeElement?.textContent).toBe('alpha');
    // a press on its open row builds nothing again
    row.dispatchEvent(new MouseEvent('click', { bubbles: true, detail: 1 }));
    expect(build).toHaveBeenCalledTimes(1);
    key(document.activeElement!, 'ArrowLeft');
    expect(menus()).toHaveLength(1);
    expect(document.activeElement).toBe(row);
    key(row, 'ArrowRight');
    expect(build).toHaveBeenCalledTimes(2);
    (menus()[1].querySelector('[role="menuitem"]') as HTMLElement).click();
    expect(pick).toHaveBeenCalledTimes(1);
    expect(menus()).toHaveLength(0);
  });

  it('a press opens it with the focus in only on a chosen row of what it built', () => {
    const { build, menus, row } = setup(() =>
      ['one', 'two'].map((id) => ({ id, label: id, checked: id === 'two', run: vi.fn() })),
    );
    row.focus();
    row.dispatchEvent(new MouseEvent('click', { bubbles: true, detail: 1 }));
    expect(build).toHaveBeenCalledTimes(1);
    expect(menus()).toHaveLength(2);
    expect(document.activeElement?.textContent).toBe('two');
  });
});

/** @vitest-environment jsdom */
/** @jsxImportSource @molstar/ui/dom */

/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

import path from 'node:path';
import { Button } from '../../button/button.js';
import { styleText } from '../../../styles/registry.js';
import { State } from '@molstar/core/reactive';
import { afterEach, describe, expect, it, vi } from 'vitest';
import { createRoot, flush } from '../../../dom/index.js';
import { hover } from '../../../testing/gestures.js';
import { jsdomSheetText } from '../../../testing/sheet.js';
import { AimStopMs, aimsAt, type MenuItem, installMenuPress, menuPressActive, openMenu } from '../context-menu.js';
import type { OwnAction } from '../../action/action.js';
import type { MenuPlace } from '../menu-level.js';

afterEach(() => {
  // A menu left open is closed first (one Escape: a layer whose element is gone releases itself, so none is left to
  // claim the next file's keys).
  document
    .querySelector('[role="menu"]')
    ?.dispatchEvent(new KeyboardEvent('keydown', { key: 'Escape', bubbles: true }));
  document.body.innerHTML = '';
});

/** What holds a level's rows: its scroll area's content. */
const rowsOf = (menu: Element) => menu.querySelector('[role^="menuitem"]')!.parentElement!;

describe('openMenu', () => {
  it('has a greatest width, past which a value wraps, never a key (measured in `menu-aim.browser.ts`)', () => {
    const css = jsdomSheetText(path.resolve(import.meta.dirname, '../_generated/context-menu.module.css.ts'));
    expect(css).toMatch(/\.[\w-]*menu[\w-]*\s*\{[^}]*max-width:\s*min\(320px/);
    const rule = (name: string) =>
      [...css.matchAll(/([^{}]+)\{([^}]*)\}/g)].filter((m) => m[1].includes(name)).map((m) => m[0]);
    expect(
      rule('hint')
        .filter((r) => r.includes('nowrap'))
        .every((r) => r.includes('kbd')),
    ).toBe(true);
    expect(
      rule('label')
        .filter((r) => r.includes('nowrap'))
        .every((r) => r.includes('data-narrow')),
    ).toBe(true);
  });

  const setup = () => {
    const root = document.createElement('div');
    document.body.append(root);
    const run = vi.fn();
    const closed = vi.fn();
    const close = openMenu({ x: 10, y: 20 }, [{ id: 'a', label: 'Color by confidence', run }], {
      root,
      onClose: closed,
    });
    return { root, run, closed, close };
  };
  const menu = (root: HTMLElement) => root.querySelector('[role="menu"]');

  it('opens with its items, focuses the first, runs one and closes on the choice', () => {
    const { root, run, closed } = setup();
    expect(menu(root)?.textContent).toContain('Color by confidence');
    expect(document.activeElement).toBe(root.querySelector('[role="menuitem"]'));
    (root.querySelector('[role="menuitem"]') as HTMLElement).click();
    expect(run).toHaveBeenCalledTimes(1);
    expect(menu(root)).toBeNull();
    expect(closed).toHaveBeenCalledTimes(1);
  });

  it('keeps an icon slot for every item when one has an icon, and none when none has', () => {
    const root = document.createElement('div');
    document.body.append(root);
    openMenu(
      { x: 0, y: 0 },
      [
        { id: 'a', label: 'With', icon: 'eye', run: () => {} },
        { id: 'b', label: 'Without', run: () => {} },
      ],
      { root },
    );
    const rows = root.querySelectorAll('[role="menuitem"]');
    expect(rows[0].querySelector('svg')).not.toBeNull();
    expect(rows[1].querySelector('svg')).toBeNull();
    expect(rows[0].children).toHaveLength(3);
    expect(rows[1].children).toHaveLength(3);
    const plain = document.createElement('div');
    document.body.append(plain);
    openMenu({ x: 0, y: 0 }, [{ id: 'a', label: 'Plain', run: () => {} }], { root: plain });
    expect(plain.querySelector('[role="menuitem"]')!.children).toHaveLength(2);
  });

  it('a title row: muted, no item, the arrows skip it, the menu labelled by it; a picture in the icon slot', () => {
    const root = document.createElement('div');
    document.body.append(root);
    openMenu(
      { x: 0, y: 0 },
      [
        { id: 'a', label: 'Red', picture: { color: 'rgb(225, 87, 89)' }, run: () => {} },
        { id: 'b', label: 'Own', picture: () => <i data-own="" />, run: () => {} },
        { id: 'c', label: 'Plain', run: () => {} },
      ],
      { root, title: 'Item 12 | A' },
    );
    const m = root.querySelector('[role="menu"]')!;
    expect(m.getAttribute('aria-label')).toBe('Item 12 | A');
    expect(rowsOf(m).firstElementChild?.textContent).toBe('Item 12 | A');
    expect(rowsOf(m).firstElementChild?.getAttribute('role')).toBe('presentation');
    const rows = root.querySelectorAll<HTMLElement>('[role="menuitem"]');
    expect(rows).toHaveLength(3);
    // the first item has the focus, not the title
    expect(document.activeElement).toBe(rows[0]);
    expect((rows[0].querySelector('span > span') as HTMLElement).style.background).toBe('rgb(225, 87, 89)');
    expect(rows[1].querySelector('[data-own]')).not.toBeNull();
    // the slot is kept for the row with neither
    expect(rows[2].children).toHaveLength(3);
  });

  it('greys a disabled item with its reason under its words (its description, no tip), opens past it, reaches it by the arrows, and does not run it', () => {
    const root = document.createElement('div');
    document.body.append(root);
    const run = vi.fn();
    openMenu(
      { x: 0, y: 0 },
      [
        { id: 'a', label: 'Off', reason: 'Nothing selected', run },
        { id: 'b', label: 'On', run: () => {} },
      ],
      { root },
    );
    const [off, on] = root.querySelectorAll<HTMLElement>('[role="menuitem"]');
    expect(off.getAttribute('aria-disabled')).toBe('true');
    expect(off.dataset.tip).toBeUndefined();
    // drawn from the description, wrapping, with no words in its name
    expect(off.textContent).toBe('Off');
    const sheet = jsdomSheetText(path.resolve(import.meta.dirname, '../_generated/context-menu.module.css.ts'));
    const drawn = sheet.slice(sheet.indexOf('[aria-description]:after')).split('}')[0];
    expect(drawn).toContain('content: attr(aria-description) / ""');
    expect(drawn).toContain('max-width: 240px');
    expect(off.getAttribute('aria-description')).toBe('Nothing selected');
    expect(on.hasAttribute('aria-description')).toBe(false);
    expect(document.activeElement).toBe(on);
    // APG menus: a disabled item takes the focus (its reason is read), it is not activated.
    on.dispatchEvent(new KeyboardEvent('keydown', { key: 'ArrowUp', bubbles: true, cancelable: true }));
    expect(document.activeElement).toBe(off);
    off.click();
    expect(run).not.toHaveBeenCalled();
    expect(menu(root)).not.toBeNull();
  });

  it('a row that removes says so by its ink, not while it is greyed (context-menu §1)', () => {
    const root = document.createElement('div');
    document.body.append(root);
    openMenu(
      { x: 0, y: 0 },
      [
        { id: 'a', label: 'Open', run: () => {} },
        { id: 'b', label: 'Remove', danger: true, run: () => {} },
      ],
      { root },
    );
    const rows = [...root.querySelectorAll<HTMLElement>('[role="menuitem"]')];
    expect(rows.map((r) => r.hasAttribute('data-danger'))).toEqual([false, true]);
    const sheet = jsdomSheetText(path.resolve(import.meta.dirname, '../_generated/context-menu.module.css.ts'));
    // the greyed ink comes after it, at its weight
    const at = ['[data-danger]', '[aria-disabled="true"]{'].map((s) => sheet.replace(/\s+\{/g, '{').lastIndexOf(s));
    expect(at[0]).toBeGreaterThan(0);
    expect(at[1]).toBeGreaterThan(at[0]);
  });

  it('closes on Escape and on a press elsewhere, and not on a press inside', () => {
    const a = setup();
    document.dispatchEvent(new KeyboardEvent('keydown', { key: 'Escape', bubbles: true }));
    expect(menu(a.root)).toBeNull();
    const b = setup();
    menu(b.root)?.dispatchEvent(new PointerEvent('pointerdown', { bubbles: true }));
    expect(menu(b.root)).not.toBeNull();
    document.body.dispatchEvent(new PointerEvent('pointerdown', { bubbles: true }));
    expect(menu(b.root)).toBeNull();
  });

  it("does not take Escape pressed in another UI root's shadow root, and does not stop it", () => {
    const hostA = document.createElement('div');
    const hostB = document.createElement('div');
    document.body.append(hostA, hostB);
    const rootA = document.createElement('div');
    hostA.attachShadow({ mode: 'open' }).append(rootA);
    const inputB = document.createElement('input');
    hostB.attachShadow({ mode: 'open' }).append(inputB);
    openMenu({ x: 0, y: 0 }, [{ id: 'a', label: 'A', run: () => {} }], { root: rootA });
    const seen = vi.fn();
    document.addEventListener('keydown', seen);
    inputB.dispatchEvent(new KeyboardEvent('keydown', { key: 'Escape', bubbles: true, composed: true }));
    expect(menu(rootA)).not.toBeNull();
    expect(seen).toHaveBeenCalledTimes(1);
    // inside A it closes
    rootA
      .querySelector('button')
      ?.dispatchEvent(new KeyboardEvent('keydown', { key: 'Escape', bubbles: true, composed: true }));
    expect(menu(rootA)).toBeNull();
    document.removeEventListener('keydown', seen);
  });

  it('its rows are no Tab stops; Tab closes it, the focus back where it was', () => {
    const before = document.createElement('button');
    document.body.append(before);
    before.focus();
    const { root, closed } = setup();
    const row = root.querySelector<HTMLElement>('[role="menuitem"]')!;
    expect(row.tabIndex).toBe(-1);
    expect(document.activeElement).toBe(row);
    row.dispatchEvent(new KeyboardEvent('keydown', { key: 'Tab', bubbles: true, cancelable: true }));
    expect(menu(root)).toBeNull();
    expect(closed).toHaveBeenCalledTimes(1);
    expect(document.activeElement).toBe(before);
  });

  it('closes by its own return, once, and takes its listeners with it', () => {
    const { closed, close } = setup();
    close();
    close();
    expect(closed).toHaveBeenCalledTimes(1);
    document.dispatchEvent(new KeyboardEvent('keydown', { key: 'Escape' }));
    expect(closed).toHaveBeenCalledTimes(1);
  });
});

describe('openMenu', () => {
  /** A button at a place of the viewport (jsdom has no layout: its rect is given). */
  const button = (rect: { left: number; top: number; width: number; height: number }) => {
    const el = document.createElement('button');
    document.body.append(el);
    el.getBoundingClientRect = () =>
      ({
        ...rect,
        right: rect.left + rect.width,
        bottom: rect.top + rect.height,
        x: rect.left,
        y: rect.top,
      }) as DOMRect;
    return el;
  };
  const choice = (chosen: string) =>
    ['light', 'dark', 'auto'].map((id) => ({ id, label: id, choice: true, on: id === chosen, run: vi.fn() }));

  it('a choice: radio rows, the chosen one checked and focused', () => {
    const root = document.createElement('div');
    document.body.append(root);
    const close = openMenu({ beside: button({ left: 900, top: 100, width: 32, height: 32 }) }, choice('dark'), {
      root,
    });
    const rows = [...root.querySelectorAll('[role="menuitemradio"]')];
    expect(rows.map((r) => r.getAttribute('aria-checked'))).toEqual(['false', 'true', 'false']);
    expect(document.activeElement).toBe(rows[1]);
    // The check's slot is kept on every row: the labels hold their column.
    expect(rows.every((r) => r.lastElementChild?.tagName === 'SPAN')).toBe(true);
    // Closed: an open menu's listeners outlive the DOM (the files share a worker).
    close();
  });

  it('an on-off row: a checkbox row with its state and check; the first row focused, not the checked one', () => {
    const root = document.createElement('div');
    document.body.append(root);
    const run = vi.fn();
    const close = openMenu(
      { beside: button({ left: 900, top: 100, width: 32, height: 32 }) },
      [
        { id: 'select', label: 'Select', run: vi.fn() },
        { id: 'legend', label: 'Show legend', on: true, run },
      ],
      { root },
    );
    const box = root.querySelector<HTMLElement>('[role="menuitemcheckbox"]')!;
    expect(box.getAttribute('aria-checked')).toBe('true');
    expect(box.querySelector('svg, [data-icon]')).not.toBeNull();
    expect(root.querySelector('[role="menuitemradio"]')).toBeNull();
    expect(document.activeElement?.textContent).toContain('Select');
    // the check's slot is the toggle's own: the other row keeps no empty column
    const plain = root.querySelector<HTMLElement>('[role="menuitem"]')!;
    expect(plain.lastElementChild?.className ?? '').not.toContain('check');
    expect(box.lastElementChild?.className).toContain('check');
    box.click();
    expect(run).toHaveBeenCalledOnce();
    close();
  });

  it('opens to the left of the button, its top at the button’s; low on the window, its bottom at the button’s', () => {
    const root = document.createElement('div');
    document.body.append(root);
    const place = (top: number) => {
      root.innerHTML = '';
      const close = openMenu({ beside: button({ left: 900, top, width: 32, height: 32 }) }, choice('light'), { root });
      const transform = root.querySelector<HTMLElement>('[role="menu"]')!.style.transform;
      close();
      return transform;
    };
    // jsdom's own getters, put back after (the files share a worker's modules and globals).
    const width = Object.getOwnPropertyDescriptor(HTMLElement.prototype, 'offsetWidth');
    const height = Object.getOwnPropertyDescriptor(HTMLElement.prototype, 'offsetHeight');
    Object.defineProperty(HTMLElement.prototype, 'offsetWidth', { configurable: true, get: () => 160 });
    Object.defineProperty(HTMLElement.prototype, 'offsetHeight', { configurable: true, get: () => 100 });
    try {
      // window.innerHeight is 768 in jsdom: the right edge 4 px left of the button.
      expect(place(100)).toBe('translate(736px, 100px)');
      expect(place(700)).toBe(`translate(736px, ${700 + 32 - 100}px)`);
    } finally {
      if (width) Object.defineProperty(HTMLElement.prototype, 'offsetWidth', width);
      if (height) Object.defineProperty(HTMLElement.prototype, 'offsetHeight', height);
    }
  });

  it('over a button (a bar at the stage’s bottom): its bottom a unit above it; high on the window, below it', () => {
    const root = document.createElement('div');
    document.body.append(root);
    const place = (top: number) => {
      root.innerHTML = '';
      const close = openMenu({ above: button({ left: 300, top, width: 24, height: 24 }) }, choice('light'), { root });
      const transform = root.querySelector<HTMLElement>('[role="menu"]')!.style.transform;
      close();
      return transform;
    };
    const width = Object.getOwnPropertyDescriptor(HTMLElement.prototype, 'offsetWidth');
    const height = Object.getOwnPropertyDescriptor(HTMLElement.prototype, 'offsetHeight');
    Object.defineProperty(HTMLElement.prototype, 'offsetWidth', { configurable: true, get: () => 160 });
    Object.defineProperty(HTMLElement.prototype, 'offsetHeight', { configurable: true, get: () => 100 });
    try {
      // its start edge on the button's; room above: its bottom 4 px over the button's top
      expect(place(600)).toBe(`translate(300px, ${600 - 4 - 100}px)`);
      // no room above: below the button, a unit clear
      expect(place(50)).toBe(`translate(300px, ${50 + 24 + 4}px)`);
    } finally {
      if (width) Object.defineProperty(HTMLElement.prototype, 'offsetWidth', width);
      if (height) Object.defineProperty(HTMLElement.prototype, 'offsetHeight', height);
    }
  });
});

describe('the theme of where a menu opens from (context-menu §5)', () => {
  it('a menu and its flyout take the anchor’s theme, else `from`’s; neither: none of their own', () => {
    const root = document.createElement('div');
    root.setAttribute('data-msui-theme', 'light');
    document.body.append(root);
    const part = document.createElement('div');
    part.setAttribute('data-msui-theme', 'dark');
    const tool = document.createElement('button');
    part.append(tool);
    root.append(part);
    const items: MenuItem[] = [
      { id: 'sub', label: 'More', run: () => {}, items: [{ id: 'b', label: 'Sub', run: () => {} }] },
    ];
    let close = openMenu({ below: tool }, items, { root });
    const level = () => [...root.querySelectorAll<HTMLElement>('[role="menu"]')];
    expect(level()[0].getAttribute('data-msui-theme')).toBe('dark');
    // its flyout too (→ on its row)
    level()[0]
      .querySelector('[role="menuitem"]')!
      .dispatchEvent(new KeyboardEvent('keydown', { key: 'ArrowRight', bubbles: true, cancelable: true }));
    expect(level()).toHaveLength(2);
    expect(level()[1].getAttribute('data-msui-theme')).toBe('dark');
    close();
    close = openMenu({ x: 0, y: 0 }, items, { root, from: tool });
    expect(level()[0].getAttribute('data-msui-theme')).toBe('dark');
    close();
    close = openMenu({ x: 0, y: 0 }, items, { root });
    expect(level()[0].hasAttribute('data-msui-theme')).toBe(false);
    close();
  });

  it('a menu from a part in the root’s own theme writes none: it keeps the host’s token overrides', () => {
    const root = document.createElement('div');
    root.className = 'msui-root';
    root.setAttribute('data-msui-theme', 'light');
    root.style.setProperty('--msui-accent', 'rgb(1, 2, 3)');
    document.body.append(root);
    const tool = document.createElement('button');
    root.append(tool);
    const items: MenuItem[] = [{ id: 'a', label: 'A', run: () => {} }];
    let close = openMenu({ below: tool }, items, { root });
    const menu = () => root.ownerDocument.querySelector<HTMLElement>('[role="menu"]')!;
    expect(menu().hasAttribute('data-msui-theme')).toBe(false);
    // the host's accent reaches it (inherited, not re-declared by a theme on the menu)
    expect(menu().closest('[data-msui-theme]')).toBe(root);
    expect(getComputedStyle(menu()).getPropertyValue('--msui-accent').trim()).toBe('rgb(1, 2, 3)');
    close();
    // a root shown moved or scaled: still in it, so still none
    root.style.transform = 'translate(1px, 1px)';
    close = openMenu({ below: tool }, items, { root });
    expect(menu().hasAttribute('data-msui-theme')).toBe(false);
    expect(menu().parentElement).toBe(root);
    close();
  });
});

describe('a submenu (a flyout)', () => {
  const setup = () => {
    const root = document.createElement('div');
    document.body.append(root);
    const pick = vi.fn();
    const closed = vi.fn();
    const subClosed = vi.fn();
    const close = openMenu(
      { x: 10, y: 20 },
      [
        { id: 'hide', label: 'Hide', run: vi.fn() },
        {
          id: 'color',
          label: 'Color',
          run: vi.fn(),
          items: [
            { id: 'a', label: 'By confidence', run: pick },
            { id: 'b', label: 'By strand', run: vi.fn() },
          ],
        },
      ],
      { root, onClose: closed, onSubmenuClose: subClosed },
    );
    const menus = () => [...root.querySelectorAll<HTMLElement>('[role="menu"]')];
    const color = root.querySelector<HTMLElement>('[aria-haspopup="menu"]')!;
    return { root, pick, closed, subClosed, close, menus, color };
  };
  const key = (el: Element, k: string) =>
    el.dispatchEvent(new KeyboardEvent('keydown', { key: k, bubbles: true, cancelable: true }));

  it('a row with a submenu ends in its arrow (the label never carries one), the same last cell as a key or a check', () => {
    const { color } = setup();
    expect(color.textContent).toBe('Color');
    const cells = [...color.children];
    const last = cells[cells.length - 1];
    expect(last.querySelector('svg')).not.toBeNull();
    expect(last.hasAttribute('data-submenu-arrow')).toBe(true);
    // the label is the row's first text cell: the arrow comes after it, at the row's end
    expect(cells.indexOf(color.querySelector('span:not([data-submenu-arrow])')!)).toBeLessThan(cells.indexOf(last));
  });

  it('a key hint written with "mod" shows as this platform says it (never "mod"), at the row\'s end', () => {
    const root = document.createElement('div');
    document.body.append(root);
    openMenu({ x: 0, y: 0 }, [{ id: 'a', label: 'Save', keys: 'mod+S', run: () => {} }], { root });
    const kbd = root.querySelector('[role="menuitem"] kbd')!;
    expect(kbd.textContent).not.toContain('mod');
    expect(['⌘S', 'Ctrl+S']).toContain(kbd.textContent);
    expect(kbd.parentElement!.lastElementChild).toBe(kbd);
  });

  it('a row with a key and a submenu shows both: the key, then the arrow, in one trailing cell', () => {
    const root = document.createElement('div');
    document.body.append(root);
    openMenu(
      { x: 0, y: 0 },
      [{ id: 'a', label: 'Both', keys: 'K', run: () => {}, items: [{ id: 'b', label: 'Sub', run: () => {} }] }],
      { root },
    );
    const row = root.querySelector<HTMLElement>('[aria-haspopup="menu"]')!;
    expect(row.children).toHaveLength(2);
    const end = row.lastElementChild!;
    expect(end.querySelector('kbd')?.textContent).toBe('K');
    const arrow = end.querySelector('[data-submenu-arrow]')!;
    expect(arrow.querySelector('svg')).not.toBeNull();
    expect(end.lastElementChild).toBe(arrow);
  });

  it('opens beside its row on a click, the menu staying, the row marked; a choice runs it and closes both', () => {
    const { pick, closed, menus, color } = setup();
    expect(color.getAttribute('aria-expanded')).toBe('false');
    color.click();
    expect(menus()).toHaveLength(2);
    expect(menus()[0].textContent).toContain('Hide');
    expect(color.getAttribute('aria-expanded')).toBe('true');
    (menus()[1].querySelector('[role="menuitem"]') as HTMLElement).click();
    expect(pick).toHaveBeenCalledTimes(1);
    expect(menus()).toHaveLength(0);
    expect(closed).toHaveBeenCalledTimes(1);
  });

  it('→ opens it with the focus in; ← and Escape close it alone, the focus back on the row', () => {
    const { menus, color, subClosed, closed } = setup();
    color.focus();
    key(color, 'ArrowRight');
    expect(menus()[1].contains(document.activeElement)).toBe(true);
    key(document.activeElement!, 'ArrowLeft');
    expect(menus()).toHaveLength(1);
    expect(document.activeElement).toBe(color);
    key(color, 'ArrowRight');
    key(document.activeElement!, 'Escape');
    expect(menus()).toHaveLength(1);
    expect(document.activeElement).toBe(color);
    expect(subClosed).toHaveBeenCalledTimes(2);
    expect(closed).not.toHaveBeenCalled();
    key(color, 'Escape');
    expect(menus()).toHaveLength(0);
    expect(closed).toHaveBeenCalledTimes(1);
  });

  it('in a flyout on the left (no room on the right) the keys are a native menu’s: → opens a row’s submenu, ← goes back', () => {
    const root = document.createElement('div');
    document.body.append(root);
    const deep = vi.fn();
    const close = openMenu(
      { x: 1000, y: 0 },
      [
        {
          id: 'color',
          label: 'Color',
          run: vi.fn(),
          items: [
            { id: 'strand', label: 'By strand', run: vi.fn() },
            { id: 'palette', label: 'Palette', run: vi.fn(), items: [{ id: 'warm', label: 'Warm', run: deep }] },
          ],
        },
      ],
      { root },
    );
    const menus = () => [...root.querySelectorAll<HTMLElement>('[role="menu"]')];
    // the menu at the window's right edge: its flyouts go left
    const edge = () =>
      ({ left: 1000, right: 1020, top: 0, bottom: 40, width: 20, height: 40, x: 1000, y: 0 }) as DOMRect;
    menus()[0].getBoundingClientRect = edge;
    const color = root.querySelector<HTMLElement>('[aria-haspopup="menu"]')!;
    color.focus();
    key(color, 'ArrowRight');
    expect(menus()).toHaveLength(2);
    expect(menus()[1].dataset.side).toBe('left');
    menus()[1].getBoundingClientRect = edge;
    key(document.activeElement!, 'ArrowDown');
    const palette = document.activeElement as HTMLElement;
    expect(palette.textContent).toBe('Palette');
    key(palette, 'ArrowRight');
    expect(menus(), '→ opens the row’s submenu').toHaveLength(3);
    expect(menus()[2].dataset.side).toBe('left');
    expect(document.activeElement?.textContent).toBe('Warm');
    key(document.activeElement!, 'ArrowLeft');
    expect(menus(), '← goes back').toHaveLength(2);
    expect(document.activeElement).toBe(palette);
    key(palette, 'ArrowLeft');
    expect(menus()).toHaveLength(1);
    expect(document.activeElement).toBe(color);
    expect(deep).not.toHaveBeenCalled();
    close();
  });

  it('a row with a key and a check shows both: the key, then the check, in one trailing cell (context-menu §1)', () => {
    const root = document.createElement('div');
    document.body.append(root);
    const close = openMenu(
      { x: 0, y: 0 },
      [
        { id: 'grid', label: 'Grid', keys: 'G', on: true, run: vi.fn() },
        { id: 'snap', label: 'Snap', run: vi.fn() },
      ],
      { root },
    );
    const row = root.querySelector<HTMLElement>('[role="menuitemcheckbox"]')!;
    expect(row.children).toHaveLength(2);
    const end = row.lastElementChild!;
    expect(end.querySelector('kbd')?.textContent).toBe('G');
    const check = end.lastElementChild!;
    expect(check.className).toContain('check');
    expect(check.querySelector('svg')).not.toBeNull();
    close();
  });

  it('a row says a value as it is, a group its heading; a greyed row its reason; a check follows its state', () => {
    const root = document.createElement('div');
    document.body.append(root);
    const snap = new State(false);
    const close = openMenu(
      { x: 0, y: 0 },
      [
        { id: 'size', label: 'Size', hint: '12 px', run: vi.fn() },
        { id: 'grid', label: 'Grid', heading: 'Snapping', reason: 'Nothing to snap to', run: vi.fn() },
        { id: 'snap', label: 'Snap', on: snap, run: vi.fn() },
      ],
      { root },
    );
    const [size, grid, box] = [...root.querySelectorAll<HTMLElement>('[role^="menuitem"]')];
    expect(size.textContent).toBe('Size12 px');
    expect(size.querySelector('kbd')).toBeNull();
    expect(root.querySelector('[role="presentation"]')?.textContent).toBe('Snapping');
    // the heading takes the separator's place
    expect(root.querySelector('[role="separator"]')).toBeNull();
    expect(grid.getAttribute('aria-disabled')).toBe('true');
    expect(grid.getAttribute('aria-description')).toBe('Nothing to snap to');
    grid.click();
    expect(root.querySelector('[role="menu"]')).not.toBeNull();
    expect(box.getAttribute('aria-checked')).toBe('false');
    snap.set(true);
    flush();
    expect(box.getAttribute('aria-checked')).toBe('true');
    close();
  });

  it('a choice in a flyout opens with the focus on its chosen row (→ or a press); none chosen: the first', () => {
    const root = document.createElement('div');
    document.body.append(root);
    const sub = (chosen?: string) => ({
      id: 'color',
      label: 'Color',
      run: vi.fn(),
      items: ['confidence', 'strand', 'element'].map((id) => ({
        id,
        label: id,
        choice: true,
        on: id === chosen,
        run: vi.fn(),
      })),
    });
    const flyout = (chosen?: string, by: 'key' | 'press' = 'key') => {
      root.innerHTML = '';
      openMenu({ x: 10, y: 20 }, [{ id: 'hide', label: 'Hide', run: vi.fn() }, sub(chosen)], { root });
      const color = root.querySelector<HTMLElement>('[aria-haspopup="menu"]')!;
      color.focus();
      if (by === 'key') key(color, 'ArrowRight');
      else color.dispatchEvent(new MouseEvent('click', { bubbles: true, detail: 1 }));
      return document.activeElement?.textContent;
    };
    expect(flyout('strand')).toBe('strand');
    key(document.activeElement!, 'Escape');
    key(document.activeElement!, 'Escape');
    expect(flyout('element', 'press')).toBe('element');
    key(document.activeElement!, 'Escape');
    key(document.activeElement!, 'Escape');
    expect(flyout(undefined)).toBe('confidence');
    key(document.activeElement!, 'Escape');
    key(document.activeElement!, 'Escape');
    root.remove();
  });

  it('a press on a flyout row: the focus goes in only to a chosen row; never a preview from the open itself', () => {
    const root = document.createElement('div');
    document.body.append(root);
    const log: string[] = [];
    const row = (id: string, checked?: boolean) => ({
      id,
      label: id,
      run: vi.fn(),
      ...(checked === undefined ? {} : { choice: true, on: checked }),
      onActive: () => {
        log.push(`on ${id}`);
        return () => log.push(`end ${id}`);
      },
    });
    const press = (items: MenuItem[]) => {
      root.innerHTML = '';
      openMenu({ x: 10, y: 20 }, [{ id: 'move', label: 'Move to', run: vi.fn(), items }], { root });
      const parent = root.querySelector<HTMLElement>('[aria-haspopup="menu"]')!;
      parent.dispatchEvent(new MouseEvent('click', { bubbles: true, detail: 1 }));
      return parent;
    };
    // no choice (Move to's edges): the flyout opens, the focus stays on its row, no edge previewed
    const parent = press([row('left'), row('right')]);
    expect(root.querySelectorAll('[role="menu"]')).toHaveLength(2);
    expect(document.activeElement).toBe(parent);
    expect(log).toEqual([]);
    key(parent, 'Escape');
    key(document.activeElement!, 'Escape');
    // a choice: the focus on its chosen row, still no preview until the person moves
    press([row('over', false), row('push', true)]);
    expect(document.activeElement?.textContent).toBe('push');
    expect(log).toEqual([]);
    key(document.activeElement!, 'ArrowUp');
    expect(log).toEqual(['on over']);
    key(document.activeElement!, 'Escape');
    key(document.activeElement!, 'Escape');
    root.remove();
  });

  it('a press in the flyout is not outside; a press outside closes all', () => {
    const { menus, color, closed } = setup();
    color.click();
    menus()[1].dispatchEvent(new PointerEvent('pointerdown', { bubbles: true }));
    expect(menus()).toHaveLength(2);
    document.body.dispatchEvent(new PointerEvent('pointerdown', { bubbles: true }));
    expect(menus()).toHaveLength(0);
    expect(closed).toHaveBeenCalledTimes(1);
  });

  it('Tab in a flyout closes the whole menu, the focus back where it was', () => {
    const before = document.createElement('button');
    document.body.append(before);
    before.focus();
    const { menus, color, closed } = setup();
    color.focus();
    key(color, 'ArrowRight');
    expect(menus()[1].contains(document.activeElement)).toBe(true);
    key(document.activeElement!, 'Tab');
    expect(menus()).toHaveLength(0);
    expect(closed).toHaveBeenCalledTimes(1);
    expect(document.activeElement).toBe(before);
  });

  it('a choice in a flyout puts the focus back too', () => {
    const before = document.createElement('button');
    document.body.append(before);
    before.focus();
    const { menus, color } = setup();
    color.click();
    (menus()[1].querySelector('[role="menuitem"]') as HTMLElement).focus();
    (menus()[1].querySelector('[role="menuitem"]') as HTMLElement).click();
    expect(document.activeElement).toBe(before);
  });

  it('names its pair for assistive technology: the row controls the flyout, the flyout is labelled by the row; it scrolls inside the window', () => {
    const { menus, color } = setup();
    color.click();
    const flyout = menus()[1];
    expect(color.getAttribute('aria-controls')).toBe(flyout.id);
    expect(flyout.getAttribute('aria-labelledby')).toBe(color.id);
    expect(color.id).not.toBe('');
    // as tall as the window at most (its sheet's `max-height`), less the room at its edges
    expect(flyout.style.getPropertyValue('--msui-float-height')).toBe(`${window.innerHeight - 8}px`);
    expect(styleText()).toMatch(
      /\.msui-context-menu-menu \{[^}]*max-height: var\(--msui-float-height, 100vh\);[^}]*overflow: hidden/,
    );
    // by the one bar (`ScrollArea`), in the inset at its rows' end
    expect(rowsOf(flyout).closest('[data-axis="y"]')!.parentElement).toBe(flyout);
  });

  it('leaving the menu stops a pending rest: nothing opens after the pointer is gone', () => {
    vi.useFakeTimers();
    try {
      const { menus, color } = setup();
      hover(color);
      menus()[0].dispatchEvent(new PointerEvent('pointerleave'));
      vi.advanceTimersByTime(400);
      expect(menus()).toHaveLength(1);
    } finally {
      vi.useRealTimers();
    }
  });

  it('a menu that opened under a still pointer: its first move on the row (no pointerover came) starts the rest', () => {
    vi.useFakeTimers();
    try {
      const { menus, color } = setup();
      color.dispatchEvent(new PointerEvent('pointermove', { bubbles: true }));
      color.dispatchEvent(new PointerEvent('pointermove', { bubbles: true }));
      vi.advanceTimersByTime(300);
      expect(menus()).toHaveLength(2);
    } finally {
      vi.useRealTimers();
    }
  });

  it('draws a separator element above an item that starts a group (`separated`), never one above the first; the arrows skip it', () => {
    const root = document.createElement('div');
    document.body.append(root);
    openMenu(
      { x: 0, y: 0 },
      [
        { id: 'a', label: 'A', separated: true, run: () => {} },
        { id: 'b', label: 'B', run: () => {} },
        { id: 'c', label: 'C', separated: true, run: () => {} },
      ],
      { root },
    );
    const menu = root.querySelector('[role="menu"]')!;
    expect([...rowsOf(menu).children].map((c) => c.getAttribute('role'))).toEqual([
      'menuitem',
      'menuitem',
      'separator',
      'menuitem',
    ]);
    const rows = [...menu.querySelectorAll<HTMLElement>('[role="menuitem"]')];
    rows[1].focus();
    rows[1].dispatchEvent(new KeyboardEvent('keydown', { key: 'ArrowDown', bubbles: true }));
    expect(document.activeElement).toBe(rows[2]);
  });

  it.each(['transform: translate(10px, 10px)', 'filter: blur(0px)', 'contain: paint', 'will-change: transform'])(
    'inside an ancestor that would hold or clip it (%s) it is in the top layer, in its UI root: its theme and tokens its own',
    (style) => {
      const ui = document.createElement('div');
      ui.className = 'msui-root';
      ui.setAttribute('data-msui-theme', 'dark');
      ui.style.setProperty('--msui-accent', 'red');
      const skew = document.createElement('div');
      skew.setAttribute('style', style);
      const row = document.createElement('div');
      skew.append(row);
      ui.append(skew);
      document.body.append(ui);
      const show = vi.spyOn(HTMLElement.prototype, 'showPopover');
      const close = openMenu({ x: 10, y: 10 }, [{ id: 'a', label: 'A', run: () => {} }], { from: row });
      const menu = document.querySelector<HTMLElement>('[role="menu"]')!;
      expect(menu.parentElement).toBe(ui);
      expect(menu.getAttribute('popover')).toBe('manual');
      expect(show).toHaveBeenCalledOnce();
      expect(menu.style.transform).toBe('translate(10px, 10px)');
      expect(menu.hasAttribute('data-msui-theme')).toBe(false);
      close();
      expect(menu.isConnected).toBe(false);
      show.mockRestore();
    },
  );

  it('stays in its root where no ancestor offsets it', () => {
    const root = document.createElement('div');
    document.body.append(root);
    openMenu({ x: 0, y: 0 }, [{ id: 'a', label: 'A', run: () => {} }], { root });
    expect(root.querySelector('[role="menu"]')).not.toBeNull();
  });

  it('under a pointer that did not move nothing opens and nothing is previewed, until it moves (input §1)', () => {
    vi.useFakeTimers();
    const root = document.createElement('div');
    document.body.append(root);
    const at = { clientX: 12, clientY: 12 };
    const preview = vi.fn();
    const close = openMenu(
      { x: 0, y: 0 },
      [{ id: 'a', label: 'More', run: vi.fn(), onActive: preview, items: [{ id: 'b', label: 'Deep', run: vi.fn() }] }],
      { root },
    );
    const menus = () => root.querySelectorAll('[role="menu"]').length;
    try {
      const row = root.querySelector('[role="menuitem"]')!;
      hover(document.body, at);
      row.dispatchEvent(new PointerEvent('pointerover', { bubbles: true, ...at }));
      row.dispatchEvent(new PointerEvent('pointermove', { bubbles: true, ...at }));
      vi.advanceTimersByTime(1000);
      expect([menus(), preview.mock.calls.length]).toEqual([1, 0]);
      row.dispatchEvent(new PointerEvent('pointermove', { bubbles: true, clientX: 13, clientY: 12 }));
      expect(preview).toHaveBeenCalledTimes(1);
      vi.advanceTimersByTime(300);
      expect(menus()).toBe(2);
    } finally {
      close();
      vi.useRealTimers();
    }
  });

  it('opens when the pointer rests on the row', () => {
    vi.useFakeTimers();
    try {
      const { menus, color } = setup();
      hover(color);
      expect(menus()).toHaveLength(1);
      vi.advanceTimersByTime(300);
      expect(menus()).toHaveLength(2);
    } finally {
      vi.useRealTimers();
    }
  });
});

type OwnRow = OwnAction & MenuPlace;

describe('onActive: a row\u2019s preview', () => {
  const open = (extra: Partial<OwnRow> = {}) => {
    const root = document.createElement('div');
    document.body.append(root);
    const log: string[] = [];
    const item = (id: string, more: Partial<OwnRow> = {}): MenuItem => ({
      id,
      label: id,
      run: () => log.push(`run ${id}`),
      onActive: () => {
        log.push(`on ${id}`);
        return () => log.push(`end ${id}`);
      },
      ...more,
    });
    const close = openMenu({ x: 0, y: 0 }, [item('a'), item('b'), item('c', { reason: 'not here', ...extra })], {
      root,
      onClose: () => log.push('closed'),
    });
    const rows = [...root.querySelectorAll<HTMLElement>('[role="menuitem"]')];
    return { log, rows, close };
  };

  it('ends the preview when another row takes the focus, a greyed one too, and when the menu closes (before run)', () => {
    const { log, rows } = open();
    // the first row has the focus when the menu opens: no preview from the open itself, only from the person's move
    expect(document.activeElement).toBe(rows[0]);
    expect(log).toEqual([]);
    rows[1].focus();
    rows[2].focus();
    expect(log).toEqual(['on b', 'end b']);
    rows[0].focus();
    rows[0].click();
    // closed first (the preview ended), then the choice runs
    expect(log.slice(2)).toEqual(['on a', 'end a', 'closed', 'run a']);
  });

  it('starts once a row: the pointer over its parts, or its focus after, does not restart it', () => {
    const { log, rows } = open();
    const inner = rows[0].querySelector('span')!;
    hover(rows[0]);
    hover(inner);
    rows[0].focus();
    expect(log).toEqual(['on a']);
    hover(rows[1]);
    hover(rows[0]);
    expect(log).toEqual(['on a', 'end a', 'on b', 'end b', 'on a']);
  });

  it('Escape closes it with the preview ended and nothing run', () => {
    const { log, rows } = open();
    rows[1].focus();
    rows[1].dispatchEvent(new KeyboardEvent('keydown', { key: 'Escape', bubbles: true, cancelable: true }));
    expect(log).toEqual(['on b', 'end b', 'closed']);
  });
});

describe('menu aim: a flyout kept while the pointer heads into it', () => {
  const items = (pick: () => void): MenuItem[] => [
    { id: 'controls', label: 'Controls', run: vi.fn(), items: [{ id: 'a', label: 'Orbit', run: pick }] },
    { id: 'hide', label: 'Hide', run: vi.fn() },
    { id: 'reset', label: 'Reset', run: vi.fn() },
  ];
  // the flyout right of the menu, from y 0 to 100; the pointer on the menu at x 50
  const Flyout = { left: 200, right: 360, top: 0, bottom: 100 } as DOMRect;

  it('is a triangle from where the pointer was to the flyout’s near corners', () => {
    expect(aimsAt({ x: 50, y: 10 }, { x: 80, y: 25 }, Flyout)).toBe(true);
    // straight down, away from it, or still
    expect(aimsAt({ x: 50, y: 10 }, { x: 50, y: 40 }, Flyout)).toBe(false);
    expect(aimsAt({ x: 50, y: 10 }, { x: 30, y: 20 }, Flyout)).toBe(false);
    expect(aimsAt({ x: 50, y: 10 }, { x: 50, y: 10 }, Flyout)).toBe(false);
    // a flyout on the left: its right edge
    expect(aimsAt({ x: 250, y: 10 }, { x: 220, y: 30 }, { left: 0, right: 160, top: 0, bottom: 100 } as DOMRect)).toBe(
      true,
    );
  });

  it('is the area spanned by where the pointer was and the flyout’s four corners (context-menu §2)', () => {
    // beside its row: the pointer level with it
    expect(aimsAt({ x: 50, y: 50 }, { x: 120, y: 30 }, Flyout)).toBe(true);
    expect(aimsAt({ x: 50, y: 50 }, { x: 120, y: 70 }, Flyout)).toBe(true);
    // above and beside its row (moved up to stay in the window): the pointer below it, heading under its far part
    expect(aimsAt({ x: 50, y: 150 }, { x: 150, y: 125 }, Flyout), 'toward the far bottom corner').toBe(true);
    expect(aimsAt({ x: 50, y: 150 }, { x: 150, y: 140 }, Flyout), 'flatter than the far corner').toBe(false);
    // below and beside its row: the pointer above it, heading over its far part
    expect(aimsAt({ x: 50, y: -50 }, { x: 150, y: -25 }, Flyout), 'toward the far top corner').toBe(true);
    expect(aimsAt({ x: 50, y: -50 }, { x: 150, y: -40 }, Flyout), 'flatter than the far corner').toBe(false);
    // on the left: the same, mirrored
    const left = { left: 0, right: 160, top: 0, bottom: 100 } as DOMRect;
    expect(aimsAt({ x: 310, y: 150 }, { x: 210, y: 125 }, left)).toBe(true);
    // a move away, straight down, or none
    expect(aimsAt({ x: 50, y: 150 }, { x: 30, y: 140 }, Flyout)).toBe(false);
    expect(aimsAt({ x: 50, y: 150 }, { x: 50, y: 180 }, Flyout)).toBe(false);
    expect(aimsAt({ x: 50, y: 150 }, { x: 50, y: 150 }, Flyout)).toBe(false);
    // already over it
    expect(aimsAt({ x: 50, y: 150 }, { x: 250, y: 50 }, Flyout)).toBe(true);
  });

  it('a menu at a point and a menu beside a button: the diagonal keeps the flyout, a stop or a turn switches', () => {
    vi.useFakeTimers();
    const rect = vi.spyOn(Element.prototype, 'getBoundingClientRect').mockImplementation(function (this: Element) {
      return (
        this.id.startsWith('msui-cm-sub') ? Flyout : { left: 0, right: 0, top: 0, bottom: 0, width: 0, height: 0 }
      ) as DOMRect;
    });
    try {
      const anchor = document.createElement('button');
      const opens = [
        (root: HTMLElement, list: MenuItem[]) => openMenu({ x: 10, y: 20 }, list, { root }),
        (root: HTMLElement, list: MenuItem[]) => openMenu({ beside: anchor }, list, { root }),
      ];
      for (const open of opens) {
        const root = document.createElement('div');
        document.body.append(root, anchor);
        const close = open(root, items(vi.fn()));
        const menus = () => root.querySelectorAll('[role="menu"]').length;
        const row = (id: number) => rowsOf(root.querySelector('[role="menu"]')!).children[id] as HTMLElement;
        const move = (el: Element, x: number, y: number) => {
          el.dispatchEvent(new PointerEvent('pointerover', { bubbles: true, clientX: x, clientY: y }));
          el.dispatchEvent(new PointerEvent('pointermove', { bubbles: true, clientX: x, clientY: y }));
        };
        // the rest opens Controls' flyout
        move(row(0), 50, 10);
        vi.advanceTimersByTime(300);
        expect(menus()).toBe(2);
        // a diagonal toward it over Hide: kept while moving
        move(row(1), 80, 25);
        vi.advanceTimersByTime(AimStopMs - 10);
        move(row(1), 110, 35);
        vi.advanceTimersByTime(AimStopMs - 10);
        expect(menus(), 'kept while aiming').toBe(2);
        // the pointer stops on Hide: Hide takes over
        vi.advanceTimersByTime(20);
        expect(menus(), 'switched once still').toBe(1);
        // opened again, then a move straight down onto Reset: switched at once
        move(row(0), 50, 10);
        vi.advanceTimersByTime(300);
        expect(menus()).toBe(2);
        move(row(2), 50, 60);
        expect(menus(), 'switched on a turn away').toBe(1);
        // opened again, a diagonal over Hide, then the pointer arrives in the flyout: it stays, however long
        move(row(0), 50, 10);
        vi.advanceTimersByTime(300);
        move(row(1), 80, 25);
        root.querySelectorAll('[role="menu"]')[1].dispatchEvent(new PointerEvent('pointerenter'));
        vi.advanceTimersByTime(1000);
        expect(menus(), 'kept once arrived').toBe(2);
        close();
      }
    } finally {
      rect.mockRestore();
      vi.useRealTimers();
    }
  });
});

describe('menu aim: the pointer’s last move', () => {
  it('a move to where the pointer already was (sent after a scroll or a layout) is no move: the wait goes on, then switches', () => {
    vi.useFakeTimers();
    const Flyout = { left: 200, right: 360, top: 0, bottom: 100 } as DOMRect;
    const rect = vi.spyOn(Element.prototype, 'getBoundingClientRect').mockImplementation(function (this: Element) {
      return (
        this.id.startsWith('msui-cm-sub') ? Flyout : { left: 0, right: 0, top: 0, bottom: 0, width: 0, height: 0 }
      ) as DOMRect;
    });
    try {
      const root = document.createElement('div');
      document.body.append(root);
      const close = openMenu(
        { x: 10, y: 20 },
        [
          { id: 'controls', label: 'Controls', run: vi.fn(), items: [{ id: 'a', label: 'Orbit', run: vi.fn() }] },
          { id: 'hide', label: 'Hide', run: vi.fn() },
        ],
        { root },
      );
      const menus = () => root.querySelectorAll('[role="menu"]').length;
      const row = (i: number) => rowsOf(root.querySelector('[role="menu"]')!).children[i] as HTMLElement;
      const move = (el: Element, x: number, y: number, over = true) => {
        if (over) el.dispatchEvent(new PointerEvent('pointerover', { bubbles: true, clientX: x, clientY: y }));
        el.dispatchEvent(new PointerEvent('pointermove', { bubbles: true, clientX: x, clientY: y }));
      };
      move(row(0), 50, 10);
      vi.advanceTimersByTime(300);
      expect(menus()).toBe(2);
      move(row(1), 80, 25);
      expect(menus(), 'kept while aiming').toBe(2);
      // the same spot again: no move, so neither a switch nor a longer wait
      vi.advanceTimersByTime(AimStopMs - 10);
      move(row(1), 80, 25, false);
      expect(menus()).toBe(2);
      vi.advanceTimersByTime(10);
      expect(menus(), 'switched once still').toBe(1);
      close();
    } finally {
      rect.mockRestore();
      vi.useRealTimers();
    }
  });

  it('a touch over a row previews nothing and rests nothing (its tap does); a mouse’s or a pen’s does', () => {
    vi.useFakeTimers();
    try {
      const root = document.createElement('div');
      document.body.append(root);
      const preview = vi.fn();
      const close = openMenu(
        { x: 0, y: 0 },
        [
          { id: 'a', label: 'Look', run: vi.fn(), onActive: preview },
          { id: 'b', label: 'More', run: vi.fn(), items: [{ id: 'c', label: 'Deep', run: vi.fn() }] },
        ],
        { root, pointer: true },
      );
      const [look, more] = [...root.querySelectorAll<HTMLElement>('[role="menuitem"]')];
      look.dispatchEvent(new PointerEvent('pointerover', { bubbles: true, pointerType: 'touch' }));
      more.dispatchEvent(new PointerEvent('pointerover', { bubbles: true, pointerType: 'touch' }));
      vi.advanceTimersByTime(400);
      expect(preview).not.toHaveBeenCalled();
      expect(root.querySelectorAll('[role="menu"]')).toHaveLength(1);
      hover(look, { pointerType: 'pen' });
      expect(preview).toHaveBeenCalledTimes(1);
      close();
    } finally {
      vi.useRealTimers();
    }
  });
});

describe('menus open on the press', () => {
  it('a press never released ends with its install’s scope: a later key’s click is not the pointer’s', () => {
    const root = document.createElement('div');
    document.body.append(root);
    const dispose = createRoot((d) => {
      installMenuPress(root);
      return d;
    });
    const more = document.createElement('button');
    more.setAttribute('aria-haspopup', 'menu');
    root.append(more);
    more.dispatchEvent(new PointerEvent('pointerdown', { bubbles: true, cancelable: true, button: 0 }));
    expect(menuPressActive()).toBe(true);
    // the view goes with the pointer still down (no pointerup comes)
    dispose();
    expect(menuPressActive()).toBe(false);
    root.remove();
  });

  it('the press ends with its install though its anchor and root were torn down first', () => {
    const root = document.createElement('div');
    document.body.append(root);
    const dispose = createRoot((d) => {
      installMenuPress(root);
      return d;
    });
    const more = document.createElement('button');
    more.setAttribute('aria-haspopup', 'menu');
    root.append(more);
    more.dispatchEvent(new PointerEvent('pointerdown', { bubbles: true, cancelable: true, button: 0 }));
    expect(menuPressActive()).toBe(true);
    // the button goes first, then the root, then the scope
    more.remove();
    root.remove();
    dispose();
    expect(menuPressActive()).toBe(false);
  });

  it('a ⋯ and a toolbar’s menu: a press opens, a drag onto a row and release runs it, a press again closes', async () => {
    const root = document.createElement('div');
    document.body.append(root);
    const uninstall = createRoot((dispose) => {
      installMenuPress(root);
      return dispose;
    });
    try {
      const runs: string[] = [];
      const list = (name: string): MenuItem[] => [
        { id: 'a', label: 'Rename', run: () => runs.push(`${name} rename`) },
        { id: 'b', label: 'Remove', run: () => runs.push(`${name} remove`) },
      ];
      // a row's ⋯ (a menu at its corner) and a toolbar's menu button (a menu under it), each opened by its own click
      const more = document.createElement('button');
      more.setAttribute('aria-haspopup', 'menu');
      more.onclick = () => void openMenu({ x: 0, y: 0 }, list('more'), { root });
      const tool = document.createElement('button');
      tool.setAttribute('aria-haspopup', 'menu');
      tool.onclick = () => void openMenu({ below: tool }, list('tool'), { root });
      root.append(more, tool);
      const menus = () => root.querySelectorAll('[role="menu"]').length;
      const down = (el: Element, x = 0, y = 0) =>
        el.dispatchEvent(
          new PointerEvent('pointerdown', {
            bubbles: true,
            cancelable: true,
            button: 0,
            pointerType: 'mouse',
            clientX: x,
            clientY: y,
          }),
        );
      const up = (el: Element, x = 0, y = 0) =>
        el.dispatchEvent(new PointerEvent('pointerup', { bubbles: true, clientX: x, clientY: y }));
      const click = (el: Element) => el.dispatchEvent(new MouseEvent('click', { bubbles: true, detail: 1 }));
      for (const [button, name] of [
        [more, 'more'],
        [tool, 'tool'],
      ] as const) {
        // the press opens it at once, the button its anchor
        down(button);
        expect(menus(), `${name}: open on the press`).toBe(1);
        expect(button.getAttribute('aria-expanded')).toBe('true');
        // released on the button: its click is the press's, the menu stays
        up(button);
        click(button);
        expect(menus(), `${name}: kept on a still release`).toBe(1);
        // a press on its button again closes it
        down(button);
        up(button);
        click(button);
        expect(menus(), `${name}: closed by a second press`).toBe(0);
        // one gesture: press, move onto Remove, release: it runs
        down(button, 0, 0);
        const remove = [...root.querySelectorAll('[role="menuitem"]')].find((r) => r.textContent === 'Remove')!;
        up(remove, 30, 40);
        click(root);
        expect(menus(), `${name}: closed by the run`).toBe(0);
      }
      expect(runs).toEqual(['more remove', 'tool remove']);
      // a menu that opens a moment later (its items read first: the State tree's "…") is the press's too
      const later = document.createElement('button');
      later.setAttribute('aria-haspopup', 'menu');
      later.onclick = () => void Promise.resolve().then(() => openMenu({ x: 0, y: 0 }, list('later'), { root }));
      root.append(later);
      down(later);
      await Promise.resolve();
      await Promise.resolve();
      expect(menus(), 'opened a moment later').toBe(1);
      expect(later.getAttribute('aria-expanded'), 'its anchor the button').toBe('true');
      const rename = [...root.querySelectorAll('[role="menuitem"]')].find((r) => r.textContent === 'Rename')!;
      up(rename, 30, 20);
      click(root);
      expect(runs).toEqual(['more remove', 'tool remove', 'later rename']);
      // a press cancelled (lost to a frame): the next click anywhere is not eaten
      await new Promise((r) => setTimeout(r, 0));
      down(more);
      window.dispatchEvent(new PointerEvent('pointercancel'));
      const elsewhere = vi.fn();
      const other = document.createElement('button');
      other.onclick = elsewhere;
      root.append(other);
      click(other);
      expect(elsewhere).toHaveBeenCalledTimes(1);
      document
        .querySelector('[role="menu"]')
        ?.dispatchEvent(new KeyboardEvent('keydown', { key: 'Escape', bubbles: true }));
      // a key's click opens as before, and is never eaten
      await new Promise((r) => setTimeout(r, 0));
      more.click();
      expect(menus()).toBe(1);
    } finally {
      uninstall();
    }
  });
});

describe('a menu and what it opens from (popover §1, §3)', () => {
  const one: MenuItem[] = [{ id: 'a', label: 'A', run: () => {} }];
  const menus = () => [...document.querySelectorAll<HTMLElement>('[role="menu"]')];
  const box = (left: number, top: number) =>
    ({ left, top, right: left + 20, bottom: top + 20, width: 20, height: 20 }) as DOMRect;
  const inRoot = () => {
    const ui = document.createElement('div');
    ui.className = 'msui-root';
    const list = document.createElement('div');
    const more = document.createElement('button');
    let at = box(100, 100);
    more.getBoundingClientRect = () => at;
    list.append(more);
    ui.append(list);
    document.body.append(ui);
    return { ui, list, more, move: (left: number, top: number) => void (at = box(left, top)) };
  };

  it('is put in the UI root of what it opens from; outside any, in one made for it with the theme there', () => {
    const { ui, more } = inRoot();
    let close = openMenu({ below: more }, one);
    expect(menus()[0].parentElement).toBe(ui);
    close();
    const dark = document.createElement('div');
    dark.setAttribute('data-msui-theme', 'dark');
    const bare = document.createElement('button');
    dark.append(bare);
    document.body.append(dark);
    close = openMenu({ below: bare }, one);
    const made = menus()[0].parentElement!;
    expect(made.className).toBe('msui-root');
    expect(made.getAttribute('data-msui-theme')).toBe('dark');
    close();
    expect(made.isConnected).toBe(false);
  });

  it('its button gone (its row removed) or its UI, it closes; a row drawn elsewhere closes nothing', async () => {
    const { ui, list, more } = inRoot();
    const other = document.createElement('div');
    list.append(other);
    const onClose = vi.fn();
    openMenu({ below: more }, one, { onClose });
    other.remove();
    await Promise.resolve();
    expect(menus()).toHaveLength(1);
    more.remove();
    await Promise.resolve();
    expect(menus()).toHaveLength(0);
    expect(onClose).toHaveBeenCalledOnce();
    openMenu({ x: 0, y: 0 }, one, { from: list, onClose });
    ui.remove();
    await Promise.resolve();
    expect(onClose).toHaveBeenCalledTimes(2);
  });

  it('a scroll that moves what it opened from closes it; another panel’s, or its own rows’, does not', () => {
    const { ui, list, more } = inRoot();
    const log = document.createElement('div');
    ui.append(log);
    for (const at of [{ below: more }, { x: 5, y: 5 }]) {
      openMenu(at, one, { from: more });
      log.dispatchEvent(new Event('scroll'));
      menus()[0].dispatchEvent(new Event('scroll'));
      expect(menus()).toHaveLength(1);
      list.dispatchEvent(new Event('scroll'));
      expect(menus()).toHaveLength(0);
    }
    openMenu({ below: more }, one);
    document.dispatchEvent(new Event('scroll'));
    expect(menus()).toHaveLength(0);
  });

  it('a menu button is lit while its menu is open (a list of "…" says whose it is)', () => {
    Button({ title: 'More' });
    expect(styleText()).toMatch(
      /\[aria-haspopup\]\[aria-expanded="true"\][^{]*\{[^}]*background: var\(--msui-control-hover\)/,
    );
  });

  it('its button is marked while it is open; a row a key opened it from is not, its own state kept', () => {
    const { list, more } = inRoot();
    let close = openMenu({ below: more }, one);
    expect(more.getAttribute('aria-expanded')).toBe('true');
    close();
    // no menu, no word of one: the attribute is as it was
    expect(more.hasAttribute('aria-expanded')).toBe(false);
    // a button with a state of its own (a fold) keeps it, whatever it came to meanwhile
    more.setAttribute('aria-expanded', 'false');
    openMenu({ below: more }, one)();
    expect(more.getAttribute('aria-expanded')).toBe('false');
    more.setAttribute('aria-expanded', 'true');
    close = openMenu({ below: more }, one);
    more.setAttribute('aria-expanded', 'false');
    close();
    expect(more.getAttribute('aria-expanded')).toBe('false');
    list.setAttribute('aria-expanded', 'true');
    close = openMenu({ below: list }, one);
    close();
    expect(list.getAttribute('aria-expanded')).toBe('true');
  });

  /** A press as a browser sends it: a mouse's click with its release, a touch's or a pen's in a later task. */
  const tap = async (el: Element, pointerType = 'touch') => {
    const o = { bubbles: true, cancelable: true, button: 0, pointerType };
    el.dispatchEvent(new PointerEvent('pointerdown', o));
    el.dispatchEvent(new PointerEvent('pointerup', o));
    if (pointerType !== 'mouse') await new Promise((r) => setTimeout(r, 20));
    el.dispatchEvent(new MouseEvent('click', { bubbles: true, cancelable: true, detail: 1 }));
  };

  it('a press on what it opened from closes it, and does not open it again, with no install and any pointer', async () => {
    const { more } = inRoot();
    more.addEventListener('click', () => openMenu({ below: more }, one));
    for (const pointer of ['touch', 'mouse', 'pen']) {
      await tap(more, pointer);
      expect(menus(), pointer).toHaveLength(1);
      await tap(more, pointer);
      expect(menus(), pointer).toHaveLength(0);
    }
    await tap(more);
    await tap(document.body);
    expect(menus()).toHaveLength(0);
    // a click with no press (a screen reader's) closes it too
    more.click();
    expect(menus()).toHaveLength(1);
    more.click();
    expect(menus()).toHaveLength(0);
    // and the key after a press that closed it opens it
    await tap(more);
    await tap(more);
    more.click();
    expect(menus()).toHaveLength(1);
  });

  it('a pen’s press with the install: its late click neither closes the menu nor opens another', async () => {
    const { ui, more } = inRoot();
    more.setAttribute('aria-haspopup', 'menu');
    more.addEventListener('click', () => openMenu({ below: more }, one));
    const uninstall = createRoot((d) => {
      installMenuPress(ui);
      return d;
    });
    await tap(more, 'pen');
    expect(menus()).toHaveLength(1);
    await tap(more, 'pen');
    expect(menus()).toHaveLength(0);
    uninstall();
  });

  it('a right press on what it opened from is a press elsewhere: its own menu takes the place', () => {
    const { ui, more } = inRoot();
    ui.addEventListener('contextmenu', (e) => openMenu({ x: e.clientX, y: e.clientY }, one, { from: ui }));
    openMenu({ below: more }, one);
    more.dispatchEvent(new PointerEvent('pointerdown', { bubbles: true, button: 2 }));
    expect(menus()).toHaveLength(0);
    more.dispatchEvent(new MouseEvent('contextmenu', { bubbles: true, cancelable: true, button: 2 }));
    expect(menus()).toHaveLength(1);
  });

  it('nothing opens by, or from, what is not in the document', () => {
    const { ui, more } = inRoot();
    more.remove();
    const onClose = vi.fn();
    for (const at of [{ below: more }, { below: () => more }, { x: 5, y: 5 }]) {
      expect(openMenu(at, one, { from: more, onClose }).closed).toBe(true);
      expect(document.querySelectorAll('[role="menu"]')).toHaveLength(0);
    }
    expect(onClose).toHaveBeenCalledTimes(3);
    // what it is by is asked for, though what it was opened from was made again
    const next = document.createElement('button');
    ui.append(next);
    expect(openMenu({ below: () => next }, one, { from: more }).closed).toBe(false);
  });

  it('what it opened from never has two: another takes its place', () => {
    const { more } = inRoot();
    const onClose = vi.fn();
    openMenu({ below: more }, one, { onClose });
    const close = openMenu({ below: more }, one);
    expect(menus()).toHaveLength(1);
    expect(onClose).toHaveBeenCalledOnce();
    expect(more.getAttribute('aria-expanded')).toBe('true');
    close();
    expect(more.hasAttribute('aria-expanded')).toBe(false);
  });

  it('its button drawn anew, it stays by the new one: marked, a press on it closes, the focus goes back to it', async () => {
    const { list, more } = inRoot();
    more.dataset.key = 'a';
    const find = () => list.querySelector<HTMLElement>('[data-key="a"]') ?? undefined;
    const redraw = () => {
      const next = document.createElement('button');
      next.dataset.key = 'a';
      next.getBoundingClientRect = () =>
        ({ left: 0, top: 50, right: 20, bottom: 70, width: 20, height: 20 }) as DOMRect;
      find()!.replaceWith(next);
      return next;
    };
    more.focus();
    const close = openMenu({ below: find }, one);
    let now = redraw();
    await Promise.resolve();
    now = redraw();
    await Promise.resolve();
    expect(menus()).toHaveLength(1);
    expect(now.getAttribute('aria-expanded')).toBe('true');
    close();
    expect(document.activeElement).toBe(now);
    expect(now.hasAttribute('aria-expanded')).toBe(false);
    now.addEventListener('click', () => openMenu({ below: find }, one));
    openMenu({ below: find }, one);
    await tap(now);
    expect(menus()).toHaveLength(0);
  });

  it('its close says that it is closed: at once, where its button is out of sight or not found', () => {
    const { more } = inRoot();
    const onClose = vi.fn();
    const none = openMenu({ below: () => undefined }, one, { onClose });
    expect([none.closed, menus().length, onClose.mock.calls.length]).toEqual([true, 0, 1]);
    more.getBoundingClientRect = () =>
      ({ left: 0, top: -50, right: 20, bottom: -30, width: 20, height: 20 }) as DOMRect;
    const away = openMenu({ below: more }, one, { onClose });
    expect([away.closed, menus().length, onClose.mock.calls.length]).toEqual([true, 0, 2]);
    // the next one is not taken for the spent one's
    more.getBoundingClientRect = () => ({ left: 0, top: 50, right: 20, bottom: 70, width: 20, height: 20 }) as DOMRect;
    const open = openMenu({ below: more }, one);
    expect([open.closed, menus().length]).toEqual([false, 1]);
    open();
    expect(open.closed).toBe(true);
  });

  it('by a key from a button out of sight, the button comes into view first; that scroll closes nothing', () => {
    const { list, more } = inRoot();
    let top = -50;
    more.getBoundingClientRect = () =>
      ({ left: 0, top, right: 20, bottom: top + 20, width: 20, height: 20 }) as DOMRect;
    more.scrollIntoView = vi.fn(() => {
      top = 10;
    });
    const frames: ((t: number) => void)[] = [];
    vi.stubGlobal('requestAnimationFrame', (fn: (t: number) => void) => frames.push(fn));
    const close = openMenu({ below: more }, one);
    expect(more.scrollIntoView).toHaveBeenCalledOnce();
    list.dispatchEvent(new Event('scroll'));
    expect(menus()).toHaveLength(1);
    for (const f of frames.splice(0)) f(0);
    list.dispatchEvent(new Event('scroll'));
    expect([close.closed, menus().length]).toEqual([true, 0]);
    vi.unstubAllGlobals();
  });
});

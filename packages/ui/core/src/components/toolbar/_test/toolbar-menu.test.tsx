/** @vitest-environment jsdom */
/** @jsxImportSource @molstar/ui/dom */

/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

import { derive, State } from '@molstar/core/reactive';
import { describe, expect, it, vi } from 'vitest';
import { createRoot, delegateEvents, DomProbe, flush, render, ViewScope } from '../../../dom/index.js';
import { AimStopMs, installMenuPress } from '../../context-menu/context-menu.js';
import { styleText } from '../../../styles/registry.js';
import { state } from '../../../state.js';
import { countListeners, hover } from '../../../testing/gestures.js';
import { MenuCloseDelayMs, MenuHoldMs, Toolbar } from '../toolbar.js';
import type { IconRef } from '../../icon/icon.js';
import type { MenuItem } from '../../context-menu/context-menu.js';
import { disposeMounts, groups, key, levels, mount, out, over, settle, toolbarFixtures } from './toolbar-kit.js';

// A toolbar button's menu (the menu button pattern), its rows, a choice's first focus, a second press, a submenu.

toolbarFixtures();

describe('Toolbar: the menu button pattern', () => {
  // the key hint's consumers: this menu (the viewer's view menu: Measure's M, Export's mod+E) and the shared menu
  it('a row\'s key hint written with "mod" shows as this platform says it, never "mod"', async () => {
    const rows: MenuItem[] = [
      { id: 'spin', label: 'Spin', group: 'view', run: vi.fn() },
      { id: 'export', label: 'Export image', group: 'look', keys: 'mod+E', run: vi.fn() },
      { id: 'del', label: 'Remove', group: 'look', hint: 'Delete', run: vi.fn() },
    ];
    const t = mount({ groups: groups({ select: { menu: rows } }) });
    const select = t.button('Select');
    select.focus();
    key(select, 'ArrowDown');
    await settle();
    // a key in its `kbd`, a value in its quiet text; a row with neither has none
    const hints = t.rows().map((r) => r.querySelector('kbd, [class*="hint"]')?.textContent ?? '');
    expect(hints[0]).toBe('');
    expect(['⌘E', 'Ctrl+E']).toContain(hints[1]);
    // a value hint shown as it is (only `keys` is a key)
    expect(hints[2]).toBe('Delete');
    // one divider: between the two groups only
    expect(t.menu()!.querySelectorAll('[role="separator"]')).toHaveLength(1);
    key(document.activeElement!, 'Escape');
    flush();
  });

  it('the open menu follows its button when it moves with nothing scrolled or resized', async () => {
    const t = mount({ groups: groups() });
    const select = t.button('Select');
    let left = 40;
    select.getBoundingClientRect = () => new DOMRect(left, 20, 28, 28);
    select.focus();
    key(select, 'ArrowDown');
    await settle();
    const layer = t.menu()!.closest<HTMLElement>('[popover]')!;
    const before = Number.parseFloat(layer.style.left);
    // what the menu ran put a button before it
    left = 140;
    await new Promise((r) => requestAnimationFrame(r));
    await new Promise((r) => requestAnimationFrame(r));
    expect(Number.parseFloat(layer.style.left)).toBe(before + 100);
    // at rest it is not written again
    const written = vi.spyOn(layer.style, 'left', 'set');
    await new Promise((r) => requestAnimationFrame(r));
    await new Promise((r) => requestAnimationFrame(r));
    expect(written).not.toHaveBeenCalled();
    key(document.activeElement!, 'Escape');
    flush();
  });

  it('↓ opens the menu at its first item; Esc closes it and the focus goes back to the button', async () => {
    const t = mount({ groups: groups() });
    const select = t.button('Select');
    expect(select.getAttribute('aria-haspopup')).toBe('menu');
    expect(select.getAttribute('aria-expanded')).toBe('false');
    expect(select.querySelector('[class*="mark"]')).not.toBeNull();
    // A button with a menu shows the menu, not a tooltip.
    expect(select.dataset.tip).toBeUndefined();
    select.focus();
    key(select, 'ArrowDown');
    await settle();
    expect(select.getAttribute('aria-expanded')).toBe('true');
    expect(t.menu()?.getAttribute('aria-label')).toBe('Select');
    expect(document.activeElement).toBe(t.rows()[0]);
    key(document.activeElement!, 'ArrowDown');
    expect(document.activeElement).toBe(t.rows()[1]);
    key(document.activeElement!, 'Escape');
    flush();
    expect(t.menu()).toBeNull();
    expect(select.getAttribute('aria-expanded')).toBe('false');
    expect(document.activeElement).toBe(select);
  });

  it('Tab in the menu closes it, the focus on its button first (Tab goes on from the bar); Esc on the button closes it', async () => {
    const t = mount({ groups: groups() });
    const select = t.button('Select');
    select.focus();
    key(select, 'ArrowDown');
    await settle();
    expect(document.activeElement).toBe(t.rows()[0]);
    key(t.rows()[0], 'Tab');
    expect(document.activeElement).toBe(select);
    flush();
    expect(t.menu()).toBeNull();
    over(select);
    await settle();
    expect(t.menu()).not.toBeNull();
    key(select, 'Escape');
    flush();
    expect(t.menu()).toBeNull();
  });

  it('Enter or Space (a click from the keyboard) opens a button that only holds a menu; a button with its own action runs it', async () => {
    const run = vi.fn();
    const t = mount({ groups: groups({ expand: { run, menu: levels } }) });
    const select = t.button('Select');
    select.focus();
    select.click();
    await settle();
    expect(document.activeElement).toBe(t.rows()[0]);
    const expand = t.button('Expand');
    expand.click();
    await settle();
    expect(run).toHaveBeenCalledWith(expand);
    expect(t.menu()).toBeNull();
  });

  it('opens on hover and closes a moment after the pointer leaves, staying while the pointer is over the menu', async () => {
    vi.useFakeTimers();
    const t = mount({ groups: groups() });
    const select = t.button('Select');
    over(select);
    await settle();
    expect(t.menu()).not.toBeNull();
    expect(select.getAttribute('aria-expanded')).toBe('true');
    // Out of the button into the menu: it stays.
    out(select, t.rows()[0]);
    over(t.rows()[0], select);
    vi.advanceTimersByTime(MenuCloseDelayMs * 2);
    expect(t.menu()).not.toBeNull();
    // Out of the menu, and out of the bar: it closes after the delay.
    out(t.rows()[0], document.body);
    vi.advanceTimersByTime(MenuCloseDelayMs - 10);
    expect(t.menu()).not.toBeNull();
    // Back in time: kept.
    over(select, document.body);
    vi.advanceTimersByTime(MenuCloseDelayMs * 2);
    expect(t.menu()).not.toBeNull();
    out(select, document.body);
    vi.advanceTimersByTime(MenuCloseDelayMs);
    flush();
    expect(t.menu()).toBeNull();
    expect(select.getAttribute('aria-expanded')).toBe('false');
  });

  it('opens nothing under a pointer that did not move: after Escape or a run closed it, or as the bar came (input §1)', async () => {
    const at = { clientX: 40, clientY: 40 };
    const pointer = (type: string, el: Element, x = 40) =>
      el.dispatchEvent(new PointerEvent(type, { bubbles: true, pointerType: 'mouse', ...at, clientX: x }));
    const t = mount({ groups: groups() });
    const select = t.button('Select');
    hover(document.body, at);
    // the bar came under the pointer: some browsers send a move with it, at the same place
    pointer('pointerover', select);
    pointer('pointermove', select);
    await settle();
    expect(t.menu()).toBeNull();
    pointer('pointermove', select, 41);
    await settle();
    expect(t.menu()).not.toBeNull();
    key(select, 'Escape');
    await settle();
    pointer('pointerover', select, 41);
    await settle();
    expect(t.menu()).toBeNull();
    pointer('pointermove', document.body, 90);
    pointer('pointerover', select);
    await settle();
    expect(t.menu()).not.toBeNull();
  });

  it('a tap opens the menu with the button’s own action first, and a second tap closes it', async () => {
    const run = vi.fn();
    const t = mount({ groups: groups({ select: { run } }) });
    const select = t.button('Select');
    select.dispatchEvent(new PointerEvent('pointerdown', { bubbles: true, pointerType: 'touch' }));
    select.dispatchEvent(new MouseEvent('click', { bubbles: true, detail: 1 }));
    await settle();
    expect(run).not.toHaveBeenCalled();
    const rows = t.rows();
    expect(rows.map((r) => r.textContent)).toEqual(['Select', 'Point', 'Group']);
    (rows[0] as HTMLElement).click();
    expect(run).toHaveBeenCalledTimes(1);
    expect(t.menu()).toBeNull();
    select.dispatchEvent(new PointerEvent('pointerdown', { bubbles: true, pointerType: 'touch' }));
    select.dispatchEvent(new MouseEvent('click', { bubbles: true, detail: 1 }));
    await settle();
    expect(t.menu()).not.toBeNull();
    select.dispatchEvent(new PointerEvent('pointerdown', { bubbles: true, pointerType: 'touch' }));
    select.dispatchEvent(new MouseEvent('click', { bubbles: true, detail: 1 }));
    await settle();
    expect(t.menu()).toBeNull();
  });

  it('a press on the corner mark opens the menu of a button with its own action, which does not run', async () => {
    const run = vi.fn();
    const t = mount({ groups: groups({ select: { run } }) });
    const mark = t.button('Select').querySelector('[data-toolbar-mark]')!;
    mark.dispatchEvent(new MouseEvent('click', { bubbles: true, detail: 1 }));
    await settle();
    expect(run).not.toHaveBeenCalled();
    expect(t.rows().map((r) => r.textContent)).toEqual(['Point', 'Group']);
    t.button('Select').dispatchEvent(new MouseEvent('click', { bubbles: true, detail: 1 }));
    expect(run).toHaveBeenCalledTimes(1);
  });

  it('a press held opens the menu, and the click that ends it does not run', async () => {
    vi.useFakeTimers();
    const run = vi.fn();
    const t = mount({ groups: groups({ select: { run } }) });
    const select = t.button('Select');
    select.dispatchEvent(new PointerEvent('pointerdown', { bubbles: true, pointerType: 'touch' }));
    vi.advanceTimersByTime(MenuHoldMs);
    await settle();
    expect(t.menu()).not.toBeNull();
    select.dispatchEvent(new PointerEvent('pointerup', { bubbles: true, pointerType: 'touch' }));
    select.dispatchEvent(new MouseEvent('click', { bubbles: true, detail: 1 }));
    await settle();
    expect(run).not.toHaveBeenCalled();
    expect(t.menu()).not.toBeNull();
    // A short press runs.
    t.button('Rotate').dispatchEvent(new PointerEvent('pointerdown', { bubbles: true }));
    select.dispatchEvent(new PointerEvent('pointerdown', { bubbles: true }));
    vi.advanceTimersByTime(MenuHoldMs / 2);
    select.dispatchEvent(new PointerEvent('pointerup', { bubbles: true }));
    select.dispatchEvent(new MouseEvent('click', { bubbles: true, detail: 1 }));
    vi.advanceTimersByTime(MenuHoldMs);
    expect(run).toHaveBeenCalledTimes(1);
  });

  it('keeps its own press where menus open on the press (the shell’s): a split button holds, a menu-only one waits', async () => {
    vi.useFakeTimers();
    const run = vi.fn();
    const t = mount({ groups: groups({ select: { run } }) });
    const off = createRoot((dispose) => {
      installMenuPress(t.container);
      return dispose;
    });
    try {
      const mouse = (el: Element, type: string) =>
        el.dispatchEvent(new PointerEvent(type, { bubbles: true, cancelable: true, button: 0, pointerType: 'mouse' }));
      const click = (el: Element) => el.dispatchEvent(new MouseEvent('click', { bubbles: true, detail: 1 }));
      // a split button (run and menu): the press runs nothing; held, its menu; the click that ends it runs nothing
      const select = t.button('Select');
      mouse(select, 'pointerdown');
      expect(run, 'the press is the toolbar’s, not a click').not.toHaveBeenCalled();
      vi.advanceTimersByTime(MenuHoldMs);
      await settle();
      expect(t.menu()).not.toBeNull();
      mouse(select, 'pointerup');
      click(select);
      vi.advanceTimersByTime(1);
      expect(run).not.toHaveBeenCalled();
      // the next quick press runs once
      mouse(select, 'pointerdown');
      mouse(select, 'pointerup');
      click(select);
      vi.advanceTimersByTime(MenuHoldMs);
      expect(run).toHaveBeenCalledTimes(1);
      // a menu-only button: its press opens nothing by a synthetic click (no focus taken into a menu)
      const only = mount({ groups: groups() });
      const off2 = createRoot((dispose) => {
        installMenuPress(only.container);
        return dispose;
      });
      mouse(only.button('Select'), 'pointerdown');
      await settle();
      expect(only.menu()?.contains(document.activeElement) ?? false).toBe(false);
      off2();
    } finally {
      off();
    }
  });

  it("a badge on the corner follows its state and takes the mark's place; a mouse click on it runs the button, a tap opens the menu", async () => {
    const level = state<'circle' | 'hexagon' | undefined>('hexagon');
    const run = vi.fn();
    const t = mount({ groups: groups({ select: { run, badge: level } }) });
    const select = t.button('Select');
    const badge = select.querySelector<HTMLElement>('[data-toolbar-mark]')!;
    expect(select.querySelectorAll('[data-toolbar-mark]').length).toBe(1);
    expect(badge.querySelector('svg')).not.toBeNull();
    expect(select.hasAttribute('data-badged')).toBe(true);
    level.set(undefined);
    flush();
    expect(badge.querySelector('svg')).toBeNull();
    expect(select.hasAttribute('data-badged')).toBe(false);
    // without one, the mark: the button says it has a menu either way
    const mark = () => select.querySelector('[data-toolbar-mark]:not([data-toolbar-badge])');
    expect(mark()).not.toBeNull();
    level.set('circle');
    flush();
    expect(mark()).toBeNull();
    // a mouse click on the badge is a click on the button: the mode runs
    badge.dispatchEvent(new MouseEvent('click', { bubbles: true, detail: 1 }));
    await settle();
    expect(run).toHaveBeenCalledTimes(1);
    // a tap on it opens the menu, the mode not run
    badge.dispatchEvent(new PointerEvent('pointerdown', { bubbles: true, pointerType: 'touch' }));
    badge.dispatchEvent(new MouseEvent('click', { bubbles: true, detail: 1 }));
    await settle();
    expect(run).toHaveBeenCalledTimes(1);
    expect(t.menu()).not.toBeNull();
  });

  it('closes on a press outside it and its button', async () => {
    const t = mount({ groups: groups() });
    over(t.button('Select'));
    await settle();
    t.menu()!.dispatchEvent(new PointerEvent('pointerdown', { bubbles: true }));
    expect(t.menu()).not.toBeNull();
    document.body.dispatchEvent(new PointerEvent('pointerdown', { bubbles: true }));
    flush();
    expect(t.menu()).toBeNull();
  });
});

describe('Toolbar: menu rows', () => {
  it('a choice row is a menuitemradio, checked by its state; a toggle a menuitemcheckbox with a check', async () => {
    const level = state('point');
    const ghost = state(false);
    const pick = vi.fn((id: string) => level.set(id));
    const rows: MenuItem[] = ['point', 'group', 'row'].map((id) => ({
      id,
      label: id,
      group: 'level',
      choice: true,
      on: derive(level, (v) => v === id),
      run: () => pick(id),
    }));
    rows.push({
      id: 'ghost',
      label: 'Ghost',
      group: 'all',
      heading: 'All instances',
      on: ghost,
      run: () => ghost.set(!ghost.value),
    });
    const t = mount({ groups: groups({ select: { menu: rows } }) });
    over(t.button('Select'));
    await settle();
    const [first, second, , g] = t.rows();
    expect(first.getAttribute('role')).toBe('menuitemradio');
    expect(first.getAttribute('aria-checked')).toBe('true');
    expect(second.getAttribute('aria-checked')).toBe('false');
    expect(g.getAttribute('role')).toBe('menuitemcheckbox');
    expect(g.getAttribute('aria-checked')).toBe('false');
    expect(g.querySelector('[class*="check"]')).not.toBeNull();
    // The second group is headed, not divided.
    expect(t.menu()!.querySelector('[class*="heading"]')?.textContent).toBe('All instances');
    expect(t.menu()!.querySelector('[role="separator"]')).toBeNull();
    (second as HTMLElement).click();
    expect(pick).toHaveBeenCalledWith('group');
    expect(t.menu()).toBeNull();
    over(t.button('Select'));
    await settle();
    expect(t.rows()[0].getAttribute('aria-checked')).toBe('false');
    expect(t.rows()[1].getAttribute('aria-checked')).toBe('true');
  });

  it('a submenu opens beside its row by → at its first item, ← closes it back to its row; hover opens and moves on', async () => {
    const run = vi.fn();
    const rows: MenuItem[] = [
      { id: 'a', label: 'Plain', group: 'x' },
      { id: 'more', label: 'More', group: 'y', items: [{ id: 'deep', label: 'Deep', run }] },
    ];
    const t = mount({ groups: groups({ select: { menu: rows } }) });
    const select = t.button('Select');
    select.focus();
    key(select, 'ArrowDown');
    await settle();
    expect(t.menu()!.querySelector('[role="separator"]')).not.toBeNull();
    const [, more] = t.rows();
    expect(more.getAttribute('aria-haspopup')).toBe('menu');
    key(t.rows()[0], 'ArrowDown');
    expect(document.activeElement).toBe(more);
    key(more, 'ArrowRight');
    await settle();
    expect(t.menus()).toHaveLength(2);
    expect(more.getAttribute('aria-expanded')).toBe('true');
    const sub = t.menus()[1];
    // named by the row it opened from
    expect(document.getElementById(sub.getAttribute('aria-labelledby')!)).toBe(more);
    expect(document.activeElement).toBe(t.rows(sub)[0]);
    key(document.activeElement!, 'ArrowLeft');
    flush();
    expect(t.menus()).toHaveLength(1);
    expect(document.activeElement).toBe(more);
    expect(t.menu()).not.toBeNull();
    // Hover: the submenu row opens it, another row closes it.
    over(more);
    flush();
    expect(t.menus()).toHaveLength(2);
    over(t.rows()[0]);
    flush();
    expect(t.menus()).toHaveLength(1);
    // A sub row runs and closes the whole menu.
    over(more);
    flush();
    (t.rows(t.menus()[1])[0] as HTMLElement).click();
    expect(run).toHaveBeenCalledTimes(1);
    expect(t.menu()).toBeNull();
  });

  it('Esc in a submenu closes only it; Tab there closes the whole menu; ← goes back on either side', async () => {
    const rows: MenuItem[] = [{ id: 'more', label: 'More', items: [{ id: 'deep', label: 'Deep', run: () => {} }] }];
    const t = mount({ groups: groups({ select: { menu: rows } }) });
    const select = t.button('Select');
    select.focus();
    key(select, 'ArrowDown');
    await settle();
    const [more] = t.rows();
    key(more, 'ArrowRight');
    await settle();
    expect(t.menus()).toHaveLength(2);
    key(document.activeElement!, 'Escape');
    flush();
    expect(t.menus()).toHaveLength(1);
    expect(document.activeElement).toBe(more);
    key(more, 'ArrowRight');
    await settle();
    key(document.activeElement!, 'Tab');
    expect(document.activeElement).toBe(select);
    flush();
    expect(t.menu()).toBeNull();

    // At the window's right edge the submenu flips to the left (the side with room beside the menu, context-menu §2):
    // the keys are the same, → on a row without a submenu does nothing, ← goes back.
    key(select, 'ArrowDown');
    await settle();
    const row = t.rows()[0] as HTMLElement;
    t.menu()!.getBoundingClientRect = () =>
      ({ top: 0, bottom: 20, left: 1000, right: 1020, width: 20, height: 20, x: 1000, y: 0 }) as DOMRect;
    key(row, 'ArrowRight');
    await settle();
    const sub = t.menus()[1];
    expect(sub.closest<HTMLElement>('[popover]')!.dataset.side).toBe('left');
    key(document.activeElement!, 'ArrowRight');
    flush();
    expect(t.menus()).toHaveLength(2);
    key(document.activeElement!, 'ArrowLeft');
    flush();
    expect(t.menus()).toHaveLength(1);
    expect(document.activeElement).toBe(row);
  });

  it('a disabled button is dimmed by the toolbar itself (its text token is too near the enabled one)', () => {
    // the registered sheet keeps the nesting: the first `&[aria-disabled="true"]` block after the button's class
    const css = styleText();
    const at = css.indexOf('.msui-toolbar-button {');
    const rule = /&\[aria-disabled="true"\] \{([^}]*)\}/.exec(css.slice(at))?.[1];
    expect(rule).toMatch(/opacity:\s*0?\.[3-6]/);
  });

  it('a disabled button and a disabled row do not run; their reasons are in their tooltips', async () => {
    const run = vi.fn();
    const rowRun = vi.fn();
    const off = state<string | undefined>('Nothing to focus');
    const t = mount({
      groups: [
        {
          id: 'g',
          items: [
            { id: 'f', icon: 'focus', label: 'Focus', reason: off, run },
            {
              id: 'm',
              icon: 'ellipsis',
              label: 'More',
              menu: [
                { id: 'x', label: 'Export', reason: 'Nothing loaded', run: rowRun },
                { id: 'y', label: 'Other', run: () => {} },
              ],
            },
          ],
        },
      ],
    });
    const focus = t.button('Focus');
    expect(focus.getAttribute('aria-disabled')).toBe('true');
    expect(focus.dataset.tip).toBe('Focus: Nothing to focus');
    // The reason, for assistive technology too.
    expect(focus.getAttribute('aria-description')).toBe('Nothing to focus');
    focus.click();
    expect(run).not.toHaveBeenCalled();
    off.set(undefined);
    flush();
    expect(focus.hasAttribute('aria-disabled')).toBe(false);
    expect(focus.hasAttribute('aria-description')).toBe(false);
    expect(focus.dataset.tip).toBe('Focus');
    focus.click();
    expect(run).toHaveBeenCalledTimes(1);
    const more = t.button('More');
    more.focus();
    key(more, 'ArrowDown');
    await settle();
    const [x, y] = t.rows();
    expect(x.getAttribute('aria-disabled')).toBe('true');
    expect((x as HTMLElement).dataset.tip).toBe('Nothing loaded');
    expect(x.getAttribute('aria-description')).toBe('Nothing loaded');
    // It opens on the first usable row; the arrows reach the disabled one (APG menus: its reason is read).
    expect(document.activeElement).toBe(y);
    key(y, 'ArrowUp');
    expect(document.activeElement).toBe(x);
    (x as HTMLElement).click();
    expect(rowRun).not.toHaveBeenCalled();
    expect(t.menu()).not.toBeNull();
  });

  it('its icon and its name follow their states', () => {
    const icon = state<IconRef>('sun');
    const label = state('Light theme');
    const t = mount({ groups: [{ id: 'g', items: [{ id: 't', icon, label, run: () => {} }] }] });
    const [b] = t.buttons();
    expect(b.getAttribute('aria-label')).toBe('Light theme');
    const svg = b.querySelector('svg')!;
    icon.set('moon');
    label.set('Dark theme');
    flush();
    expect(b.getAttribute('aria-label')).toBe('Dark theme');
    expect(b.dataset.tip).toBe('Dark theme');
    expect(b.querySelector('svg')).not.toBe(svg);
  });

  it('a toggle is aria-pressed by its state', () => {
    const on = state(false);
    const t = mount({ groups: groups({ rotate: { on } }) });
    const rotate = t.button('Rotate');
    expect(rotate.getAttribute('aria-pressed')).toBe('false');
    on.set(true);
    flush();
    expect(rotate.getAttribute('aria-pressed')).toBe('true');
  });
});

describe('Toolbar: one menu level with the context menu (context-menu §1, §2)', () => {
  it('menu aim: a diagonal toward a submenu over another row keeps it; a stop, or a move straight down, switches', async () => {
    vi.useFakeTimers();
    // the flyout right of the menu, from y 0 to 100; the menu's rows at x 50
    const Flyout = { left: 200, right: 360, top: 0, bottom: 100, width: 160, height: 100 } as DOMRect;
    const rect = vi.spyOn(Element.prototype, 'getBoundingClientRect').mockImplementation(function (this: Element) {
      return (
        this.id.startsWith('msui-cm-sub') ? Flyout : { left: 0, right: 0, top: 0, bottom: 0, width: 0, height: 0 }
      ) as DOMRect;
    });
    try {
      const rows: MenuItem[] = [
        { id: 'reset', label: 'Reset', group: 'a', items: [{ id: 'fit', label: 'Fit', run: vi.fn() }] },
        { id: 'expand', label: 'Expand', group: 'a', run: vi.fn() },
        { id: 'spin', label: 'Spin', group: 'a', run: vi.fn() },
      ];
      const t = mount({ groups: groups({ select: { menu: rows } }) });
      over(t.button('Select'));
      await settle();
      const row = (i: number) => t.rows()[i] as HTMLElement;
      const move = (el: Element, x: number, y: number) => {
        el.dispatchEvent(
          new PointerEvent('pointerover', { bubbles: true, pointerType: 'mouse', clientX: x, clientY: y }),
        );
        el.dispatchEvent(
          new PointerEvent('pointermove', { bubbles: true, pointerType: 'mouse', clientX: x, clientY: y }),
        );
      };
      // the pointer comes to Reset: its submenu opens at once (the menu itself opened on hover)
      move(row(0), 50, 10);
      expect(t.menus()).toHaveLength(2);
      // a diagonal toward it over Expand: kept while moving
      move(row(1), 80, 25);
      vi.advanceTimersByTime(AimStopMs - 10);
      move(row(1), 110, 35);
      vi.advanceTimersByTime(AimStopMs - 10);
      expect(t.menus(), 'kept while aiming').toHaveLength(2);
      // the pointer stops on Expand: Expand takes over
      vi.advanceTimersByTime(20);
      expect(t.menus(), 'switched once still').toHaveLength(1);
      // opened again, then straight down onto Spin: switched at once
      move(row(0), 50, 10);
      expect(t.menus()).toHaveLength(2);
      move(row(2), 50, 60);
      expect(t.menus(), 'switched on a turn away').toHaveLength(1);
    } finally {
      rect.mockRestore();
    }
  });

  describe('a flyout and its row (context-menu §2)', () => {
    const rows: MenuItem[] = [
      {
        id: 'more',
        label: 'More',
        items: [{ id: 'deeper', label: 'Deeper', items: [{ id: 'deep', label: 'Deep', run: vi.fn() }] }],
      },
    ];
    const box = (left: number, top: number, width: number, height: number) =>
      ({ left, top, right: left + width, bottom: top + height, width, height }) as DOMRect;
    /** Two flyouts open, the focus in the last; `at` where the first level is, `rowTop` where the first flyout's row is. */
    const opened = async () => {
      const t = mount({ groups: groups({ select: { menu: rows } }) });
      const select = t.button('Select');
      select.focus();
      key(select, 'ArrowDown');
      await settle();
      const place = { left: 100, rowTop: 80 };
      t.menu()!.getBoundingClientRect = () => box(place.left, 50, 200, 100);
      const more = document.activeElement as HTMLElement;
      more.getBoundingClientRect = () => box(place.left + 6, 60, 188, 24);
      key(more, 'ArrowRight');
      await settle();
      const deeper = document.activeElement as HTMLElement;
      t.menus()[1].style.overflowY = 'auto';
      t.menus()[1].getBoundingClientRect = () => box(place.left + 202, 54, 200, 100);
      deeper.getBoundingClientRect = () => box(place.left + 208, place.rowTop, 188, 24);
      key(deeper, 'ArrowRight');
      await settle();
      expect(t.menus()).toHaveLength(3);
      return { t, place, more, deeper };
    };

    it('follows it: the window resized or scrolled, the first level placed again by its floating layer', async () => {
      const { t, place } = await opened();
      const at = () => t.menus()[1].style.transform;
      expect(at()).toBe('translate(302px, 54px)');
      const triggers = [
        () => window.dispatchEvent(new Event('resize')),
        () => document.dispatchEvent(new Event('scroll')),
      ];
      for (const [i, move] of triggers.entries()) {
        place.left = 100 + 10 * (i + 1);
        move();
        expect(at()).toBe(`translate(${302 + 10 * (i + 1)}px, 54px)`);
        expect(t.menus()).toHaveLength(3);
      }
    });

    it('closes as its row is scrolled out of its level, the focus back on the row, the levels before it open', async () => {
      const { t, place, deeper } = await opened();
      place.rowTop = 20;
      t.menus()[1].dispatchEvent(new Event('scroll'));
      await settle();
      expect(t.menus()).toHaveLength(2);
      expect(document.activeElement).toBe(deeper);
    });

    it('closes as its row goes, the menu open', async () => {
      const { t, more } = await opened();
      more.remove();
      await settle();
      expect(t.menus()).toHaveLength(1);
    });

    it('another panel’s scroll moves nothing', async () => {
      const { t, place } = await opened();
      const panel = document.createElement('div');
      document.body.append(panel);
      place.left = 300;
      panel.dispatchEvent(new Event('scroll'));
      expect(t.menus()).toHaveLength(3);
      expect(t.menus()[1].style.transform).toBe('translate(302px, 54px)');
    });
  });

  it('a touch over a row opens no submenu (hover is a mouse’s); a mouse over it does', async () => {
    const rows: MenuItem[] = [{ id: 'more', label: 'More', items: [{ id: 'deep', label: 'Deep', run: vi.fn() }] }];
    const t = mount({ groups: groups({ select: { menu: rows } }) });
    over(t.button('Select'));
    await settle();
    const more = t.rows()[0];
    for (const pointerType of ['touch', 'pen'])
      more.dispatchEvent(new PointerEvent('pointerover', { bubbles: true, pointerType }));
    flush();
    expect(t.menus()).toHaveLength(1);
    over(more);
    flush();
    expect(t.menus()).toHaveLength(2);
  });

  it('beside a vertical bar the arrow back closes the menu, the focus on its button; → on a row opens its submenu', async () => {
    const rows: MenuItem[] = [
      { id: 'plain', label: 'Plain', run: vi.fn() },
      { id: 'more', label: 'More', items: [{ id: 'deep', label: 'Deep', run: vi.fn() }] },
    ];
    const t = mount({ groups: groups({ select: { menu: rows } }), orientation: 'vertical' });
    const select = t.button('Select');
    select.focus();
    key(select, 'ArrowRight');
    await settle();
    expect(t.menu()!.closest<HTMLElement>('[popover]')!.dataset.side).toBe('right');
    expect(document.activeElement).toBe(t.rows()[0]);
    key(document.activeElement!, 'ArrowDown');
    key(document.activeElement!, 'ArrowRight');
    expect(t.menus()).toHaveLength(2);
    key(document.activeElement!, 'ArrowLeft');
    expect(t.menus()).toHaveLength(1);
    expect(document.activeElement).toBe(t.rows()[1]);
    key(document.activeElement!, 'ArrowLeft');
    flush();
    expect(t.menu()).toBeNull();
    expect(document.activeElement).toBe(select);
  });

  it('a row says a value as it is, and a group its heading; a check follows its state while the menu is open', async () => {
    const snap = state(false);
    const rows: MenuItem[] = [
      { id: 'size', label: 'Size', hint: '12 px', group: 'a', run: vi.fn() },
      { id: 'snap', label: 'Snap', group: 'b', heading: 'Grid', on: snap, run: vi.fn() },
    ];
    const t = mount({ groups: groups({ select: { menu: rows } }) });
    const select = t.button('Select');
    select.focus();
    key(select, 'ArrowDown');
    await settle();
    const [size, box] = t.rows();
    expect(size.textContent).toBe('Size12 px');
    expect(t.menu()!.querySelector('[class*="heading"]')?.textContent).toBe('Grid');
    expect(box.getAttribute('aria-checked')).toBe('false');
    snap.set(true);
    flush();
    expect(box.getAttribute('aria-checked')).toBe('true');
    expect(t.menu()).not.toBeNull();
  });
});

describe('Toolbar: runtime', () => {
  it('opening a menu renders the button that opens it and the one that closes, no other', async () => {
    const items = ['a', 'b', 'c', 'd', 'e'].map((id) => ({
      id,
      icon: 'ellipsis' as const,
      label: id,
      menu: [{ id: `${id}1`, label: `${id} 1`, run: () => {} }],
    }));
    // Set before rendering: the probe wraps what is made after it.
    let renders = 0;
    DomProbe.on = (kind) => {
      if (kind === 'render') renders++;
    };
    const t = mount({ groups: [{ id: 'g', items }] });
    renders = 0;
    over(t.button('a'));
    await settle();
    expect(renders).toBe(1);
    renders = 0;
    out(t.button('a'), t.button('c'));
    over(t.button('c'), t.button('a'));
    await settle();
    expect(t.button('c').getAttribute('aria-expanded')).toBe('true');
    expect(renders).toBe(2);
  });

  it('leaves no listener after dispose, and none on the document while paused', async () => {
    const container = document.createElement('div');
    document.body.append(container);
    delegateEvents(container);
    delegateEvents(document);
    const listeners = countListeners();
    try {
      const parent = new ViewScope();
      const dispose = render(() => <Toolbar groups={groups()} />, container, parent);
      const select = container.querySelector<HTMLElement>('[aria-haspopup="menu"]')!;
      over(select);
      await settle();
      expect(container.querySelector('[role="menu"]')).not.toBeNull();
      expect(listeners.count).toBeGreaterThan(0);
      parent.setActive(false);
      flush();
      // Paused: the menu closed, and nothing is attached.
      expect(container.querySelector('[role="menu"]')).toBeNull();
      expect(listeners.count).toBe(0);
      parent.setActive(true);
      expect(listeners.count).toBeGreaterThan(0);
      over(select);
      await settle();
      dispose();
      expect(listeners.count).toBe(0);
    } finally {
      listeners.stop();
    }
  });
});

describe('a choice menu opens with the focus on its checked row (from the keyboard or a press; none checked: the first)', () => {
  const choice = (checked?: 'point' | 'group'): MenuItem[] => [
    {
      id: 'point',
      label: 'Point',
      group: 'level',
      choice: true,
      on: new State(checked === 'point'),
      run: vi.fn(),
    },
    {
      id: 'group',
      label: 'Group',
      group: 'level',
      choice: true,
      on: new State(checked === 'group'),
      run: vi.fn(),
    },
    { id: 'more', label: 'More', group: 'other', run: vi.fn() },
  ];
  const label = () => document.activeElement?.textContent;

  it('↓ on the button: the checked row', async () => {
    const t = mount({ groups: groups({ select: { menu: choice('group') } }) });
    const select = t.button('Select');
    select.focus();
    key(select, 'ArrowDown');
    await settle();
    expect(label()).toBe('Group');
    expect(document.activeElement?.getAttribute('aria-checked')).toBe('true');
  });

  it('a press on a button that only holds the menu, or on the corner mark: the checked row', async () => {
    const t = mount({ groups: groups({ select: { menu: choice('group') } }) });
    t.button('Select').dispatchEvent(new MouseEvent('click', { bubbles: true, detail: 1 }));
    await settle();
    expect(t.menu()).not.toBeNull();
    expect(label()).toBe('Group');
    key(document.activeElement!, 'Escape');
    flush();
    const run = vi.fn();
    const u = mount({ groups: groups({ select: { run, menu: choice('group') } }) });
    u.button('Select')
      .querySelector('[data-toolbar-mark]')!
      .dispatchEvent(new MouseEvent('click', { bubbles: true, detail: 1 }));
    await settle();
    expect(run).not.toHaveBeenCalled();
    expect(label()).toBe('Group');
  });

  it('none checked: the first; a toggle on is not a choice (the first all the same)', async () => {
    const t = mount({ groups: groups({ select: { menu: choice() } }) });
    t.button('Select').dispatchEvent(new MouseEvent('click', { bubbles: true, detail: 1 }));
    await settle();
    expect(label()).toBe('Point');
    key(document.activeElement!, 'Escape');
    flush();
    const toggles: MenuItem[] = [
      { id: 'grid', label: 'Grid', on: new State(false), run: vi.fn() },
      { id: 'snap', label: 'Snap', on: new State(true), run: vi.fn() },
    ];
    const u = mount({ groups: groups({ select: { menu: toggles } }) });
    const select = u.button('Select');
    select.focus();
    key(select, 'ArrowDown');
    await settle();
    expect(label()).toBe('Grid');
  });

  it('opened by hover (a mouse passing): the focus stays where it was', async () => {
    const t = mount({ groups: groups({ select: { menu: choice('group') } }) });
    const rotate = t.button('Rotate');
    rotate.focus();
    over(t.button('Select'));
    await settle();
    expect(t.menu()).not.toBeNull();
    expect(document.activeElement).toBe(rotate);
  });
});

describe('a second press closes a menu its press opened (a mouse click, `detail: 1`)', () => {
  const click = (el: Element) => el.dispatchEvent(new MouseEvent('click', { bubbles: true, detail: 1 }));

  it('a button that only holds the menu: open, the focus in; again, closed, the focus back on the button', async () => {
    const t = mount({ groups: groups() });
    const select = t.button('Select');
    click(select);
    await settle();
    expect(t.menu()).not.toBeNull();
    expect(t.menu()!.contains(document.activeElement)).toBe(true);
    click(select);
    await settle();
    expect(t.menu()).toBeNull();
    expect(document.activeElement).toBe(select);
  });

  it('shown by hover, the first press enters it, the second closes it', async () => {
    const t = mount({ groups: groups() });
    const select = t.button('Select');
    over(select);
    await settle();
    expect(t.menu()).not.toBeNull();
    click(select);
    await settle();
    expect(t.menu()!.contains(document.activeElement)).toBe(true);
    click(select);
    await settle();
    expect(t.menu()).toBeNull();
    expect(document.activeElement).toBe(select);
  });

  it('the corner mark of a button with its own action: open, then closed, the focus back, the action never run', async () => {
    const run = vi.fn();
    const t = mount({ groups: groups({ select: { run } }) });
    const select = t.button('Select');
    const mark = select.querySelector('[data-toolbar-mark]')!;
    click(mark);
    await settle();
    expect(t.menu()).not.toBeNull();
    click(mark);
    await settle();
    expect(t.menu()).toBeNull();
    expect(document.activeElement).toBe(select);
    // shown by hover first: the mark's press enters it, the next closes it
    over(select);
    await settle();
    click(mark);
    await settle();
    expect(t.menu()!.contains(document.activeElement)).toBe(true);
    click(mark);
    await settle();
    expect(t.menu()).toBeNull();
    expect(document.activeElement).toBe(select);
    expect(run).not.toHaveBeenCalled();
  });
});

describe('a press on a submenu row (as a context menu’s flyout)', () => {
  const click = (el: Element) => el.dispatchEvent(new MouseEvent('click', { bubbles: true, detail: 1 }));

  it('the focus goes into the submenu only to a chosen row of a choice; else it stays on the row', async () => {
    const rows = (chosen: boolean): MenuItem[] => [
      { id: 'a', label: 'Plain', group: 'x', run: vi.fn() },
      {
        id: 'more',
        label: 'More',
        group: 'y',
        items: chosen
          ? [
              { id: 'p', label: 'P', choice: true, on: new State(false), run: vi.fn() },
              { id: 'q', label: 'Q', choice: true, on: new State(true), run: vi.fn() },
            ]
          : [{ id: 'deep', label: 'Deep', run: vi.fn() }],
      },
    ];
    for (const chosen of [false, true]) {
      document.body.innerHTML = '';
      const t = mount({ groups: groups({ select: { menu: rows(chosen) } }) });
      const select = t.button('Select');
      select.focus();
      key(select, 'ArrowDown');
      await settle();
      const more = t.rows()[1] as HTMLElement;
      more.focus();
      click(more);
      await settle();
      expect(t.menus(), String(chosen)).toHaveLength(2);
      if (chosen) expect(document.activeElement?.textContent).toBe('Q');
      else expect(document.activeElement).toBe(more);
    }
  });
});

describe('Toolbar fixtures', () => {
  it('a mount left undisposed has no timer and no open menu once the fixture cleans up', async () => {
    vi.useFakeTimers();
    const t = mount({ groups: groups() });
    over(t.button('Select'));
    await settle();
    expect(t.menu()).not.toBeNull();
    // the menu's close and a hold are on their timers
    out(t.button('Select'), document.body);
    expect(vi.getTimerCount()).toBeGreaterThan(0);
    disposeMounts();
    // the page's one frame tick, asked for by the open menu and empty now, runs out
    vi.advanceTimersByTime(20);
    expect(vi.getTimerCount()).toBe(0);
    expect(t.menu()).toBeNull();
  });
});

// @vitest-environment jsdom

/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

// The selection bar as the person meets it (viewer › Selection › Bar): hidden with nothing selected; the selection's
// words with its count (a press focuses it), its ✕, Color, Show as and Hide, each its command; one Tab stop; the
// selection's menu from ⋯ (Focus, Make a component…, Measure…, Clip…, More in Selection), above the bar. Recorded before
// the bar moved onto ui's `SelectionBar`; its order and parts are GATE 2's decided ones (question 2).

import type { StructPlugin } from '@molstar/struct-plugin';
import { afterAll, afterEach, beforeAll, describe, expect, it, vi } from 'vitest';
import { SelectionBarModel } from '../views/selection/selection-bar.js';
import { defaultPlugin, load1cbs, microtasks, mountViewer } from './fixture.js';

let plugin: StructPlugin;
type Mounted = Awaited<ReturnType<typeof mountViewer>>;
let m: Mounted;
let ran: { id: string; args: unknown }[] = [];
let stop: () => void;
beforeAll(async () => {
  plugin = await defaultPlugin();
  await load1cbs(plugin);
  m = await mountViewer(plugin);
  const sub = plugin.events.command.subscribe((e) => {
    if (e.id !== 'settings.set') ran.push({ id: e.id, args: e.args });
  });
  stop = () => sub.unsubscribe();
});
afterAll(async () => {
  stop();
  await m.close();
  await plugin.dispose();
});
afterEach(async () => {
  for (const menu of document.querySelectorAll('[role="menu"]'))
    menu.dispatchEvent(new KeyboardEvent('keydown', { key: 'Escape', bubbles: true }));
  await plugin.api.selection.clear();
  await settle();
  ran = [];
});

const settle = async () => {
  await m.viewer.settle();
  await microtasks();
};
const bar = () => m.el.querySelector<HTMLElement>('[data-selection-bar]');
/** A button of the bar by its words, its name or its tip. */
const button = (name: string) =>
  [...bar()!.querySelectorAll<HTMLButtonElement>('button')].find(
    (b) => b.textContent?.trim() === name || b.getAttribute('aria-label') === name || b.dataset.tip === name,
  );
const menuRows = () =>
  [...document.querySelectorAll<HTMLElement>('[role="menu"] [role^="menuitem"]')].map((r) => r.textContent?.trim());

describe('the selection bar', () => {
  it('hidden with nothing selected; the selection’s words with its count while something is', async () => {
    expect(bar()?.querySelector('button') ?? null).toBeNull();
    await plugin.api.selection.set({ target: 'A:10-17' });
    await settle();
    expect(bar()!.textContent).toContain('8 residues');
    await plugin.api.selection.set({ target: 'A:10' });
    await settle();
    expect(bar()!.textContent).toContain('ILE 10 A (8 atoms)');
    expect(bar()!.textContent).not.toContain('8 residues');
  });

  it('the words, its ✕ right after them, Color, Show as, Hide and Select mode labelled, then ⋯, in that order; each runs its command', async () => {
    // the decided order (GATE 2, question 2: the bar on ui's `SelectionBar`)
    await plugin.api.selection.set({ target: 'A:10-17' });
    await settle();
    const all = [...bar()!.querySelectorAll<HTMLButtonElement>('button')];
    const words = bar()!.querySelector<HTMLButtonElement>('[data-part="focus"]')!;
    const more = bar()!.querySelector<HTMLButtonElement>('button[aria-haspopup="menu"]')!;
    expect(all).toEqual([
      words,
      button('Clear the selection'),
      button('Color'),
      button('Show as'),
      button('Hide'),
      button('Select mode'),
      more,
    ]);
    // labelled buttons, no separators between them
    for (const name of ['Color', 'Show as', 'Hide', 'Select mode'])
      expect(button(name)!.textContent?.trim()).toBe(name);
    expect(bar()!.querySelector('[role="separator"]')).toBeNull();
    // what a press ran (opening the panel runs its own beside it)
    const press = async (name: string) => {
      ran = [];
      button(name)!.click();
      await settle();
      return ran;
    };
    expect(await press('Color')).toContainEqual({
      id: 'view.show-section',
      args: expect.objectContaining({ section: 'color' }),
    });
    expect(await press('Show as')).toContainEqual({
      id: 'view.show-section',
      args: expect.objectContaining({ section: 'show-as' }),
    });
    // Hide shows its run at once
    ran = [];
    button('Hide')!.click();
    await microtasks();
    expect(button('Hide')!.getAttribute('aria-busy')).toBe('true');
    await vi.waitFor(() => expect(ran.map((r) => r.id)).toContain('representation.hide'));
    await settle();
    expect(button('Hide')!.getAttribute('aria-busy')).not.toBe('true');
    // on Select a click selects already: the button goes, back with Interact
    expect(await press('Select mode')).toEqual([{ id: 'selection.set-mode', args: { mode: 'select' } }]);
    expect(button('Select mode')).toBeUndefined();
    await plugin.api.selection.setMode({ mode: 'interact' });
    await settle();
    expect(button('Select mode')).toBeDefined();
    button('Clear the selection')!.click();
    await settle();
    expect(ran.some((r) => r.id === 'selection.clear')).toBe(true);
    expect(plugin.models.selection.summary.value.empty).toBe(true);
    // Restore in its place
    expect(bar()!.textContent).toContain('Selection cleared');
  });

  it('a press on the words focuses the selection', async () => {
    await plugin.api.selection.set({ target: 'A:10-17' });
    await settle();
    ran = [];
    bar()!.querySelector<HTMLButtonElement>('[data-part="focus"]')!.click();
    await settle();
    expect(ran).toContainEqual({ id: 'focus.set', args: expect.objectContaining({ target: 'selection' }) });
    await plugin.commands.run('focus.clear');
  });

  it('one Tab stop, the arrows between its buttons', async () => {
    await plugin.api.selection.set({ target: 'A:10-17' });
    await settle();
    const all = [...bar()!.querySelectorAll<HTMLButtonElement>('button')];
    expect(all.filter((b) => b.tabIndex === 0)).toHaveLength(1);
    all[0].focus();
    all[0].dispatchEvent(new KeyboardEvent('keydown', { key: 'ArrowRight', bubbles: true, cancelable: true }));
    await settle();
    expect(document.activeElement).toBe(button('Clear the selection'));
  });

  it('⋯’s menu opens above the bar, its first row ringed from the keyboard (none from the pointer)', async () => {
    await plugin.api.selection.set({ target: 'A:10-17' });
    await settle();
    const more = bar()!.querySelector<HTMLButtonElement>('button[aria-haspopup="menu"]')!;
    more.getBoundingClientRect = () =>
      ({ left: 100, right: 124, top: 500, bottom: 524, width: 24, height: 24, x: 100, y: 500, toJSON() {} }) as DOMRect;
    // a key's click (no press count)
    more.click();
    await settle();
    const menu = document.querySelector<HTMLElement>('[role="menu"]')!;
    const y = Number(/translate\([-\d.]+px, ([-\d.]+)px\)/.exec(menu.style.transform)?.[1]);
    expect(y).toBeLessThan(500);
    expect(document.activeElement).toBe(menu.querySelector('[role^="menuitem"]'));
    menu.dispatchEvent(new KeyboardEvent('keydown', { key: 'Escape', bubbles: true }));
    await settle();
    // the pointer's click: the menu itself takes the focus, no row
    more.dispatchEvent(new MouseEvent('click', { bubbles: true, detail: 1 }));
    await settle();
    const again = document.querySelector<HTMLElement>('[role="menu"]')!;
    expect(document.activeElement).toBe(again);
  });

  it('its ✕ from the keyboard empties it and gives the focus to the canvas', async () => {
    await plugin.api.selection.set({ target: 'A:10-17' });
    await settle();
    const clear = button('Clear the selection')!;
    clear.focus();
    clear.click();
    await settle();
    expect(plugin.models.selection.summary.value.empty).toBe(true);
    expect(document.activeElement).toBe(m.el.querySelector('[data-msui-stage-canvas]'));
  });

  it('the selection’s menu from its menu button: Focus, Make a component…, Measure…, Clip…, More in Selection', async () => {
    await plugin.api.selection.set({ target: 'A:10-17' });
    await settle();
    const more = [...bar()!.querySelectorAll<HTMLButtonElement>('button[aria-haspopup="menu"]')];
    expect(more).toHaveLength(1);
    more[0].click();
    await settle();
    expect(menuRows()).toEqual(['Focus', 'Make a component…', 'Measure…', 'Clip…', 'More in Selection']);
    const focus = document.querySelector<HTMLElement>('[role="menu"] [role^="menuitem"]')!;
    ran = [];
    focus.click();
    await settle();
    expect(ran.map((r) => r.id)).toContain('focus.set');
    await plugin.commands.run('focus.clear');
  });

  it('"Selection cleared · Restore" has a ✕ after Restore ("Dismiss", by keyboard); a press elsewhere on it does nothing', async () => {
    await plugin.api.selection.set({ target: 'A:10-17' });
    await settle();
    button('Clear the selection')!.click();
    await settle();
    const notice = () => (bar()?.textContent?.includes('Selection cleared') ? bar() : null);
    expect(notice()).not.toBeNull();
    const buttons = [...bar()!.querySelectorAll<HTMLButtonElement>('button')];
    const restore = buttons.find((b) => b.textContent?.trim() === 'Restore')!;
    const dismiss = button('Dismiss')!;
    expect(buttons.indexOf(dismiss)).toBe(buttons.indexOf(restore) + 1);
    expect(dismiss.tabIndex).toBe(0);
    // a press on its words: nothing
    bar()!.querySelector<HTMLElement>('[data-tip-part]')!.click();
    await settle();
    expect(notice()).not.toBeNull();
    // its ✕ from the keyboard (Enter: a key's click): gone, nothing restored
    dismiss.focus();
    dismiss.dispatchEvent(new KeyboardEvent('keydown', { key: 'Enter', bubbles: true, cancelable: true }));
    dismiss.click();
    await settle();
    expect(notice()).toBeNull();
    expect(plugin.models.selection.summary.value.empty).toBe(true);
  });

  it('a double click’s second toggle leaves no "Selection cleared"', async () => {
    const toggle = (quiet?: true) =>
      plugin.commands.run('selection.toggle', { target: 'A:20' }, { origin: 'person', ...(quiet ? { quiet } : {}) });
    await toggle();
    await toggle(true);
    await settle();
    expect(plugin.models.selection.summary.value.empty).toBe(true);
    expect(bar()?.textContent ?? '').not.toContain('Selection cleared');
    // one toggled away by a click of its own is
    await toggle();
    await toggle();
    await settle();
    expect(bar()!.textContent).toContain('Selection cleared');
  });

  it('Restore’s ✕ from the keyboard gives the focus to the canvas, not the page’s body', async () => {
    await plugin.api.selection.set({ target: 'A:10-17' });
    await settle();
    button('Clear the selection')!.click();
    await settle();
    const dismiss = button('Dismiss')!;
    dismiss.focus();
    dismiss.dispatchEvent(new KeyboardEvent('keydown', { key: 'Enter', bubbles: true, cancelable: true }));
    dismiss.click();
    await settle();
    expect(document.activeElement).toBe(m.el.querySelector('[data-msui-stage-canvas]'));
  });

  it('the ✕ ends Restore’s time with it; without it the time-out still sends it away', async () => {
    const timers = new Map<number, () => void>();
    let n = 0;
    const model = new SelectionBarModel({
      plugin,
      run: (id, args) => (plugin.commands as never as { run: (i: string, a?: object) => never }).run(id, args),
      restoreMs: 10,
      timers: { setTimeout: (fn) => (timers.set(++n, fn), n), clearTimeout: (id) => timers.delete(id as number) },
    });
    try {
      await plugin.api.selection.set({ target: 'A:10' });
      await plugin.api.selection.clear();
      expect(model.state.value).toEqual({ kind: 'restore' });
      model.dismissRestore();
      expect(model.state.value).toBeUndefined();
      expect(timers.size).toBe(0);
      await plugin.api.selection.set({ target: 'A:10' });
      await plugin.api.selection.clear();
      expect(model.state.value).toEqual({ kind: 'restore' });
      for (const fn of [...timers.values()]) fn();
      expect(model.state.value).toBeUndefined();
    } finally {
      model.dispose();
    }
  });
});

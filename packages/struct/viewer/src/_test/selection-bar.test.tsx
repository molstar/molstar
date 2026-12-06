// @vitest-environment jsdom

/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

// The selection bar as the person meets it (viewer › Selection › Bar): hidden with nothing selected; the selection's
// words with its count; Color, Show as, Hide and Clear, each its command, the ones that read atoms saying what they act
// on; the selection's menu from its menu button (Focus, Make a component…, Measure…, Clip…, More in Selection). Recorded
// before the bar moved onto ui's `SelectionBar`, so the move keeps them.

import type { StructPlugin } from '@molstar/struct-plugin';
import { afterAll, afterEach, beforeAll, describe, expect, it } from 'vitest';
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
    expect(bar()!.textContent).toContain('1 residue');
    expect(bar()!.textContent).not.toContain('8 residues');
  });

  it('Color, Show as, Hide, then Clear last, in that order; each runs its command', async () => {
    await plugin.api.selection.set({ target: 'A:10-17' });
    await settle();
    const names = ['Color', 'Show as', 'Hide', 'Clear the selection'];
    const all = [...bar()!.querySelectorAll<HTMLButtonElement>('button')];
    const at = names.map((n) => all.indexOf(button(n)!));
    expect(at.every((i) => i >= 0)).toBe(true);
    // in this order, Clear last
    expect([...at].sort((a, b) => a - b)).toEqual(at);
    expect(at.at(-1)).toBe(Math.max(...all.map((b) => all.indexOf(b))));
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
    expect((await press('Hide')).map((r) => r.id)).toContain('representation.hide');
    button('Clear the selection')!.click();
    await settle();
    expect(ran.some((r) => r.id === 'selection.clear')).toBe(true);
    expect(plugin.models.selection.summary.value.empty).toBe(true);
    // Restore in its place
    expect(bar()!.textContent).toContain('Selection cleared');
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
});

// @vitest-environment jsdom

/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

// Escape's one order in the viewer (viewer › Command menu, Escape's one order), one rung a press, recorded before the
// order became a ladder, so the move keeps it: what has the focus first (a text field that takes its Escape: a search's
// text, a draft; an open menu), then the shell's rungs (Expand), the tool, the command menu, then the keymap's last
// rung (the focus, else the selection); with the focus inside the viewer and on the page's body (a press on its chrome,
// or on nothing).

import type { StructPlugin } from '@molstar/struct-plugin';
import { afterAll, afterEach, beforeAll, describe, expect, it } from 'vitest';
import { loadSnapshotsPanel } from '../views/snapshots/snapshots-tab.js';
import { defaultPlugin, key, load1cbs, microtasks, mountViewer } from './fixture.js';

let plugin: StructPlugin;
type Mounted = Awaited<ReturnType<typeof mountViewer>>;
let m: Mounted;
beforeAll(async () => {
  plugin = await defaultPlugin();
  await load1cbs(plugin);
  m = await mountViewer(plugin);
});
afterAll(async () => {
  await m.close();
  await plugin.dispose();
});
afterEach(async () => {
  for (const menu of document.querySelectorAll('[role="menu"]'))
    menu.dispatchEvent(new KeyboardEvent('keydown', { key: 'Escape', bubbles: true }));
  m.viewer.menu.close();
  await plugin.api.tool.clear();
  await plugin.commands.run('focus.clear');
  await plugin.api.selection.clear();
  await m.viewer.run('view.expand', { on: false });
  await settle();
});

const settle = async () => {
  await m.viewer.settle();
  await microtasks();
};
/** A button by its name (its label, tip or title). */
const button = (root: ParentNode, name: string) =>
  [...root.querySelectorAll<HTMLButtonElement>('button')].find(
    (b) => b.getAttribute('aria-label') === name || b.dataset.tip === name || b.title === name,
  )!;
/** A button inside the viewer, outside any overlay: the toolbar's Reset camera. */
const inside = () => button(m.el, 'Reset camera');
/** Everything Escape may take, as it stands. */
const state = () => ({
  expanded: m.viewer.shell.expanded.value,
  tool: plugin.models.tool.value?.id,
  menu: !!m.viewer.menu.opened.value,
  focus: !!plugin.models.focus.current.value,
  selected: !plugin.models.selection.summary.value.empty,
});
/** Text typed into a field, as the person types it. */
const type = (field: HTMLInputElement, text: string) => {
  field.value = text;
  field.dispatchEvent(new Event('input', { bubbles: true }));
};
const escape = async (target: EventTarget, init: KeyboardEventInit = {}) => {
  const e = key(target, 'Escape', init);
  await settle();
  return e;
};
/** Everything on: a selection, the focus, the measure tool, Expand, the command menu (the focus left out of it). */
async function everything(menu = true) {
  await plugin.api.selection.set({ target: 'A:10-17' });
  await plugin.commands.run('focus.set', { target: 'A:30' });
  await plugin.api.tool.set({ tool: 'measure' });
  await m.viewer.run('view.expand', { on: true });
  if (menu) await m.viewer.run('view.open-commands');
  await settle();
  expect(state()).toEqual({ expanded: true, tool: 'measure', menu, focus: true, selected: true });
}

describe('Escape with the focus inside the viewer', () => {
  it('one rung a press: Expand, the tool, the command menu, the focus, the selection; then nothing', async () => {
    await everything();
    const button = inside();
    button.focus();
    expect(document.activeElement).toBe(button);
    expect((await escape(button)).defaultPrevented).toBe(true);
    expect(state()).toEqual({ expanded: false, tool: 'measure', menu: true, focus: true, selected: true });
    expect((await escape(button)).defaultPrevented).toBe(true);
    expect(state()).toEqual({ expanded: false, tool: undefined, menu: true, focus: true, selected: true });
    expect((await escape(button)).defaultPrevented).toBe(true);
    expect(state()).toEqual({ expanded: false, tool: undefined, menu: false, focus: true, selected: true });
    expect((await escape(button)).defaultPrevented).toBe(true);
    expect(state()).toEqual({ expanded: false, tool: undefined, menu: false, focus: false, selected: true });
    expect((await escape(button)).defaultPrevented).toBe(true);
    expect(state()).toEqual({ expanded: false, tool: undefined, menu: false, focus: false, selected: false });
    // nothing left: the keymap still takes its key (`focus.escape`, unchanged)
    await escape(button);
    expect(state()).toEqual({ expanded: false, tool: undefined, menu: false, focus: false, selected: false });
  });

  it('a text field that takes its Escape keeps it: nothing else goes', async () => {
    await plugin.api.tool.set({ tool: 'measure' });
    await plugin.api.selection.set({ target: 'A:10' });
    const field = document.createElement('input');
    field.addEventListener('keydown', (e) => e.key === 'Escape' && e.preventDefault());
    m.viewer.root.append(field);
    field.focus();
    await escape(field);
    expect(state()).toMatchObject({ tool: 'measure', selected: true });
    field.remove();
  });

  it('an Escape ending a composition still ends the tool', async () => {
    await plugin.api.tool.set({ tool: 'measure' });
    const field = document.createElement('input');
    m.viewer.root.append(field);
    field.focus();
    expect((await escape(field, { isComposing: true })).defaultPrevented).toBe(true);
    expect(state()).toMatchObject({ tool: undefined });
    field.remove();
  });

  it('the scene’s search with text: one Escape clears it, the tool stays; the next ends the tool', async () => {
    await m.viewer.run('view.open', { view: 'scene' });
    await settle();
    const scene = () => m.el.querySelector<HTMLElement>('[data-msui-view="core.tab.scene"]')!;
    button(scene(), 'Search the scene').click();
    await settle();
    const search = scene().querySelector<HTMLInputElement>('input[aria-label="Search the scene"]')!;
    search.focus();
    type(search, 'heme');
    await plugin.api.tool.set({ tool: 'measure' });
    await settle();
    expect((await escape(search)).defaultPrevented).toBe(true);
    expect(search.value).toBe('');
    expect(state()).toMatchObject({ tool: 'measure' });
    expect((await escape(search)).defaultPrevented).toBe(true);
    expect(state()).toMatchObject({ tool: undefined });
  });

  it('a snapshot’s Name with a draft: one Escape reverts it, the tool stays; the next ends the tool', async () => {
    await loadSnapshotsPanel();
    expect((await m.viewer.run('view.open', { view: 'core.tab.snapshots' })).ok).toBe(true);
    await settle();
    await loadSnapshotsPanel();
    await plugin.commands.run('snapshot.add', { title: 'Site' });
    await settle();
    m.el.querySelector<HTMLElement>('[data-snapshots-list] [data-id="site"]')!.click();
    await settle();
    const name = [...m.el.querySelectorAll<HTMLInputElement>('[data-snapshots-editor] input')].find(
      (i) => i.value === 'Site',
    )!;
    name.focus();
    type(name, 'Site 2');
    await plugin.api.tool.set({ tool: 'measure' });
    await settle();
    expect((await escape(name)).defaultPrevented).toBe(true);
    expect(name.value).toBe('Site');
    expect(state()).toMatchObject({ tool: 'measure' });
    expect((await escape(name)).defaultPrevented).toBe(true);
    expect(state()).toMatchObject({ tool: undefined });
    await plugin.commands.run('snapshot.clear', { confirm: true });
  });

  it('an open menu’s Escape is its own: the menu closes, the tool and the selection stay', async () => {
    await plugin.api.tool.set({ tool: 'measure' });
    await plugin.api.selection.set({ target: 'A:10' });
    const canvas = m.el.querySelector('[data-struct-canvas]') as HTMLElement;
    canvas.dispatchEvent(new MouseEvent('contextmenu', { bubbles: true, cancelable: true, clientX: 5, clientY: 5 }));
    await settle();
    const menu = document.querySelector<HTMLElement>('[role="menu"]')!;
    expect(menu).not.toBeNull();
    await escape(document.activeElement ?? menu);
    expect(document.querySelector('[role="menu"]')).toBeNull();
    expect(state()).toMatchObject({ tool: 'measure', selected: true });
  });

  it('a tool’s Escape is `tool.escape` (its drag first, the tool on a second)', async () => {
    await plugin.api.tool.set({ tool: 'measure' });
    const ran: string[] = [];
    const sub = plugin.events.command.subscribe((e) => void ran.push(e.id));
    try {
      await escape(inside());
      expect(ran).toContain('tool.escape');
      expect(ran).not.toContain('focus.escape');
    } finally {
      sub.unsubscribe();
    }
  });
});

describe('Escape with the focus on the page’s body', () => {
  it('after a press on the viewer’s chrome: the tool, the focus, the selection (Expand is not the body’s)', async () => {
    await everything(false);
    // a press on the chrome where nothing takes the focus (a panel's words), the focus left on the body
    const words = m.el.querySelector('[data-msui-region]') as HTMLElement;
    words.dispatchEvent(new PointerEvent('pointerdown', { bubbles: true, composed: true }));
    (document.activeElement as HTMLElement | null)?.blur();
    expect(document.activeElement).toBe(document.body);
    expect(state()).toEqual({ expanded: true, tool: 'measure', menu: false, focus: true, selected: true });
    await escape(document.body);
    expect(state()).toEqual({ expanded: true, tool: undefined, menu: false, focus: true, selected: true });
    await escape(document.body);
    expect(state()).toEqual({ expanded: true, tool: undefined, menu: false, focus: false, selected: true });
    await escape(document.body);
    expect(state()).toEqual({ expanded: true, tool: undefined, menu: false, focus: false, selected: false });
  });

  it('a press on nothing of the viewer: the page’s, the menu open too; with the menu open after one on the canvas, the tool, the menu, the selection', async () => {
    await plugin.api.selection.set({ target: 'A:10' });
    await plugin.api.tool.set({ tool: 'measure' });
    await m.viewer.run('view.open-commands');
    await settle();
    document.body.dispatchEvent(new PointerEvent('pointerdown', { bubbles: true, composed: true }));
    (document.activeElement as HTMLElement | null)?.blur();
    expect((await escape(document.body)).defaultPrevented).toBe(false);
    expect(state()).toMatchObject({ tool: 'measure', menu: true, selected: true });
    m.el
      .querySelector('[data-msui-stage-canvas]')!
      .dispatchEvent(new PointerEvent('pointerdown', { bubbles: true, composed: true }));
    await escape(document.body);
    expect(state()).toMatchObject({ tool: undefined, menu: true, selected: true });
    await escape(document.body);
    expect(state()).toMatchObject({ menu: false, selected: true });
    // the menu gave the focus back to the viewer, the last in use: the next one is its own
    await escape(document.body);
    expect(state()).toMatchObject({ selected: false });
  });
});

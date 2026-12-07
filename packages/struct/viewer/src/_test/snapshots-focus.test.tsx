/** @vitest-environment jsdom */

/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

import type { StructPlugin } from '@molstar/struct-plugin';
import { flush } from '@molstar/ui/dom';
import { afterAll, beforeAll, beforeEach, describe, expect, it, vi } from 'vitest';
import { loadSnapshotsPanel } from '../views/snapshots/snapshots-tab.js';
import type { StructViewer } from '../viewer.js';
import { defaultPlugin, key, microtasks, mountViewer } from './fixture.js';

// Where the focus goes after Remove from a row's "…" menu and after Restore (viewer › Snapshots, Remove): from the row
// (or lost), the row now at the removed one's place, else the previous row, else the notice's Restore; Restore gives
// it to the restored row; elsewhere it stays.
// Every test starts from three steps of its own.

let plugin: StructPlugin;
let viewer: StructViewer;
let el: HTMLElement;
let close: () => Promise<void>;
beforeAll(async () => {
  plugin = await defaultPlugin();
  ({ viewer, el, close } = await mountViewer(plugin));
  await loadSnapshotsPanel();
  expect((await viewer.run('view.open', { view: 'core.tab.snapshots' })).ok).toBe(true);
  await microtasks();
  await loadSnapshotsPanel();
  flush();
});
afterAll(async () => {
  await close();
  await plugin.dispose();
});

const panel = () => el.querySelector<HTMLElement>('[data-snapshots-panel]')!;
const list = () => panel().querySelector<HTMLElement>('[role="listbox"]');
const row = (id: string) => panel().querySelector<HTMLElement>(`[data-snapshots-list] [data-id="${id}"]`)!;
const ids = () =>
  [...panel().querySelectorAll('[data-snapshots-list] [data-id]')].map((r) => r.getAttribute('data-id'));
const button = (root: ParentNode, name: string) =>
  [...root.querySelectorAll<HTMLButtonElement>('button')].find(
    (b) => b.textContent?.trim() === name || b.getAttribute('aria-label') === name || b.title === name,
  );
const removeItem = () =>
  [...document.querySelectorAll<HTMLElement>('[role="menu"] [role="menuitem"]')].find((i) =>
    i.textContent?.includes('Remove'),
  )!;
/** Enter on the menu's Remove (the focus on it; jsdom gives a key no click: the browser's click after it). */
const enterOnRemove = () => {
  const item = removeItem();
  item.focus();
  key(item, 'Enter');
  item.click();
};
const settle = async () => {
  await plugin.settle();
  await microtasks();
  flush();
};
const focused = () => document.activeElement?.getAttribute('data-id');

beforeEach(async () => {
  // a step to clear: a clear of an empty list runs nothing, and a restorable removal from the test before would keep
  // its key from the steps added here
  await plugin.commands.run('snapshot.add', { title: 'Before' });
  await plugin.commands.run('snapshot.clear', { confirm: true });
  for (const title of ['A', 'B', 'C']) await plugin.commands.run('snapshot.add', { title });
  await settle();
  const notice = panel().querySelector<HTMLElement>('[data-snapshots-restore]');
  if (notice) button(notice, 'Dismiss')!.click();
  await settle();
  expect(ids()).toEqual(['a', 'b', 'c']);
  expect(panel().querySelector('[data-snapshots-restore]')).toBeNull();
});

describe("the focus after a row's Remove and after Restore (viewer › Snapshots)", () => {
  it('by keyboard (Shift+F10, Enter on Remove): the row now in its place', async () => {
    row('b').focus();
    key(row('b'), 'F10', { shiftKey: true });
    enterOnRemove();
    await settle();
    expect(ids()).toEqual(['a', 'c']);
    expect(list()!.contains(document.activeElement)).toBe(true);
    expect(focused()).toBe('c');
  });

  it('by a click on "…" (the focus on it, as a press gives it) then on Remove: the row now in its place', async () => {
    const more = button(row('b'), 'More for B')!;
    more.focus();
    more.click();
    flush();
    removeItem().click();
    await settle();
    expect(ids()).toEqual(['a', 'c']);
    expect(list()!.contains(document.activeElement)).toBe(true);
    expect(focused()).toBe('c');
  });

  it('the focus elsewhere in the panel stays: the editor’s Name (a right-click on another row), Add (a click on "…")', async () => {
    row('a').click();
    await settle();
    const name = [...panel().querySelectorAll<HTMLInputElement>('[data-snapshots-editor] input')].find(
      (i) => i.value === 'A',
    )!;
    name.focus();
    row('b').dispatchEvent(new MouseEvent('contextmenu', { bubbles: true, cancelable: true, clientX: 4, clientY: 4 }));
    flush();
    removeItem().click();
    await settle();
    expect(ids()).toEqual(['a', 'c']);
    expect(document.activeElement).toBe(name);
    const add = button(panel().querySelector('[role="toolbar"]')!, 'Add')!;
    add.focus();
    button(row('c'), 'More for C')!.click();
    flush();
    removeItem().click();
    await settle();
    expect(ids()).toEqual(['a']);
    expect(document.activeElement).toBe(add);
  });

  it('the last row removed: the previous row; the only one: the notice’s Restore', async () => {
    row('c').focus();
    key(row('c'), 'F10', { shiftKey: true });
    enterOnRemove();
    await settle();
    expect(focused()).toBe('b');
    await plugin.commands.run('snapshot.remove', { key: 'a' });
    await settle();
    expect(ids()).toEqual(['b']);
    row('b').focus();
    button(row('b'), 'More for B')!.click();
    flush();
    removeItem().click();
    await settle();
    expect(list()).toBeNull();
    expect(document.activeElement).toBe(button(panel().querySelector('[data-snapshots-restore]')!, 'Restore'));
  });

  it('Restore by keyboard and by a click: the restored row', async () => {
    row('a').focus();
    key(row('a'), 'F10', { shiftKey: true });
    enterOnRemove();
    await settle();
    expect(focused()).toBe('b');
    const restore = button(panel().querySelector('[data-snapshots-restore]')!, 'Restore')!;
    restore.focus();
    key(restore, 'Enter');
    restore.click();
    await settle();
    expect(ids()).toEqual(['a', 'b', 'c']);
    expect(focused()).toBe('a');
    // by a click, the focus not on the button (a browser that focuses no button on a press): the restored row still
    button(row('b'), 'More for B')!.click();
    flush();
    removeItem().click();
    await settle();
    (document.activeElement as HTMLElement | null)?.blur();
    button(panel().querySelector('[data-snapshots-restore]')!, 'Restore')!.click();
    await settle();
    expect(ids()).toEqual(['a', 'b', 'c']);
    expect(focused()).toBe('b');
  });

  it('the focus outside the panel (the canvas) stays: after a remove by a command, and from the row’s menu', async () => {
    const canvas = el.querySelector<HTMLElement>('[data-struct-canvas]')!;
    if (!canvas.hasAttribute('tabindex')) canvas.tabIndex = -1;
    canvas.focus();
    expect(document.activeElement).toBe(canvas);
    await plugin.commands.run('snapshot.remove', { key: 'b' });
    await settle();
    expect(ids()).toEqual(['a', 'c']);
    expect(document.activeElement).toBe(canvas);
    // the menu opened by the pointer takes the focus and gives it back to the canvas as it closes
    row('a').dispatchEvent(new MouseEvent('contextmenu', { bubbles: true, cancelable: true, clientX: 4, clientY: 4 }));
    flush();
    removeItem().click();
    await settle();
    expect(ids()).toEqual(['c']);
    expect(document.activeElement).toBe(canvas);
  });

  it('a failed remove moves nothing: the focus stays on its row', async () => {
    // the menu's Remove asks for a step that is not there: the plugin refuses it
    const run = plugin.commands.run.bind(plugin.commands);
    const spy = vi
      .spyOn(plugin.commands, 'run')
      .mockImplementation(((id: string, args?: object, ...rest: unknown[]) =>
        (run as (...a: unknown[]) => unknown)(
          id,
          id === 'snapshot.remove' ? { ...args, key: 'nope' } : args,
          ...rest,
        )) as never);
    try {
      row('b').focus();
      key(row('b'), 'F10', { shiftKey: true });
      enterOnRemove();
      await settle();
    } finally {
      spy.mockRestore();
    }
    expect(ids()).toEqual(['a', 'b', 'c']);
    expect(panel().querySelector('[data-snapshots-restore]')).toBeNull();
    expect(focused()).toBe('b');
  });
});

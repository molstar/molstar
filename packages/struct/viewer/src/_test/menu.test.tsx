// @vitest-environment jsdom
/** @jsxImportSource @molstar/ui/dom */

/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

import { readFileSync } from 'node:fs';
import { resolve } from 'node:path';
import { afterAll, afterEach, beforeAll, describe, expect, it, vi } from 'vitest';
import { flush, flushFrame, render } from '@molstar/ui/dom';
import type { StructPlugin } from '@molstar/struct-plugin';
import type { StructViewer } from '../index.js';
import { CommandMenuModel } from '../views/menu/menu-model.js';
import { CommandMenuLayer, loadCommandMenu } from '../views/menu/menu-view.js';
import { defaultPlugin, key, load1cbs, microtasks, mountViewer } from './fixture.js';

// The command menu in the viewer (viewer › Command menu): over the stage wherever opened, the rail's corner item and
// mod+K, groups and search, the sentence with the target's completions, Open in (⌥↵), a command alone (EC-7), nothing
// loaded (EC-6), a failed run kept (EC-8), a target in two structures.

let plugin: StructPlugin;
let viewer: StructViewer;
let el: HTMLElement;
let close: () => Promise<void>;
beforeAll(async () => {
  // the menu's view is a chunk loaded at the first open: loaded here once, so a test's open draws at once
  await loadCommandMenu();
  plugin = await defaultPlugin();
  ({ viewer, el, close } = await mountViewer(plugin));
});
afterAll(async () => {
  await close();
  await plugin.dispose();
});
afterEach(() => {
  viewer.menu.close();
  flush();
});

const dialog = () => el.querySelector<HTMLElement>('[role="dialog"][aria-label="Commands"]');
const input = () => dialog()!.querySelector<HTMLInputElement>('input[role=combobox]')!;
const rows = () => [...dialog()!.querySelectorAll<HTMLElement>('[role=option]')];
const row = (title: string) => rows().find((r) => r.textContent?.includes(title));
const type = (text: string) => {
  input().value = text;
  input().dispatchEvent(new Event('input', { bubbles: true }));
  flushFrame();
  flush();
};
const corner = () => el.querySelector<HTMLElement>('button[aria-label="Search commands"]')!;

describe('opening (F-CMD-1)', () => {
  it("the rail's corner item runs view.open-commands: it opens over the stage, centred; again closes it", async () => {
    const ran: string[] = [];
    const sub = plugin.commands.outcomes.subscribe((o) => void ran.push(o.command.id));
    corner().click();
    await microtasks();
    expect(ran).toContain('view.open-commands');
    const d = dialog();
    expect(d).toBeTruthy();
    // in the stage's overlays: centred over the stage, not anchored to its button
    expect(d!.closest('[data-msui-stage]')).toBeTruthy();
    expect(d!.parentElement!.hasAttribute('data-placement')).toBe(false);
    corner().click();
    await microtasks();
    expect(dialog()).toBeNull();
    sub.unsubscribe();
  });

  it('a key the plugin takes never reaches the browser (mod+K prevented); mod+K again closes the open menu', async () => {
    const e = key(viewer.root, 'k', { ctrlKey: true });
    expect(e.defaultPrevented).toBe(true);
    await microtasks();
    expect(dialog()).toBeTruthy();
    const again = key(input(), 'k', { ctrlKey: true });
    expect(again.defaultPrevented).toBe(true);
    expect(dialog()).toBeNull();
  });

  it("a text field's own chords stay the field's: mod+Z in an input runs nothing on the scene", () => {
    const field = document.createElement('input');
    viewer.root.append(field);
    const handled = vi.spyOn(plugin.commands, 'handleKey');
    try {
      const z = key(field, 'z', { ctrlKey: true });
      expect(z.defaultPrevented).toBe(false);
      expect(handled).not.toHaveBeenCalled();
      // not a field chord: given to the plugin
      key(field, 'k', { ctrlKey: true });
      expect(handled).toHaveBeenCalledTimes(1);
    } finally {
      handled.mockRestore();
      field.remove();
      viewer.menu.close();
    }
  });

  it('mod+K on the viewer opens it (view.open-commands); Escape closes it', async () => {
    key(viewer.root, 'k', { ctrlKey: true });
    await microtasks();
    expect(dialog()).toBeTruthy();
    key(input(), 'Escape');
    expect(dialog()).toBeNull();
  });
});

describe('nothing loaded (EC-6)', () => {
  it('structure commands are listed greyed, "Nothing is loaded."; picking one says why above the list', () => {
    viewer.menu.open();
    flush();
    type('show as');
    const show = row('Show as')!;
    expect(show.getAttribute('aria-disabled')).toBe('true');
    expect(show.textContent).toContain('Nothing is loaded.');
    show.click();
    flush();
    expect(dialog()!.querySelector('[role=alert]')?.textContent).toContain('Nothing is loaded.');
    // a load is not a structure command
    type('load');
    expect(rows().some((r) => r.getAttribute('aria-disabled') !== 'true')).toBe(true);
  });
});

describe('with a structure (F-CMD-3, F-CMD-8)', () => {
  beforeAll(async () => {
    await load1cbs(plugin);
  });
  // nothing loaded again for the tests that need it (a shuffled order runs them after these)
  afterAll(async () => {
    await plugin.commands.run('session.clear', { confirm: true });
    await plugin.settle();
  });

  it('a search finds commands at any depth; a group opens at its rows (the Select group)', () => {
    viewer.menu.open();
    flush();
    type('focus');
    expect(row('Focus')).toBeTruthy();
    viewer.menu.open({ group: 'select' });
    flush();
    expect(input().getAttribute('placeholder')).toBe('Search in Select');
    // a group of fewer than three commands is not shown (By chain: one chain); By entity is
    expect(rows().map((r) => r.textContent)).toEqual(['By entitySelect']);
  });

  it('a group the plugin does not show opens at the top', () => {
    viewer.menu.open({ group: 'no-such-group' });
    flush();
    expect(input().getAttribute('placeholder')).toBe('Search commands, or type ? for help');
  });

  it("the sentence's target field completes from the target reader", () => {
    viewer.menu.open({ command: 'focus.set' });
    flush();
    viewer.menu.commands.active.value!.focus('target');
    type('lig');
    expect(rows().some((r) => r.textContent?.includes('ligand'))).toBe(true);
  });

  it('a failed run keeps the sentence open with its values and its error (EC-8)', async () => {
    viewer.menu.open({ command: 'representation.set', values: { target: 'ligand', type: 'no-such-type' } });
    flush();
    key(input(), 'Enter');
    await microtasks(20);
    await plugin.settle();
    flush();
    expect(dialog()).toBeTruthy();
    expect(dialog()!.querySelector('[role=alert]')?.textContent).toContain("No representation type 'no-such-type'");
    expect(dialog()!.textContent).toContain('no-such-type');
  });

  it('a host opens it on one command, its values set; Esc closes it, no list to go back to (EC-7)', () => {
    expect(viewer.menu.open({ command: 'focus.set', values: { target: 'ligand' } })).toEqual({ ok: true });
    flush();
    expect(dialog()!.textContent).toContain('Focus');
    expect(dialog()!.textContent).toContain('ligand');
    expect(dialog()!.textContent).toContain('esc close');
    key(input(), 'Escape');
    expect(dialog()).toBeNull();
  });

  it('Open where it lives (⌥↵, F-CMD-6): the menu closes and the place the spec names opens', async () => {
    const opened: (string | undefined)[][] = [];
    const model = new CommandMenuModel(
      plugin,
      { places: { 'representation.set': { view: 'scene', section: 'looks', title: 'Scene › Looks' } } },
      (view, section) => opened.push([view, section]),
    );
    const host = document.createElement('div');
    host.style.position = 'relative';
    document.body.append(host);
    const dispose = render(() => <CommandMenuLayer model={model} />, host);
    try {
      model.open({ command: 'representation.set' });
      flush();
      const menu = host.querySelector<HTMLElement>('[role=dialog]')!;
      expect(menu.textContent).toContain('open Scene › Looks');
      key(menu.querySelector('input[role=combobox]')!, 'Enter', { altKey: true });
      expect(host.querySelector('[role=dialog]')).toBeNull();
      expect(opened).toEqual([['scene', 'looks']]);
    } finally {
      dispose();
      model.dispose();
      host.remove();
    }
  });

  it('a target in two structures, run as typed, fails on its field naming them', async () => {
    await loadCopy(plugin);
    viewer.menu.open({ command: 'focus.set', values: { target: 'ligand' } });
    flush();
    key(input(), 'Enter');
    await microtasks(10);
    flush();
    const alert = dialog()!.querySelector('[role=alert]')?.textContent ?? '';
    expect(alert).toContain('2 structures');
    expect(viewer.menu.commands.active.value?.state.value.field).toBe('target');
  });
});

/** A second 1CBS (a copy): a target resolves in both. */
async function loadCopy(p: StructPlugin) {
  const cif = readFileSync(resolve(import.meta.dirname, '../../../../../data/examples/1cbs_updated.cif'), 'utf8');
  const r = await p.api.data.loadData({ data: cif, format: 'mmcif', copy: true }, { origin: 'host' });
  if (!r.ok) throw new Error(r.message);
  await p.settle();
  expect(p.models.scene.roots.value.length).toBe(2);
}

/** @vitest-environment jsdom */

/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

import type { StructPlugin } from '@molstar/struct-plugin';
import { KeyPlatform } from '@molstar/ui/commands/keys';
import { flush } from '@molstar/ui/dom';
import { AnnouncerAttribute, flushAnnouncements } from '@molstar/ui/dom/announce';
import { personKeys } from '@molstar/struct-plugin/features/keys/remap';
import { afterAll, beforeAll, describe, expect, it } from 'vitest';
import { HelpModel } from '../views/help/help-model.js';
import { DefaultHelpReaders, loadHelpPanel } from '../views/help/help-tab.js';
import type { StructViewer } from '../viewer.js';
import { defaultPlugin, microtasks, mountViewer } from './fixture.js';

/** The page's polite announcer region (ui's dom §7), if made. */
const announcerRegion = () =>
  document.body.querySelector<HTMLElement>(`:scope > [${AnnouncerAttribute}="polite"]`) ?? undefined;

// The Help tab in jsdom (viewer › Help): `help.show` opens it in place of the stand-in; its search in the toolbar narrows
// the Basics, the canvas's bindings and the keys; Change keys records a key, a taken one lists the conflict first, Reset.

const mac = KeyPlatform.mac;
let plugin: StructPlugin;
let viewer: StructViewer;
let el: HTMLElement;
let close: () => Promise<void>;
beforeAll(async () => {
  KeyPlatform.mac = true;
  plugin = await defaultPlugin();
  ({ viewer, el, close } = await mountViewer(plugin));
});
afterAll(async () => {
  await close();
  await plugin.dispose();
  KeyPlatform.mac = mac;
});

const tick = () => new Promise((r) => setTimeout(r, 0));
const panel = () => el.querySelector<HTMLElement>('[data-help-panel]')!;
const search = () => el.querySelector<HTMLInputElement>('input[aria-label="Search keys and help"]')!;
const type = (text: string) => {
  const input = search();
  input.value = text;
  input.dispatchEvent(new Event('input', { bubbles: true }));
  flush();
};
const button = (scope: Element, label: string) =>
  [...scope.querySelectorAll('button')].find((b) => b.textContent === label) as HTMLButtonElement | undefined;
const row = (id: string) => panel().querySelector<HTMLElement>(`[data-help-command="${id}"]`);
const settle = async () => {
  await plugin.settle();
  await microtasks();
  flush();
};

async function openTab() {
  await loadHelpPanel();
  expect((await viewer.run('help.show')).ok).toBe(true);
  await microtasks();
  await loadHelpPanel();
  flush();
  // the search belongs to the tab's model and outlives a close: each test starts unfiltered
  if (search()?.value) type('');
}

describe('the Help tab (viewer › Help)', () => {
  it('`help.show` opens it: the Basics, the clicks by mode, the camera, the keys by area', async () => {
    await openTab();
    expect(el.textContent).not.toContain('Help.');
    expect(panel().querySelector('[aria-label="Basics"]')?.textContent).toContain('Undo and redo your changes.');
    const table = panel().querySelector('[aria-label="Clicks on the canvas"] table')!;
    expect([...table.querySelectorAll('thead th')].map((t) => t.textContent)).toEqual(['Input', 'Interact', 'Select']);
    expect(panel().querySelector('[aria-label="Camera"]')?.textContent).toContain('Rotate');
    expect(panel().querySelector('[data-help-area="History global"]')?.textContent).toContain('Undo');
    expect(panel().querySelector('[data-help-area="Camera canvas"] p')?.textContent).toBe('Camera · on the canvas');
    // its key: `?`
    expect(row('help.show')?.textContent).toContain('?');
  });

  it('the search narrows everything to "undo": its Basics line, its keys; nothing else', async () => {
    await openTab();
    type('undo');
    const basics = panel().querySelector<HTMLElement>('[aria-label="Basics"]')!;
    expect([...basics.querySelectorAll('[data-help-basic]')].map((b) => b.getAttribute('data-help-basic'))).toEqual([
      'undo',
    ]);
    expect(row('history.undo')).toBeTruthy();
    expect(panel().querySelector('[aria-label="Clicks on the canvas"]')).toBeNull();
    expect(panel().querySelector('[data-help-area="Camera canvas"]')).toBeNull();
    type('zzqq');
    expect(panel().textContent).toContain('No key or command matches.');
    type('');
    expect(panel().querySelector('[aria-label="Clicks on the canvas"]')).toBeTruthy();
  });

  it('Change keys: Undo to a free key, then to a taken one (the conflict first, naming the one that runs), then Reset', async () => {
    await openTab();
    type('undo');
    const commands = panel().querySelector('[aria-label="Commands"]')!;
    button(commands, 'Change keys')!.click();
    flush();
    const record = async (init: KeyboardEventInit) => {
      button(row('history.undo')!, 'Change')!.click();
      flush();
      await tick();
      const recorder = row('history.undo')!.querySelector<HTMLElement>('[role="button"]')!;
      expect(document.activeElement).toBe(recorder);
      recorder.dispatchEvent(new KeyboardEvent('keydown', { bubbles: true, cancelable: true, ...init }));
      await settle();
    };
    await record({ key: 'u', altKey: true });
    expect(personKeys(plugin.models.settings).value).toEqual({ 'history.undo': 'alt+u' });
    expect(row('history.undo')!.textContent).toContain('⌥U');
    expect(panel().querySelector('[aria-label="Shortcut conflicts"]')).toBeNull();

    await record({ key: 'z', metaKey: true, shiftKey: true });
    const conflicts = panel().querySelector('[aria-label="Shortcut conflicts"]');
    expect(conflicts?.textContent).toContain('is used by Undo and Redo: Undo runs');
    // listed first: before the Basics and every other part
    expect(panel().querySelector('section')?.getAttribute('aria-label')).toBe('Shortcut conflicts');

    // what the reset says, heard once: the help view and the status give ui's announcer the same words
    flushAnnouncements();
    const heard: string[] = [];
    const ear = new MutationObserver((records) => {
      for (const r of records) for (const n of r.addedNodes) heard.push(n.textContent ?? '');
    });
    ear.observe(announcerRegion()!, { childList: true });
    button(row('history.undo')!, 'Reset')!.click();
    await settle();
    flushAnnouncements();
    await Promise.resolve();
    ear.disconnect();
    expect(heard).toEqual(['Undo: ⌘Z again.']);
    expect(personKeys(plugin.models.settings).value).toEqual({});
    expect(panel().querySelector('[aria-label="Shortcut conflicts"]')).toBeNull();
    expect(row('history.undo')!.textContent).toContain('⌘Z');
    expect(viewer.status.current.value?.text ?? '').toContain('Undo: ⌘Z again.');
  });
  it('a key the browser keeps is refused; giving `?` away or clearing Help says Help still opens from the menu', async () => {
    const model = new HelpModel(plugin, (id, args) => viewer.run(id, args ?? {}), DefaultHelpReaders);
    const keys = model.keys;
    keys.record('history.undo');
    await keys.recorded({ key: 't', mod: true });
    expect(keys.said.value).toBe('⌘T is the browser’s: pick another key.');
    expect(keys.recording.value).toBe('history.undo');
    await keys.recorded({ key: '?' });
    expect(keys.said.value).toBe('Undo: ?, also used by Help. Help still opens from the command menu.');
    await keys.clear('help.show');
    expect(keys.said.value).toBe('Help: no key. Help still opens from the command menu.');
    await keys.resetAll();
    model.dispose();
  });
});

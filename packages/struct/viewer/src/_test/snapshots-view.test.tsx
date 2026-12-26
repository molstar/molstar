/** @vitest-environment jsdom */

/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

import type { StructPlugin } from '@molstar/struct-plugin';
import { flush } from '@molstar/ui/dom';
import { until } from '@molstar/test-harness/wait';
import { afterAll, beforeAll, describe, expect, it } from 'vitest';
import { loadSnapshotsPanel } from '../views/snapshots/snapshots-tab.js';
import type { StructViewer } from '../viewer.js';
import { defaultPlugin, key, microtasks, mountViewer } from './fixture.js';

// The Snapshots tab in jsdom (viewer › Snapshots): empty with Add (EC-180), rows that apply on a click or Enter, the
// list's view switched in place, Alt+arrows and the "…" menu, Remove with Restore, the editor's key checked as typed
// (EC-181), the preview's links running nothing.

let plugin: StructPlugin;
let viewer: StructViewer;
let el: HTMLElement;
let close: () => Promise<void>;
const ran: string[] = [];
beforeAll(async () => {
  plugin = await defaultPlugin();
  ({ viewer, el, close } = await mountViewer(plugin));
  plugin.on('command', (e) => {
    if (e.id.startsWith('snapshot.') || e.id.startsWith('highlight.') || e.id.startsWith('focus.')) ran.push(e.id);
  });
});
afterAll(async () => {
  await close();
  await plugin.dispose();
});

const panel = () => el.querySelector<HTMLElement>('[data-snapshots-panel]')!;
const rows = () => [...panel().querySelectorAll<HTMLElement>('[data-snapshots-list] [data-id]')];
const labels = () => rows().map((r) => r.querySelector('[data-tip-part]')?.textContent);
const button = (root: ParentNode, name: string) =>
  [...root.querySelectorAll<HTMLButtonElement>('button')].find(
    (b) => b.textContent?.trim() === name || b.getAttribute('aria-label') === name || b.title === name,
  );
const settle = async () => {
  await plugin.settle();
  await microtasks();
  flush();
};

async function openTab() {
  await loadSnapshotsPanel();
  expect((await viewer.run('view.open', { view: 'core.tab.snapshots' })).ok).toBe(true);
  await microtasks();
  await loadSnapshotsPanel();
  flush();
}

// each test builds on the rows the ones before it made: in file order whatever the shuffle
describe('the Snapshots tab (viewer › Snapshots)', { shuffle: false }, () => {
  it("empty: says how to add one, the toolbar's Add the only one; no playback chrome (EC-180)", async () => {
    await openTab();
    expect(panel().textContent).toContain('No snapshots. Add the current scene as one.');
    expect([...panel().querySelectorAll('button')].filter((b) => b.textContent?.trim() === 'Add')).toHaveLength(1);
    expect(button(panel().querySelector('[role="toolbar"]')!, 'Add')).toBeDefined();
    expect(button(panel(), 'Play the story')).toBeUndefined();
    expect(button(panel(), 'Two or more snapshots to play')).toBeUndefined();
  });

  it('Add makes a row, current, with its editor below; Play from two on', async () => {
    button(panel().querySelector('[role="toolbar"]')!, 'Add')!.click();
    await settle();
    expect(labels()).toEqual(['1. Snapshot 1']);
    expect(rows()[0].getAttribute('aria-selected')).toBe('true');
    expect(panel().querySelector('[data-snapshots-editor]')).not.toBeNull();
    // greyed with why, reached by the keyboard still
    expect(button(panel(), 'Play the story')?.getAttribute('aria-disabled')).toBe('true');
    expect(button(panel(), 'Play the story')?.disabled).toBe(false);
    await plugin.commands.run('snapshot.add', { title: 'Site', description: 'Back to [the start](#snapshot-1).' });
    await plugin.commands.run('snapshot.add', { title: 'Ligand' });
    await settle();
    expect(labels()).toEqual(['1. Snapshot 1', '2. Site', '3. Ligand']);
    expect(button(panel(), 'Play the story')?.getAttribute('aria-disabled')).not.toBe('true');
  });

  it('a click or Enter applies a row; the editor follows; the row keeps its node and the focus', async () => {
    const row = rows()[1];
    row.focus();
    row.click();
    await settle();
    expect(plugin.models.snapshots.current.value).toBe('site');
    expect(rows()[1]).toBe(row);
    expect(document.activeElement).toBe(row);
    key(rows()[2], 'Enter');
    await settle();
    expect(plugin.models.snapshots.current.value).toBe('ligand');
    expect(panel().querySelector('[data-snapshots-editor]')?.textContent).toContain('3 of 3');
  });

  it("the list's view switches in place, kept in the layout store", async () => {
    const before = rows()[0];
    button(panel(), 'Expanded: the pictures')!.click();
    await settle();
    expect(rows()[0]).toBe(before);
    expect(before.getAttribute('data-size')).toBe('lg');
    // no pictures (headless): a tile with each step's number holds the media slot
    expect(rows().map((r) => r.querySelector('[data-media-placeholder]')?.textContent)).toEqual(['1', '2', '3']);
    expect(plugin.models.settings.group('layout').value.snapshots).toMatchObject({ view: 'expanded' });
    button(panel(), 'Compact: one line a snapshot')!.click();
    await settle();
    expect(before.getAttribute('data-size')).not.toBe('lg');
    button(panel(), 'Expanded: the pictures')!.click();
    await settle();
    // a picture that arrives replaces the tile, and is no grip (the grip is the shared one, among the row's trailing
    // actions); the whole row is the drag handle
    const png =
      'data:image/png;base64,iVBORw0KGgoAAAANSUhEUgAAAAEAAAABCAYAAAAfFcSJAAAADUlEQVR42mP8z8BQDwAEhQGAhKmMIQAAAABJRU5ErkJggg==';
    await plugin.commands.run('snapshot.set-image', { key: 'snapshot-1', image: png });
    await settle();
    expect(rows()[0].querySelector('[data-media-placeholder]')).toBeNull();
    expect(rows()[0].querySelector('img')).not.toBeNull();
    expect(rows()[0].querySelector('img[data-grip]')).toBeNull();
    await plugin.commands.run('snapshot.set-image', { key: 'snapshot-1', image: '' });
    await settle();
    expect(rows()[0].querySelector('[data-media-placeholder]')?.textContent).toBe('1');
    button(panel(), 'Compact: one line a snapshot')!.click();
    await settle();
    // compact: plain (no icon slot: the titles at the inset), the grip at the row's end, before Retake; its ArrowDown
    // moves the row one place
    const first = rows()[0];
    expect(first.hasAttribute('data-plain')).toBe(true);
    const grip = first.querySelector<HTMLButtonElement>('button[data-grip]')!;
    expect(grip.nextElementSibling?.getAttribute('aria-label')).toMatch(/^Retake /);
    const moved = first.getAttribute('data-id');
    // the move is a command: waited on until the list shows it
    grip.dispatchEvent(new KeyboardEvent('keydown', { key: 'ArrowDown', bubbles: true }));
    await until(() => (flush(), rows()[1]?.getAttribute('data-id') === moved));
    // the moved row's grip as drawn now
    rows()[1]
      .querySelector<HTMLButtonElement>('button[data-grip]')!
      .dispatchEvent(new KeyboardEvent('keydown', { key: 'ArrowUp', bubbles: true }));
    await until(() => (flush(), rows()[0]?.getAttribute('data-id') === moved));
    // the focus back on the row the steps above left it on (the next test starts from it)
    rows()
      .find((r) => r.getAttribute('data-id') === 'site')!
      .focus();
  });

  it('one Tab stop (ui’s `rovingOptions`): the focused row, else the picked one; the rows’ own buttons out of the Tab order', async () => {
    const stops = () =>
      [...panel().querySelectorAll<HTMLElement>('[data-snapshots-list] [tabindex]')].filter((t) => t.tabIndex >= 0);
    // the focused row (Site, focused above; Ligand applied by its key) is the list's one stop; Retake and "…" are its
    // menu's for the keyboard
    expect(stops()).toEqual([rows()[1]]);
    expect(
      [...panel().querySelectorAll<HTMLButtonElement>('[data-snapshots-list] button')].map((b) => b.tabIndex),
    ).toEqual(rows().flatMap(() => [-1, -1, -1]));
    // the arrows move the stop with the focus
    rows()[1].focus();
    key(rows()[1], 'ArrowDown');
    expect(document.activeElement).toBe(rows()[2]);
    expect(stops()).toEqual([rows()[2]]);
  });

  it('Alt+↑ moves a row up and keeps its focus; ↑/↓ move the focus; "…" and a right-click offer Retake, Move up, Move down, Remove', async () => {
    rows()[2].focus();
    key(rows()[2], 'ArrowUp', { altKey: true });
    await settle();
    expect(labels()).toEqual(['1. Snapshot 1', '2. Ligand', '3. Site']);
    expect(document.activeElement?.getAttribute('data-id')).toBe('ligand');
    // plain arrows: the focus through the rows, nothing applied or moved
    const before = ran.length;
    key(rows()[1], 'ArrowDown');
    expect(document.activeElement).toBe(rows()[2]);
    key(rows()[2], 'Home');
    expect(document.activeElement).toBe(rows()[0]);
    // the shared list keys (ui's `rovingOptions`): ↑ at the first stays there, End and Home jump
    key(rows()[0], 'ArrowUp');
    expect(document.activeElement).toBe(rows()[0]);
    key(rows()[0], 'End');
    expect(document.activeElement).toBe(rows()[2]);
    key(rows()[2], 'Home');
    expect(document.activeElement).toBe(rows()[0]);
    expect(ran.length).toBe(before);
    expect(labels()).toEqual(['1. Snapshot 1', '2. Ligand', '3. Site']);
    // a right-click opens the same menu as "…"
    rows()[0].dispatchEvent(new MouseEvent('contextmenu', { bubbles: true, cancelable: true, clientX: 4, clientY: 4 }));
    flush();
    const byRight = [...document.querySelectorAll('[role="menu"] [role="menuitem"]')].map((i) => i.textContent);
    key(document.querySelector('[role="menu"]')!, 'Escape');
    button(rows()[0], 'More for Snapshot 1')!.click();
    flush();
    const menu = document.querySelector<HTMLElement>('[role="menu"]')!;
    expect([...menu.querySelectorAll('[role="menuitem"]')].map((i) => i.textContent)).toEqual(byRight);
    expect([...menu.querySelectorAll('[role="menuitem"]')].map((i) => i.textContent?.trim())).toEqual([
      expect.stringContaining('Retake snapshot'),
      expect.stringContaining('Move up'),
      expect.stringContaining('Move down'),
      expect.stringContaining('Remove'),
    ]);
    expect(menu.querySelectorAll('[aria-disabled="true"]').length).toBe(1);
    key(menu, 'Escape');
  });

  it("Enter on a row's Retake retakes it and applies nothing", async () => {
    const retake = button(rows()[2], 'Retake Site')!;
    ran.length = 0;
    retake.focus();
    key(retake, 'Enter');
    retake.click();
    await settle();
    // the button's own click only: no snapshot.apply from the row
    expect(ran).toEqual(['snapshot.retake']);
  });

  it('Remove says "Removed … · Restore"; Restore puts it back', async () => {
    button(rows()[1], 'More for Ligand')!.click();
    flush();
    const remove = [...document.querySelectorAll<HTMLElement>('[role="menuitem"]')].find((i) =>
      i.textContent?.includes('Remove'),
    )!;
    remove.click();
    await settle();
    expect(labels()).toEqual(['1. Snapshot 1', '2. Site']);
    const restore = panel().querySelector<HTMLElement>('[data-snapshots-restore]')!;
    expect(restore.textContent).toContain('Removed "Ligand"');
    button(restore, 'Restore')!.click();
    await settle();
    expect(labels()).toEqual(['1. Snapshot 1', '2. Ligand', '3. Site']);
    expect(panel().querySelector('[data-snapshots-restore]')).toBeNull();
  });

  // independent of the rows' state it leaves: its removal put back in `finally`, whatever failed before
  it('"Removed … · Restore" has a ✕ after Restore ("Dismiss", by keyboard); a press elsewhere on the row does nothing', async () => {
    const before = labels();
    button(rows()[1], 'More for Ligand')!.click();
    flush();
    [...document.querySelectorAll<HTMLElement>('[role="menuitem"]')]
      .find((i) => i.textContent?.includes('Remove'))!
      .click();
    await settle();
    try {
      const restore = () => panel().querySelector<HTMLElement>('[data-snapshots-restore]');
      const buttons = [...restore()!.querySelectorAll<HTMLButtonElement>('button')];
      const dismiss = button(restore()!, 'Dismiss')!;
      expect(buttons.indexOf(dismiss)).toBe(buttons.indexOf(button(restore()!, 'Restore')!) + 1);
      expect(dismiss.tabIndex).not.toBe(-1);
      // a press on its words: nothing
      const words = restore()!.querySelector<HTMLElement>('[data-tip-part]');
      expect(words).not.toBeNull();
      words!.click();
      restore()!.click();
      await settle();
      expect(restore()).not.toBeNull();
      // its ✕ from the keyboard (Enter: a key's click): gone, nothing restored, the focus on the list
      dismiss.focus();
      dismiss.dispatchEvent(new KeyboardEvent('keydown', { key: 'Enter', bubbles: true, cancelable: true }));
      dismiss.click();
      await settle();
      expect(restore()).toBeNull();
      expect(labels()).toEqual(['1. Snapshot 1', '2. Site']);
      const list = panel().querySelector<HTMLElement>('[role="listbox"]')!;
      expect(document.activeElement).not.toBe(document.body);
      expect(list.contains(document.activeElement)).toBe(true);
    } finally {
      // the rows as the tests after it expect them
      if (labels().length < before.length) await plugin.commands.run('snapshot.restore-removed');
      await settle();
    }
  });

  it('the editor: a taken key is said at the field as typed and never set (EC-181); no Preview', async () => {
    rows()[2].click();
    await settle();
    const editor = panel().querySelector<HTMLElement>('[data-snapshots-editor]')!;
    const keyInput = [...editor.querySelectorAll<HTMLInputElement>('input')].find((i) => i.value === 'site')!;
    keyInput.focus();
    keyInput.value = 'snapshot-1';
    keyInput.dispatchEvent(new Event('input', { bubbles: true }));
    flush();
    expect(editor.textContent).toContain('The key "snapshot-1" is taken by "Snapshot 1": keys are unique');
    keyInput.dispatchEvent(new Event('change', { bubbles: true }));
    await settle();
    expect(plugin.models.snapshots.steps.value.map((s) => s.key)).toEqual(['snapshot-1', 'ligand', 'site']);
    keyInput.blur();
    flush();
    // the refused text goes with the focus: the field says the step's key again
    expect(keyInput.value).toBe('site');
    expect(editor.textContent).not.toContain('is taken by');
    // no Preview: the snapshot is shown by picking it
    expect(editor.querySelector('[data-snapshots-preview]')).toBeNull();
    expect(editor.textContent).not.toContain('Preview');
    expect(plugin.models.snapshots.current.value).toBe('site');
  });

  it('the editor’s Transition (v5’s frames): a frame from the scene makes it, its lengths, Loop and Autoplay edit it, a frame or the whole goes', async () => {
    const editor = () => panel().querySelector<HTMLElement>('[data-snapshots-editor] [data-snapshots-transition]')!;
    const step = () => plugin.models.snapshots.steps.value.find((x) => x.key === 'site')!;
    expect(editor().textContent).toContain('None: add a frame from the scene');
    // the removes in the toolbar's ⋯ menu (three labelled buttons ran past a narrow inspector), shown with a frame
    expect(button(editor(), 'Remove frames')).toBeUndefined();
    button(editor(), 'Add a frame')!.click();
    await settle();
    button(editor(), 'Add a frame')!.click();
    await settle();
    expect(step().frames).toEqual([1000, 1000]);
    expect(editor().textContent).toContain('2 frames · 2 s');
    expect(editor().textContent).toContain('Frame 1');
    expect(editor().textContent).toContain('Frame 2');
    // Loop: the checkbox of the form, one edit
    ran.length = 0;
    const loop = [
      ...editor().querySelectorAll<HTMLElement>('[role="switch"], [role="checkbox"], input[type="checkbox"]'),
    ];
    expect(loop.length).toBeGreaterThanOrEqual(2);
    loop[1].click();
    await settle();
    expect(ran).toContain('snapshot.edit-transition');
    expect(step().loop).toBe(true);
    const removeItem = (label: string) => {
      button(editor(), 'Remove frames')!.click();
      flush();
      return [...document.querySelectorAll<HTMLElement>('[role="menu"] [role="menuitem"]')].find(
        (i) => i.textContent?.trim() === label,
      )!;
    };
    removeItem('Remove the last frame').click();
    await settle();
    expect(step().frames).toEqual([1000]);
    removeItem('Remove the transition').click();
    await settle();
    expect(step().transition).toBe(false);
    expect(editor().textContent).toContain('None: add a frame from the scene');
  });

  it('split as Scene: the list above, the editor below, a divider; a second click on the picked row unpicks it', async () => {
    expect(panel().querySelector('[role="separator"][aria-label="Resize the snapshot"]')).not.toBeNull();
    const picked = () => rows().findIndex((r) => r.getAttribute('aria-selected') === 'true');
    expect(picked()).toBe(2);
    rows()[2].click();
    await settle();
    expect(picked()).toBe(-1);
    expect(panel().querySelector('[data-snapshots-editor]')).toBeNull();
    expect(panel().textContent).toContain('Pick a snapshot to edit it here.');
    rows()[2].click();
    await settle();
    expect(picked()).toBe(2);
  });

  it('a key typed letter by letter is one rename, set when the field commits (Enter or leaving it)', async () => {
    const editor = panel().querySelector<HTMLElement>('[data-snapshots-editor]')!;
    const keyInput = [...editor.querySelectorAll<HTMLInputElement>('input')].find(
      (i) => document.getElementById(i.getAttribute('aria-labelledby') ?? '')?.textContent?.trim() === 'Key',
    )!;
    ran.length = 0;
    keyInput.focus();
    for (const text of ['i', 'in', 'int', 'intr', 'intro']) {
      keyInput.value = text;
      keyInput.dispatchEvent(new Event('input', { bubbles: true }));
    }
    await settle();
    expect(ran).toEqual([]);
    keyInput.dispatchEvent(new Event('change', { bubbles: true }));
    await settle();
    expect(ran).toEqual(['snapshot.set-key']);
    expect(plugin.models.snapshots.current.value).toBe('intro');
    keyInput.blur();
  });

  it('More: Save session, Save state, Open session…; no Share (no state server in this viewer)', () => {
    const more = button(panel(), 'Save or open a session')!;
    more.click();
    flush();
    // the toolbar's menu under its button, which says it is open
    expect(more.getAttribute('aria-expanded')).toBe('true');
    const menu = document.querySelector<HTMLElement>('[role="menu"]')!;
    const items = [...menu.querySelectorAll<HTMLElement>('[role="menuitem"]')];
    expect(items.map((i) => i.textContent?.trim())).toEqual(['Save session', 'Save state', 'Open session…']);
    expect(panel().querySelector<HTMLInputElement>('input[type="file"]')?.accept).toBe('.molx,.molj,.molsx,.molsj');
    key(menu, 'Escape');
  });
});

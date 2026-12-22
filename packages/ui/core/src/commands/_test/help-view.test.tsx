/** @vitest-environment jsdom */
/** @jsxImportSource @molstar/ui/dom */

/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

import { State } from '@molstar/core/reactive';
import { afterEach, describe, expect, it } from 'vitest';
import { flush, render } from '../../dom/index.js';
import { flushAnnouncements } from '../../dom/announce.js';
import { announcerRegion } from '../../testing/announcer.js';
import { axeViolations } from '../../testing/axe.js';
import { HelpView } from '../help-view.js';
import { KeysModel } from '../keys-model.js';
import { KeyPlatform } from '../../keys/keys.js';
import { CommandManager } from '../manager.js';
import type { CommandDefinition, KeyBindings } from '../types.js';

// Help's keys (commands §6.6): the bindings, the effective keys, conflicts, and a command's key recorded, cleared and
// reset from the view; the live region says it.

const tick = () => new Promise((r) => setTimeout(r, 0));
const mac = KeyPlatform.mac;

let dispose: (() => void) | undefined;
afterEach(() => {
  dispose?.();
  dispose = undefined;
  KeyPlatform.mac = mac;
  document.body.innerHTML = '';
});

function setup() {
  KeyPlatform.mac = true;
  const saved: KeyBindings[] = [];
  const manager = new CommandManager<object>({
    context: new State<object>({}).asReadonly,
    formats: { get: () => undefined },
    keymap: { app: { 'app.cleared': null }, store: { load: () => undefined, save: (b) => void saved.push(b) } },
  });
  const cmd = (
    id: string,
    title: string,
    extra: Partial<CommandDefinition<object>> = {},
  ): CommandDefinition<object> => ({
    id,
    title,
    category: 'Test',
    run: () => ({}),
    ...extra,
  });
  manager.register([
    cmd('next', 'Next step', { shortcut: { key: 'ArrowRight' } }),
    cmd('reset', 'Reset camera', { shortcut: { key: 'r', alt: true } }),
    cmd('app.cleared', 'Cleared by the app', { shortcut: { key: 'x', alt: true } }),
    cmd('plain', 'No key at first'),
  ]);
  const container = document.createElement('div');
  document.body.append(container);
  dispose = render(
    () => (
      <HelpView
        keys={new KeysModel(manager)}
        bindings={[{ title: 'Camera', bindings: [{ action: 'Rotate', input: ['Drag'], or: ['One finger'] }] }]}
      />
    ),
    container,
  );
  const commands = () => container.querySelector('[aria-label="Commands"]') as HTMLElement;
  const titles = () => [...commands().querySelectorAll('dt')].map((d) => d.textContent);
  const row = (title: string) =>
    [...commands().querySelectorAll('dt')].find((d) => d.textContent === title)?.parentElement as HTMLElement;
  const button = (scope: HTMLElement, label: string) =>
    [...scope.querySelectorAll('button')].find((b) => b.textContent === label) as HTMLButtonElement;
  return { manager, saved, container, commands, titles, row, button };
}

describe('the help view', () => {
  it('lists the app’s bindings, the keys everywhere and the commands’ effective keys', () => {
    const p = setup();
    expect(p.container.querySelector('[aria-label="Camera"]')?.textContent).toContain('RotateDragorOne finger');
    expect(p.container.querySelector('[aria-label="Everywhere"]')?.textContent).toContain('Esc');
    expect(p.titles()).toEqual(['Next step', 'Reset camera']);
    expect(p.row('Reset camera').querySelectorAll('kbd kbd')).toHaveLength(2);
  });

  it('records a new key, says a conflict, resets and clears', async () => {
    const p = setup();
    p.button(p.commands(), 'Change keys').click();
    flush();
    p.button(p.row('Reset camera'), 'Change').click();
    flush();
    await tick();
    const recorder = p.row('Reset camera').querySelector('[role="button"]') as HTMLElement;
    expect(document.activeElement).toBe(recorder);
    // A modifier alone waits; the chord is taken.
    recorder.dispatchEvent(new KeyboardEvent('keydown', { key: 'Alt', altKey: true, bubbles: true }));
    expect(p.saved).toEqual([]);
    recorder.dispatchEvent(new KeyboardEvent('keydown', { key: 'ArrowRight', bubbles: true }));
    flush();
    expect(p.saved.at(-1)).toEqual({ reset: { key: 'ArrowRight' } });
    expect(p.container.querySelector('[aria-label="Shortcut conflicts"]')?.textContent).toContain(
      'Next step and Reset camera',
    );
    // said by the announcer (dom §7)
    flushAnnouncements();
    expect(announcerRegion()?.textContent).toContain('also used by Next step');
    p.button(p.row('Reset camera'), 'Reset').click();
    flush();
    expect(p.manager.shortcut(p.manager.get('reset')!)).toEqual({ key: 'r', alt: true });
    expect(p.container.querySelector('[aria-label="Shortcut conflicts"]')).toBeNull();
    p.button(p.row('Next step'), 'Clear').click();
    flush();
    expect(p.manager.shortcut(p.manager.get('next')!)).toBeUndefined();
    expect(p.row('Next step').textContent).toContain('no key');
  });

  it('cancels a recording with Escape, keeping the key from what is behind', async () => {
    const p = setup();
    p.button(p.commands(), 'Change keys').click();
    flush();
    p.button(p.row('Reset camera'), 'Change').click();
    flush();
    await tick();
    const recorder = p.row('Reset camera').querySelector('[role="button"]') as HTMLElement;
    const escape = new KeyboardEvent('keydown', { key: 'Escape', bubbles: true, cancelable: true });
    recorder.dispatchEvent(escape);
    flush();
    expect(escape.defaultPrevented).toBe(true);
    expect(p.row('Reset camera').querySelector('[role="button"]')).toBeNull();
    expect(p.saved).toEqual([]);
  });

  it('lets Tab through the recorder: it leaves, and the blur cancels', async () => {
    const p = setup();
    p.button(p.commands(), 'Change keys').click();
    flush();
    p.button(p.row('Reset camera'), 'Change').click();
    flush();
    await tick();
    const recorder = p.row('Reset camera').querySelector('[role="button"]') as HTMLElement;
    const tab = new KeyboardEvent('keydown', { key: 'Tab', bubbles: true, cancelable: true });
    recorder.dispatchEvent(tab);
    expect(tab.defaultPrevented).toBe(false);
    expect(p.saved).toEqual([]);
    recorder.blur();
    flush();
    expect(p.row('Reset camera').querySelector('[role="button"]')).toBeNull();
  });

  it('gives a key from a choice that shows its placeholder again after a pick and a cancel', async () => {
    const p = setup();
    p.button(p.commands(), 'Change keys').click();
    flush();
    const choice = () => p.container.querySelector('button[aria-label="Give a key to a command"]') as HTMLElement;
    expect(choice().textContent).toContain('Give a key to…');
    choice().click();
    flush();
    const option = [...document.querySelectorAll('[role="option"]')].find((o) =>
      o.textContent?.includes('No key at first'),
    ) as HTMLElement;
    option.click();
    flush();
    await tick();
    // Recording it: the choice names it; cancelled, the placeholder again.
    expect(choice().textContent).toContain('No key at first');
    const recorder = p.row('No key at first').querySelector('[role="button"]') as HTMLElement;
    recorder.dispatchEvent(new KeyboardEvent('keydown', { key: 'Escape', bubbles: true, cancelable: true }));
    flush();
    expect(choice().textContent).toContain('Give a key to…');
    expect(document.querySelector('[role="listbox"]')).toBeNull();
  });

  it('speaks the app’s words', () => {
    KeyPlatform.mac = true;
    const manager = new CommandManager<object>({
      context: new State<object>({}).asReadonly,
      formats: { get: () => undefined },
    });
    const container = document.createElement('div');
    document.body.append(container);
    dispose = render(
      () => (
        <HelpView
          keys={new KeysModel(manager)}
          labels={{ everywhere: 'Partout', closeAction: 'Fermer', commands: 'Commandes' }}
        />
      ),
      container,
    );
    expect(container.querySelector('[aria-label="Partout"]')?.textContent).toContain('Fermer');
    expect(container.querySelector('[aria-label="Commandes"]')).not.toBeNull();
  });

  it('says a key change in the words of the keys model it is given', () => {
    const manager = new CommandManager<object>({
      context: new State<object>({}).asReadonly,
      formats: { get: () => undefined },
    });
    manager.register([{ id: 'next', title: 'Suivant', category: 'Test', shortcut: { key: 'n' }, run: () => ({}) }]);
    const keys = new KeysModel(manager, { labels: { cleared: (c) => `${c} : aucune touche.` } });
    const container = document.createElement('div');
    document.body.append(container);
    dispose = render(() => <HelpView keys={keys} />, container);
    keys.clear('next');
    flush();
    flushAnnouncements();
    expect(announcerRegion()?.lastElementChild?.textContent).toBe('Suivant : aucune touche.');
  });

  it('is accessible (axe), changing keys too', async () => {
    const p = setup();
    p.button(p.commands(), 'Change keys').click();
    flush();
    expect(await axeViolations(p.container)).toBe('');
  });

  it('names the command that runs in a conflict', async () => {
    const p = setup();
    p.manager.keymap.remap('reset', { key: 'ArrowRight' });
    flush();
    expect(p.container.querySelector('[aria-label="Shortcut conflicts"]')?.textContent).toContain(
      'is used by Next step and Reset camera: Next step runs, as only the first that can run takes it.',
    );
  });

  it('draws a bindings table by mode, the commands by area and scope, and narrows all of it by the search', () => {
    KeyPlatform.mac = true;
    const manager = new CommandManager<object>({
      context: new State<object>({}).asReadonly,
      formats: { get: () => undefined },
    });
    manager.register([
      { id: 'undo', title: 'Undo', category: 'History', shortcut: { key: 'z', mod: true }, run: () => ({}) },
      { id: 'frame', title: 'Frame', category: 'Camera', scope: 'canvas', shortcut: { key: 'f' }, run: () => ({}) },
    ]);
    manager.keymap.setApp({ frame: [{ key: 'f' }, { key: 'Home' }] });
    const keys = new KeysModel(manager);
    const tables = new State([
      {
        title: 'Clicks',
        modes: ['Interact', 'Select'],
        rows: [
          { input: ['Click'], actions: ['Focus', 'Select'] },
          { input: ['⇧', 'Click'], actions: ['Extend', undefined] },
        ],
      },
    ]);
    const container = document.createElement('div');
    document.body.append(container);
    dispose = render(() => <HelpView keys={keys} tables={tables} intro={() => <p>Basics</p>} />, container);
    const table = () => container.querySelector('[aria-label="Clicks"] table') as HTMLTableElement | null;
    expect([...table()!.querySelectorAll('thead th')].map((t) => t.textContent)).toEqual([
      'Input',
      'Interact',
      'Select',
    ]);
    expect([...table()!.querySelectorAll('tbody tr')].map((r) => r.textContent)).toEqual([
      'ClickFocusSelect',
      '⇧ClickExtend–',
    ]);
    const areas = () =>
      [...container.querySelectorAll('[data-help-area]')].map((a) => a.querySelector('p')?.textContent);
    expect(areas()).toEqual(['History', 'Camera · on the canvas']);
    // several keys per command, "or" between
    expect(container.querySelector('[data-help-command="frame"] dd')?.textContent).toBe('ForHome');
    keys.query.set('select');
    flush();
    expect([...table()!.querySelectorAll('tbody tr')].map((r) => r.textContent)).toEqual(['ClickFocusSelect']);
    expect(areas()).toEqual([]);
    expect((container.querySelector('[aria-label="Commands"]') as HTMLElement).hidden).toBe(true);
    const intro = () => [...container.querySelectorAll('p')].find((x) => x.textContent === 'Basics')!.parentElement!;
    expect(intro().hidden).toBe(true);
    keys.query.set('⌘z');
    flush();
    expect(table()).toBeNull();
    expect(areas()).toEqual(['History']);
    keys.query.set('xyz');
    flush();
    expect(container.textContent).toContain('No key or command matches.');
    [...container.querySelectorAll('button')].find((b) => b.textContent === 'Clear the search')!.click();
    flush();
    expect(keys.query.value).toBe('');
    expect(intro().hidden).toBe(false);
    // a table that changes (a behavior replaced) is drawn again
    tables.set([{ title: 'Clicks', modes: ['Any'], rows: [{ input: ['Click'], actions: ['Inspect'] }] }]);
    flush();
    expect(table()!.textContent).toContain('Inspect');
  });

  it('says a key a scoped command takes before a global one, under the conflicts', () => {
    const p = setup();
    p.manager.register([
      {
        id: 'frame',
        title: 'Frame',
        category: 'Camera',
        scope: 'canvas',
        shortcut: { key: 'ArrowRight' },
        run: () => ({}),
      },
    ]);
    flush();
    const note = p.container.querySelector('[aria-label="Shortcut conflicts"] [data-help-shadow]');
    expect(note?.textContent).toBe('→ runs Frame on the canvas, Next step elsewhere.');
  });

  it('lists a key once with each context’s command under it, and the registered contexts’ captions', async () => {
    const p = setup();
    const space = { key: ' ' };
    p.manager.register([
      { id: 'play', title: 'Play', category: 'Playback', shortcut: space, run: () => ({}) },
      {
        id: 'rec.mark',
        title: 'Mark the take',
        category: 'Recording',
        shortcut: space,
        context: 'recording',
        run: () => ({}),
      },
      {
        id: 'edit.toggle',
        title: 'Toggle the item',
        category: 'Editing',
        shortcut: space,
        context: 'editing',
        run: () => ({}),
      },
      {
        id: 'rec.only',
        title: 'Only while recording',
        category: 'Recording',
        shortcut: { key: 'o' },
        context: 'recording',
        run: () => ({}),
      },
    ]);
    flush();
    // no context registered: its id, no captions
    expect(p.row('Play · in recording: Mark the take · in editing: Toggle the item')).toBeTruthy();
    expect(p.container.querySelector('[aria-label="Contexts"]')).toBeNull();
    const off = p.manager.contexts.register([
      { id: 'recording', title: 'Recording', caption: 'On while a take is being made' },
      { id: 'editing', title: 'Editing' },
    ]);
    flush();
    const text = p.commands().textContent ?? '';
    expect(text).toContain('Play · in Recording: Mark the take · in Editing: Toggle the item');
    expect(text.match(/Mark the take/g)).toHaveLength(1);
    // a context's key no global command has: its own row, the area says its context
    expect(p.row('Only while recording')?.closest('[data-help-area]')?.textContent).toContain(
      'Recording · in Recording',
    );
    expect(p.container.querySelector('[aria-label="Contexts"]')?.textContent).toContain(
      'On while a take is being made',
    );
    // the shadows say the context
    const shadows = [...p.container.querySelectorAll('[data-help-shadow]')].map((n) => n.textContent);
    expect(shadows).toContain('Space runs Mark the take in Recording, Play elsewhere.');
    // changing keys: every command has its row
    p.button(p.commands(), 'Change keys').click();
    flush();
    expect(p.row('Mark the take')).toBeTruthy();
    off();
    flush();
    expect(p.container.querySelector('[aria-label="Contexts"]')).toBeNull();
  });

  it('folds a context’s command under the shared key only; its other keys stay in its own row', () => {
    const p = setup();
    p.manager.register([
      { id: 'play', title: 'Play', category: 'Playback', shortcut: { key: ' ' }, run: () => ({}) },
      { id: 'pause', title: 'Pause', category: 'Playback', shortcut: { key: 'p' }, run: () => ({}) },
      { id: 'rec.mark', title: 'Mark', category: 'Recording', context: 'recording', run: () => ({}) },
    ]);
    p.manager.keymap.setApp({ 'rec.mark': [{ key: ' ' }, { key: 'm' }], pause: [{ key: 'p' }, { key: 'k' }] });
    flush();
    expect(p.row('Play · in recording: Mark')).toBeTruthy();
    // M is listed, in Mark's own row (Space not again)
    const mark = p.row('Mark');
    expect(mark?.querySelector('dd')?.textContent).toBe('M');
    // a global command with other keys names the shared one: K is not implied to mark
    p.manager.register([
      {
        id: 'rec.cut',
        title: 'Cut the take',
        category: 'Recording',
        context: 'recording',
        shortcut: { key: 'k' },
        run: () => ({}),
      },
    ]);
    flush();
    const pause = [...p.commands().querySelectorAll('[data-help-command="pause"] [data-help-in-context]')];
    expect(pause.map((n) => n.textContent)).toEqual([' · in recording: Cut the take K']);
  });

  it('lists a key no global command has once, with each other context’s command under the first', () => {
    const p = setup();
    const space = { key: ' ' };
    p.manager.register([
      {
        id: 'rec.mark',
        title: 'Mark the take',
        category: 'Recording',
        shortcut: space,
        context: 'recording',
        run: () => ({}),
      },
      {
        id: 'edit.toggle',
        title: 'Toggle the item',
        category: 'Editing',
        shortcut: space,
        context: 'editing',
        run: () => ({}),
      },
    ]);
    flush();
    const text = p.commands().textContent ?? '';
    expect(p.row('Mark the take · in editing: Toggle the item')).toBeTruthy();
    expect(text.match(/Toggle the item/g)).toHaveLength(1);
    expect(p.commands().querySelectorAll('[data-help-command="edit.toggle"]')).toHaveLength(0);
  });
});

/** @vitest-environment jsdom */
/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

import { afterEach, describe, expect, it } from 'vitest';
import { State } from '@molstar/core/reactive';
import type { KeyChord } from '../../keys/keys.js';
import { CommandManager } from '../manager.js';
import type { CommandDefinition } from '../types.js';

interface Ctx {
  log: string[];
}

let dispose: (() => void) | undefined;
afterEach(() => {
  dispose?.();
  dispose = undefined;
  document.body.innerHTML = '';
});

function setup() {
  const context = new State<Ctx>({ log: [] });
  const command = (id: string, shortcut: CommandDefinition<Ctx>['shortcut']): CommandDefinition<Ctx> => ({
    id,
    title: id,
    category: 'Scene',
    ...(shortcut ? { shortcut } : {}),
    run: (_v, c) => {
      c.log.push(id);
      return {};
    },
  });
  const manager = new CommandManager<Ctx>({ context: context.asReadonly, formats: { get: () => undefined } });
  manager.register([command('scene.edit', { key: 'e', alt: true }), command('story.save', { key: 's', mod: true })]);
  const onKey = (e: KeyboardEvent) => {
    if ((e.altKey || e.metaKey || e.ctrlKey) && manager.handleKey(e, true)) e.preventDefault();
  };
  window.addEventListener('keydown', onKey);
  dispose = () => window.removeEventListener('keydown', onKey);
  return context;
}

function press(el: Element, init: KeyboardEventInit): KeyboardEvent {
  const e = new KeyboardEvent('keydown', { bubbles: true, cancelable: true, ...init });
  el.dispatchEvent(e);
  return e;
}

function field(tag: 'textarea' | 'input' | 'div'): HTMLElement {
  const el = document.createElement(tag);
  // jsdom has no isContentEditable; the attribute is what the manager reads there.
  if (tag === 'div') el.setAttribute('contenteditable', 'true');
  document.body.append(el);
  return el;
}

describe('keybindings', () => {
  it("⌥E typed in a textarea ('ę' on Polish Pro) types the letter; it does not run the command", () => {
    const context = setup();
    const e = press(field('textarea'), { key: 'ę', code: 'KeyE', altKey: true });
    expect(e.defaultPrevented).toBe(false);
    expect(context.value.log).toEqual([]);
  });

  it('the US acute dead key (⌥E) in an editable element is not taken', () => {
    const context = setup();
    const e = press(field('div'), { key: 'Dead', code: 'KeyE', altKey: true });
    expect(e.defaultPrevented).toBe(false);
    expect(context.value.log).toEqual([]);
  });

  it('outside a text field, ⌥E runs it, by its code when the key is not a letter', async () => {
    const context = setup();
    expect(press(document.body, { key: 'Dead', code: 'KeyE', altKey: true }).defaultPrevented).toBe(true);
    await Promise.resolve();
    expect(press(document.body, { key: '´', code: 'KeyE', altKey: true }).defaultPrevented).toBe(true);
    expect(context.value.log).toEqual(['scene.edit', 'scene.edit']);
  });

  it('a ⌘ chord, which types nothing, runs from a text field', () => {
    const context = setup();
    expect(press(field('input'), { key: 's', code: 'KeyS', metaKey: true }).defaultPrevented).toBe(true);
    expect(context.value.log).toEqual(['story.save']);
  });

  it("matches by key first: on AZERTY ⌘A is code KeyQ and does not run ⌘Q's command", () => {
    const context = setup();
    press(document.body, { key: 'a', code: 'KeyS', metaKey: true });
    expect(context.value.log).toEqual([]);
  });

  it('holding the chord runs it once; a key in an IME composition is not a chord', () => {
    const context = setup();
    press(document.body, { key: '´', code: 'KeyE', altKey: true });
    press(document.body, { key: '´', code: 'KeyE', altKey: true, repeat: true });
    press(document.body, { key: 'Process', code: 'KeyE', altKey: true });
    press(document.body, { key: '´', code: 'KeyE', altKey: true, isComposing: true });
    expect(context.value.log).toEqual(['scene.edit']);
  });
});

describe('single-key shortcuts', () => {
  function plain() {
    const context = new State<Ctx>({ log: [] });
    const manager = new CommandManager<Ctx>({ context: context.asReadonly, formats: { get: () => undefined } });
    const command = (id: string, shortcut: CommandDefinition<Ctx>['shortcut']): CommandDefinition<Ctx> => ({
      id,
      title: id,
      category: 'Scene',
      ...(shortcut ? { shortcut } : {}),
      run: (_v, c) => {
        c.log.push(id);
        return {};
      },
    });
    manager.register([
      command('help.keys', { key: '?' }),
      command('scene.plain', { key: 'a' }),
      command('scene.shifted', { key: 'b', shift: true }),
    ]);
    return { context, manager };
  }

  it('a symbol chord matches with Shift held (? is Shift+/), letters keep strict Shift matching', async () => {
    const { context, manager } = plain();
    const flush = () => new Promise((r) => setTimeout(r, 0));
    expect(manager.handleKey({ key: '?', shiftKey: true })).toBe(true);
    await flush();
    expect(manager.handleKey({ key: '?' })).toBe(true);
    await flush();
    expect(manager.handleKey({ key: 'a', shiftKey: true })).toBe(false);
    expect(manager.handleKey({ key: 'a' })).toBe(true);
    await flush();
    expect(manager.handleKey({ key: 'b' })).toBe(false);
    expect(manager.handleKey({ key: 'b', shiftKey: true })).toBe(true);
    await flush();
    expect(context.value.log).toEqual(['help.keys', 'help.keys', 'scene.plain', 'scene.shifted']);
  });

  it('a key typed in a field inside a shadow root does not run a single-key command', () => {
    const { context, manager } = plain();
    const host = document.createElement('div');
    document.body.append(host);
    const input = document.createElement('input');
    host.attachShadow({ mode: 'open' }).append(input);
    const results: boolean[] = [];
    const onKey = (e: KeyboardEvent) => {
      // here `e.target` is the host
      expect(e.target).toBe(host);
      results.push(manager.handleKey(e));
    };
    document.addEventListener('keydown', onKey);
    try {
      input.dispatchEvent(new KeyboardEvent('keydown', { key: '?', shiftKey: true, bubbles: true, composed: true }));
      expect(results).toEqual([false]);
      expect(context.value.log).toEqual([]);
      host.dispatchEvent(new KeyboardEvent('keydown', { key: '?', shiftKey: true, bubbles: true, composed: true }));
      expect(results).toEqual([false, true]);
      expect(context.value.log).toEqual(['help.keys']);
    } finally {
      document.removeEventListener('keydown', onKey);
    }
  });
});
describe('an editing chord (commands §6.1)', () => {
  it('⌘Z with a select focused runs undo; ⇧⌘A in a text field runs its command', async () => {
    const context = new State<Ctx>({ log: [] });
    const manager = new CommandManager<Ctx>({ context: context.asReadonly, formats: { get: () => undefined } });
    const command = (id: string, shortcut: KeyChord): CommandDefinition<Ctx> => ({
      id,
      title: id,
      category: 'History',
      shortcut,
      run: (_v, c) => {
        c.log.push(id);
        return {};
      },
    });
    manager.register([
      command('history.undo', { key: 'z', mod: true }),
      command('pick.all', { key: 'a', mod: true, shift: true }),
    ]);
    const select = document.createElement('select');
    document.body.append(select);
    expect(manager.handleKey({ key: 'z', metaKey: true, target: select }, true)).toBe(true);
    await new Promise((r) => setTimeout(r, 0));
    expect(manager.handleKey({ key: 'a', metaKey: true, shiftKey: true, target: field('input') }, true)).toBe(true);
    await new Promise((r) => setTimeout(r, 0));
    expect(context.value.log).toEqual(['history.undo', 'pick.all']);
  });

  it('a command on an editing chord does not run from a text field, and runs elsewhere', async () => {
    const context = new State<Ctx>({ log: [] });
    const manager = new CommandManager<Ctx>({ context: context.asReadonly, formats: { get: () => undefined } });
    manager.register([
      {
        id: 'history.undo',
        title: 'Undo',
        category: 'History',
        shortcut: { key: 'z', mod: true },
        run: (_v, c) => {
          c.log.push('undo');
          return {};
        },
      },
    ]);
    expect(manager.handleKey({ key: 'z', metaKey: true, target: field('textarea') }, true)).toBe(false);
    expect(manager.handleKey({ key: 'z', metaKey: true, target: document.body }, true)).toBe(true);
    await new Promise((r) => setTimeout(r, 0));
    expect(context.value.log).toEqual(['undo']);
  });
});

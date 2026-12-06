/** @vitest-environment jsdom */
/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

import { afterEach, describe, expect, it } from 'vitest';
import { State } from '@molstar/core/reactive';
import { ariaKeyShortcut, chordId, fieldKeepsChord, formatChord, keyHint, keyShortcutOf, parseChord } from '../keys.js';
import { CommandManager } from '../manager.js';
import type { CommandDefinition, KeyChord } from '../types.js';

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

describe('chord display', () => {
  it('shows ⌘ on macOS and Ctrl elsewhere', () => {
    expect(formatChord({ key: 'k', mod: true }, true)).toBe('⌘K');
    expect(formatChord({ key: 'k', mod: true }, false)).toBe('Ctrl+K');
    expect(formatChord({ key: 'p', mod: true, shift: true }, true)).toBe('⇧⌘P');
    expect(formatChord({ key: 'p', mod: true, shift: true }, false)).toBe('Ctrl+Shift+P');
    expect(formatChord({ key: 'ArrowRight', alt: true }, false)).toBe('Alt+→');
  });

  // its consumers: the shared menu's key hints (Snapshots' Move up and down, `Alt+↑`) and any text a view writes
  it('keyHint: "mod" resolved in a hint written as text, never shown; a plain key or shown text kept', () => {
    expect(keyHint('mod+S', true)).toBe('⌘S');
    expect(keyHint('mod+S', false)).toBe('Ctrl+S');
    expect(keyHint('Shift+mod+Z', true)).toBe('⇧⌘Z');
    expect(keyHint('Alt+↑', true)).toBe('⌥↑');
    expect(keyHint('Alt+↑', false)).toBe('Alt+↑');
    expect(keyHint('F2', true)).toBe('F2');
    expect(keyHint('ArrowUp', false)).toBe('↑');
    expect(keyHint('50 %', false)).toBe('50 %');
    expect(keyHint('⌘K', true)).toBe('⌘K');
    expect(keyHint('Hyper+K', true)).toBe('Hyper+K');
    // a real Control chord is ⌃ on macOS, never ⌘; ARIA's Meta is ⌘; the + key written last
    expect(keyHint('Control+Shift+Z', true)).toBe('⌃⇧Z');
    expect(keyHint('Control+Shift+Z', false)).toBe('Ctrl+Shift+Z');
    expect(keyHint('Meta+Z', true)).toBe('⌘Z');
    expect(keyHint('mod++', true)).toBe('⌘+');
    expect(keyHint('mod++', false)).toBe('Ctrl++');
  });
});

describe('the chord rules (commands §6.1, §6.5)', () => {
  // every chord the keymap's tests use, and the edge cases of an id: the plus key, a symbol, a named key, Shift alone
  const chords: KeyChord[] = [
    { key: 'x' },
    { key: 'y' },
    { key: 'z' },
    { key: 'a' },
    { key: 'b' },
    { key: 'c' },
    { key: 'j' },
    { key: 'k' },
    { key: '?' },
    { key: '?', shift: true },
    { key: 'ArrowRight' },
    { key: 'ArrowLeft' },
    { key: 'arrowleft', alt: true },
    { key: 'K', mod: true },
    { key: 'k', mod: true },
    { key: 'q', mod: true },
    { key: 'd', mod: true },
    { key: 'a', alt: true },
    { key: 'b', alt: true },
    { key: 'j', alt: true },
    { key: 'k', alt: true },
    { key: 'l', alt: true },
    { key: 'q', alt: true },
    { key: 't', alt: true },
    { key: ' ' },
    { key: '+', mod: true },
    { key: 'z', mod: true, shift: true },
    { key: 'p', mod: true, alt: true, shift: true },
    { key: 'Shift' },
    { key: 'Escape' },
  ];

  it('parseChord is the inverse of chordId', () => {
    for (const c of chords) {
      const id = chordId(c);
      expect(chordId(parseChord(id)), id).toBe(id);
    }
    expect(parseChord('mod+shift+z')).toEqual({ key: 'z', mod: true, shift: true });
    expect(parseChord('mod++')).toEqual({ key: '+', mod: true });
    expect(parseChord('alt+arrowleft')).toEqual({ key: 'arrowleft', alt: true });
    expect(parseChord('shift')).toEqual({ key: 'shift' });
  });

  it('a text field keeps undo, redo, select all, copy, cut and paste; not elsewhere, not other chords', () => {
    const input = field('input');
    const div = document.createElement('div');
    const at = (target: EventTarget, init: Partial<KeyboardEventInit>) => ({ key: 'z', target, ...init }) as never;
    for (const key of ['z', 'a', 'c', 'x', 'v'])
      expect(fieldKeepsChord(at(input, { key, metaKey: true }), true)).toBe(true);
    expect(fieldKeepsChord(at(input, { key: 'z', metaKey: true, shiftKey: true }), true)).toBe(true);
    expect(fieldKeepsChord(at(input, { key: 'z', ctrlKey: true }), false)).toBe(true);
    // the platform's other modifier, Alt, another letter, no modifier, not a text field
    expect(fieldKeepsChord(at(input, { key: 'z', ctrlKey: true }), true)).toBe(false);
    expect(fieldKeepsChord(at(input, { key: 'z', metaKey: true, altKey: true }), true)).toBe(false);
    expect(fieldKeepsChord(at(input, { key: 's', metaKey: true }), true)).toBe(false);
    expect(fieldKeepsChord(at(input, { key: 'z' }), true)).toBe(false);
    expect(fieldKeepsChord(at(div, { key: 'z', metaKey: true }), true)).toBe(false);
  });

  it('keeps exactly Mod+Z, Mod+Shift+Z, Mod+Y off macOS, Mod+A, C, X, V, Mod+Shift+V; a select keeps none', () => {
    const input = field('input');
    const at = (target: EventTarget, init: Partial<KeyboardEventInit>) => ({ key: 'z', target, ...init }) as never;
    // redo: ⌘Y is not macOS's (⇧⌘Z is); Ctrl+Y elsewhere
    expect(fieldKeepsChord(at(input, { key: 'y', metaKey: true }), true)).toBe(false);
    expect(fieldKeepsChord(at(input, { key: 'y', ctrlKey: true }), false)).toBe(true);
    // Shift on anything but Z runs its command
    for (const key of ['a', 'c', 'x', 'y'])
      expect(fieldKeepsChord(at(input, { key, metaKey: true, shiftKey: true }), true), key).toBe(false);
    expect(fieldKeepsChord(at(input, { key: 'Z', metaKey: true, shiftKey: true }), true)).toBe(true);
    // paste as plain text stays the field's (⇧⌘V, Ctrl+Shift+V), on a non-Latin layout by its code
    expect(fieldKeepsChord(at(input, { key: 'V', metaKey: true, shiftKey: true }), true)).toBe(true);
    expect(fieldKeepsChord(at(input, { key: 'V', ctrlKey: true, shiftKey: true }), false)).toBe(true);
    expect(fieldKeepsChord(at(input, { key: 'м', code: 'KeyV', metaKey: true, shiftKey: true }), true)).toBe(true);
    expect(fieldKeepsChord(at(input, { key: 'V', metaKey: true, shiftKey: true, altKey: true }), true)).toBe(false);
    const select = document.createElement('select');
    document.body.append(select);
    for (const key of ['z', 'a', 'c', 'x', 'v'])
      expect(fieldKeepsChord(at(select, { key, metaKey: true }), true)).toBe(false);
  });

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

describe('keyShortcutOf: a key hint as shown, in aria-keyshortcuts’ syntax', () => {
  it('reads both platforms’ forms, every chord formatChord and keyHint show', () => {
    expect(keyShortcutOf('⌘K')).toBe('Meta+K');
    expect(keyShortcutOf('⇧⌘Z')).toBe('Shift+Meta+Z');
    expect(keyShortcutOf('⌃⌥↑')).toBe('Control+Alt+ArrowUp');
    expect(keyShortcutOf('Ctrl+Shift+Z')).toBe('Control+Shift+Z');
    expect(keyShortcutOf('Alt+↑')).toBe('Alt+ArrowUp');
    // `+` separates keys in aria-keyshortcuts: the plus key is `Plus`
    expect(keyShortcutOf('Ctrl++')).toBe('Control+Plus');
    expect(keyShortcutOf('⌘+')).toBe('Meta+Plus');
    expect(ariaKeyShortcut({ key: '+', mod: true }, false)).toBe('Control+Plus');
    expect(ariaKeyShortcut({ key: '+', mod: true }, true)).toBe('Meta+Plus');
    expect(ariaKeyShortcut({ key: 'z', mod: true, shift: true }, true)).toBe('Meta+Shift+Z');
    expect(keyShortcutOf('Ctrl+F2')).toBe('Control+F2');
    expect(keyShortcutOf('Shift+Tab')).toBe('Shift+Tab');
    for (const mac of [true, false]) {
      for (const chord of [
        { key: 'k', mod: true },
        { key: 'z', mod: true, shift: true },
        { key: 'arrowleft', alt: true },
      ]) {
        expect(keyShortcutOf(formatChord(chord, mac))).toBeDefined();
      }
    }
  });

  it('is undefined for words, counts and a key alone', () => {
    for (const text of ['12 picked', 'Cancel', 'K', 'Allow once: a.org', '3 / 8', '', '⌘', 'Ctrl+', 'Shift+Tab key'])
      expect(keyShortcutOf(text)).toBeUndefined();
  });
});

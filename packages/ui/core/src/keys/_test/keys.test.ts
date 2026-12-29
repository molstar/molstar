/** @vitest-environment jsdom */
/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

import { afterEach, describe, expect, it } from 'vitest';
import {
  chordId,
  chordKeys,
  KeyPlatform,
  fieldKeepsChord,
  formatChord,
  isMenuKey,
  keyHint,
  type KeyChord,
  keyShortcutOf,
  ariaKeyShortcut,
  parseChord,
  partKeepsKey,
} from '../keys.js';

const mac = KeyPlatform.mac;
afterEach(() => {
  document.body.innerHTML = '';
  // the worker's next files read it (a key of theirs with Ctrl is no `mod` on a Mac)
  KeyPlatform.mac = mac;
});

function field(tag: 'input'): HTMLElement {
  const el = document.createElement(tag);
  document.body.append(el);
  return el;
}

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

describe('partKeepsKey: ← and → (commands §6.1)', () => {
  const part = (role?: string) => {
    const el = field('input').ownerDocument.createElement('div');
    if (role) el.setAttribute('role', role);
    document.body.append(el);
    return el;
  };
  const keeps = (el: Element, key: string) => partKeepsKey(el, undefined, key);

  it('are not a list’s, whose rows go up and down; a tab, a tree row and a slider keep them', () => {
    for (const role of ['option', 'listbox'])
      expect([keeps(part(role), 'arrowright'), keeps(part(role), 'arrowdown')], role).toEqual([false, true]);
    for (const role of ['tab', 'treeitem', 'slider']) expect(keeps(part(role), 'arrowleft'), role).toBe(true);
    // but one that floats (a select's) keeps every key
    const list = part('listbox');
    list.setAttribute('popover', 'manual');
    expect(keeps(list, 'arrowright')).toBe(true);
  });

  it('are what scrolls sideways', () => {
    const el = part();
    Object.defineProperties(el, { scrollWidth: { value: 200 }, clientWidth: { value: 100 } });
    expect(keeps(el, 'arrowright')).toBe(false);
    el.style.overflowX = 'auto';
    expect([keeps(el, 'arrowright'), keeps(el, 'arrowdown'), keeps(el, 'm')]).toEqual([true, false, false]);
  });
});

describe('the chord rules (keys §1, commands §6.1)', () => {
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

describe('isMenuKey', () => {
  it('is the menu key and Shift+F10, never with another modifier', () => {
    expect(isMenuKey({ key: 'ContextMenu' })).toBe(true);
    expect(isMenuKey({ key: 'F10', shiftKey: true })).toBe(true);
    expect(isMenuKey({ key: 'F10' })).toBe(false);
    for (const other of ['altKey', 'ctrlKey', 'metaKey'])
      expect(isMenuKey({ key: 'F10', shiftKey: true, [other]: true }), other).toBe(false);
  });
});

describe('chord display', () => {
  it('follows the platform the host set', () => {
    KeyPlatform.mac = false;
    expect(formatChord({ key: 'k', mod: true })).toBe('Ctrl+K');
    KeyPlatform.mac = true;
    expect(formatChord({ key: 'k', mod: true })).toBe('⌘K');
    expect(chordKeys({ key: 'Backspace', alt: true, shift: true })).toEqual(['⌥', '⇧', '⌫']);
  });
});

/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

// A captioned button's name (styles §10, a name holds the visible words): a key caption read as its shortcut.

import { describe, expect, it } from 'vitest';
import { formatChord, keyHint } from '../../../commands/keys.js';
import { captionName, keyShortcutOf } from '../caption-name.js';

describe('keyShortcutOf: a key hint as shown, in aria-keyshortcuts’ syntax', () => {
  it('reads both platforms’ forms, every chord formatChord and keyHint show', () => {
    expect(keyShortcutOf('⌘K')).toBe('Meta+K');
    expect(keyShortcutOf('⇧⌘Z')).toBe('Shift+Meta+Z');
    expect(keyShortcutOf('⌃⌥↑')).toBe('Control+Alt+ArrowUp');
    expect(keyShortcutOf('Ctrl+Shift+Z')).toBe('Control+Shift+Z');
    expect(keyShortcutOf('Alt+↑')).toBe('Alt+ArrowUp');
    expect(keyShortcutOf('Ctrl++')).toBe('Control++');
    expect(keyShortcutOf('Ctrl+F2')).toBe('Control+F2');
    expect(keyShortcutOf('Shift+Tab')).toBe('Shift+Tab');
    for (const mac of [true, false]) {
      for (const chord of [
        { key: 'k', mod: true },
        { key: 'z', mod: true, shift: true },
        { key: 'arrowleft', alt: true },
      ])
        expect(keyShortcutOf(formatChord(chord, mac))).toBeDefined();
      for (const hint of ['mod+S', 'Alt+ArrowUp', 'Shift+mod+Z', 'Control+Shift+Escape'])
        expect(keyShortcutOf(keyHint(hint, mac))).toBeDefined();
    }
  });

  it('is undefined for words, counts and a key alone', () => {
    for (const text of ['12 picked', 'Cancel', 'K', 'Allow once: a.org', '3 / 8', '', '⌘', 'Ctrl+', 'Shift+Tab key'])
      expect(keyShortcutOf(text)).toBeUndefined();
  });
});

describe('captionName', () => {
  it('a key is the shortcut, out of the name; words are in it, once', () => {
    expect(captionName('Theme', '⌘T')).toEqual({ name: 'Theme', keys: 'Meta+T' });
    expect(captionName('Pick', '12 picked')).toEqual({ name: '12 picked, Pick', keys: undefined });
    expect(captionName('Cancel: nothing opens', 'Cancel')).toEqual({ name: 'Cancel: nothing opens', keys: undefined });
    expect(captionName('Next')).toEqual({ name: 'Next', keys: undefined });
  });
});

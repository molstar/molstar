/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

import { describe, expect, it } from 'vitest';
import { uiBindings } from '../../features/keys/index.js';
import type { Keymap } from '../../features/keys/keymap.js';

// The plugin's keymap as ui's app layer (plugin › Keys): each chord id read back as its chord, the modifiers in their
// order and the key in lower case (`mod++` the plus key, a symbol's Shift its own), so what Help and the menu's caps show
// is the key the keymap holds. Recorded before the id reader moved to ui's `parseChord`, so the move keeps it.

const keymap = (keys: readonly string[]): Keymap => ({
  bindings: [{ command: 'test.run', keys, scope: 'global', layer: 'table' }],
  conflicts: [],
  shadows: [],
  byKey: new Map(),
  invalid: [],
});

const chordsOf = (keys: readonly string[]) => {
  const out = uiBindings(keymap(keys), {})['test.run'];
  return out === null || out === undefined ? out : Array.isArray(out) ? out : [out];
};

describe('the keymap’s chords as ui’s', () => {
  it('reads each id back: modifiers, the key, a plus, a symbol', () => {
    const ids = ['mod+shift+z', 'alt+arrowleft', 'mod+alt+shift+k', 'mod++', '+', '?', 'escape', 'shift+f10', 'mod+k'];
    const chords = chordsOf(ids)!.map((c) => ({
      key: c.key,
      mod: !!c.mod,
      alt: !!c.alt,
      shift: !!c.shift,
    }));
    expect(chords).toEqual([
      { key: 'z', mod: true, alt: false, shift: true },
      { key: 'arrowleft', mod: false, alt: true, shift: false },
      { key: 'k', mod: true, alt: true, shift: true },
      { key: '+', mod: true, alt: false, shift: false },
      { key: '+', mod: false, alt: false, shift: false },
      { key: '?', mod: false, alt: false, shift: false },
      { key: 'escape', mod: false, alt: false, shift: false },
      { key: 'f10', mod: false, alt: false, shift: true },
      { key: 'k', mod: true, alt: false, shift: false },
    ]);
  });

  it('one key is a chord, none is null, a table’s null stays', () => {
    expect(uiBindings(keymap(['mod+k']), {})['test.run']).toMatchObject({ key: 'k', mod: true });
    expect(uiBindings(keymap([]), {})['test.run']).toBeNull();
    expect(uiBindings({ ...keymap([]), bindings: [] }, { 'test.other': null })).toEqual({ 'test.other': null });
  });
});

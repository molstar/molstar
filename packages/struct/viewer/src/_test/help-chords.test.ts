/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

import type { StructPlugin } from '@molstar/struct-plugin';
import { DefaultStructPluginSpec } from '@molstar/struct-plugin/default';
import { testStructPlugin } from '@molstar/struct-plugin/testing';
import { chordId, KeyPlatform } from '@molstar/ui/commands/keys';
import { afterAll, beforeAll, describe, expect, it } from 'vitest';
import { canvasKeys } from '../stage.js';
import { HelpModel } from '../views/help/help-model.js';
import { DefaultHelpReaders as readers } from '../views/help/help-tab.js';

// The keys read back from the keymap's chord ids (viewer › Help, Stage): Help's conflicts and shadows name their key as
// the keymap holds it (the modifiers, the key), and the canvas's keys go to `aria-keyshortcuts` in its syntax. Recorded
// before the viewer's id readers moved to ui's `parseChord`, so the move keeps them.

const mac = KeyPlatform.mac;
let plugin: StructPlugin;
let model: HelpModel;
const person = (id: string, args: object = {}) =>
  (
    plugin.commands as unknown as { run(id: string, a: object, o: object): ReturnType<StructPlugin['commands']['run']> }
  ).run(id, args, { origin: 'person' });
beforeAll(async () => {
  KeyPlatform.mac = true;
  plugin = await testStructPlugin({ features: DefaultStructPluginSpec().features, replace: true });
  model = new HelpModel(plugin, person, readers);
});
afterAll(async () => {
  model.dispose();
  await plugin.dispose();
  KeyPlatform.mac = mac;
});

describe('chords read back from the keymap', () => {
  it('a conflict’s key: Undo on Redo’s ⇧⌘Z', async () => {
    const keys = model.keys;
    keys.record('history.undo');
    await keys.recorded({ key: 'z', mod: true, shift: true });
    const c = keys.conflicts.value.find((x) => x.commands.some((y) => y.id === 'history.undo'))!;
    expect({ key: c.chord.key, mod: !!c.chord.mod, alt: !!c.chord.alt, shift: !!c.chord.shift }).toEqual({
      key: 'z',
      mod: true,
      alt: false,
      shift: true,
    });
    expect(chordId(c.chord)).toBe('mod+shift+z');
    await keys.resetAll();
  });

  it('a conflict on a key with Alt and an arrow, and on the plus key', async () => {
    const keys = model.keys;
    for (const chord of [
      { key: 'ArrowLeft', alt: true },
      { key: '+', mod: true },
    ]) {
      const taken = plugin.commands.get('history.redo')!;
      keys.record('history.redo');
      await keys.recorded(chord);
      keys.record('history.undo');
      await keys.recorded(chord);
      const c = keys.conflicts.value.find((x) => x.commands.some((y) => y.id === 'history.undo'))!;
      expect(c.commands.map((x) => x.id).sort()).toEqual(['history.redo', 'history.undo']);
      expect(chordId(c.chord)).toBe(chordId(chord));
      expect(plugin.commands.shortcuts(taken).map(chordId)).toEqual([chordId(chord)]);
      await keys.resetAll();
    }
  });

  it('a shadow’s key: a canvas key over a global one', async () => {
    const keys = model.keys;
    keys.record('history.undo');
    await keys.recorded({ key: 'f' });
    const s = keys.shadows.value.find((x) => x.shadowed.some((c) => c.id === 'history.undo'))!;
    expect({ key: s.chord.key, mod: !!s.chord.mod, alt: !!s.chord.alt, shift: !!s.chord.shift }).toEqual({
      key: 'f',
      mod: false,
      alt: false,
      shift: false,
    });
    await keys.resetAll();
  });

  it('the canvas’s keys in `aria-keyshortcuts`’ syntax', () => {
    const keys = canvasKeys(plugin);
    const text = typeof keys === 'string' ? keys : keys.value;
    const ids = plugin.models.keys.keymap.value.bindings.filter((b) => b.scope === 'canvas').flatMap((b) => b.keys);
    expect(ids.length).toBeGreaterThan(0);
    expect(text.split(' ')).toHaveLength(ids.length);
    // the default canvas keys: F frames, arrows and their Alt and Shift chords as the keymap writes them
    for (const id of ids) {
      const parts = id.split('+');
      const key = parts.at(-1) === '' ? '+' : parts.at(-1)!;
      const aria = text.split(' ')[ids.indexOf(id)];
      if (parts.includes('alt')) expect(aria).toContain('Alt+');
      if (parts.includes('shift')) expect(aria).toContain('Shift+');
      if (parts.includes('mod')) expect(aria).toContain('Meta+');
      expect(aria.toLowerCase().endsWith(key === ' ' ? 'space' : key.length === 1 ? key : '')).toBe(true);
    }
    expect(text).toBe('F R B Alt+ArrowLeft Meta+A ArrowRight ArrowLeft Space , .');
  });
});

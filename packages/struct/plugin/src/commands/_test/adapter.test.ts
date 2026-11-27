/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

// The adapter (plugin › Commands, The adapter): a `TargetInput` param reads as the `target` format; a command that
// declares `needs: ['loaded-structure']` is blocked while no structure is loaded (EC-6).

import { afterAll, beforeAll, describe, expect, it } from 'vitest';
import { DefaultStructPluginSpec } from '../../default.js';
import type { StructPlugin } from '../../plugin.js';
import { testStructPlugin } from '../../testing.js';
import { definitionOf, LoadedAnything, LoadedStructure } from '../adapter.js';

let plugin: StructPlugin;
beforeAll(async () => {
  plugin = await testStructPlugin({ features: DefaultStructPluginSpec().features, replace: true });
});
afterAll(() => plugin.dispose());

describe('a target param', () => {
  it('reads as the target format in the sentence', () => {
    expect(plugin.commands.get('representation.set')?.fields?.target).toEqual({ format: 'target' });
  });

  it('a target param a command declares itself keeps its own field', () => {
    expect(plugin.commands.get('data.load-entry')?.fields?.target).toBeUndefined();
  });
});

describe('a command that needs a loaded structure (EC-6)', () => {
  it('nothing loaded: exactly the commands declaring the need are greyed "Nothing is loaded."', () => {
    const greyed: string[] = [];
    const declared: string[] = [];
    for (const c of plugin.commands.commands.value) {
      const needs = definitionOf(c)?.needs;
      // anything loaded (a selection of any kind's): "Nothing is loaded." as well
      if (needs?.includes(LoadedStructure) || needs?.includes(LoadedAnything)) declared.push(c.id);
      const d = plugin.commands.describe(c.id);
      if (d && !d.available && d.reason === 'Nothing is loaded.') greyed.push(c.id);
    }
    // clipping's commands need something loaded, a volume too (their own `when`, plugin › Tools › Clipping)
    expect(greyed.filter((id) => !id.startsWith('clipping.')).sort()).toEqual(declared.sort());
    for (const id of [
      'representation.set',
      'measurement.add-distance',
      'superposition.by-chains',
      'structure.set-assembly',
      'structure.set-model',
      'structure.remove',
      'structure.set-bonds',
      'trajectory.set-frame',
      'clipping.add',
      'camera.frame',
      'selection.all',
      'focus.set',
    ])
      expect(greyed).toContain(id);
    for (const id of ['hover.set', 'highlight.unmark', 'data.load-entry', 'camera.reset', 'history.undo'])
      expect(greyed).not.toContain(id);
  });

  it('a host is refused with its code; the need is not a composition need', async () => {
    expect(await plugin.commands.run('representation.set', { target: 'all', type: 'cartoon' })).toMatchObject({
      ok: false,
      code: 'blocked',
      message: 'Nothing is loaded.',
      detail: { code: 'struct.command.nothing-loaded' },
    });
  });
});

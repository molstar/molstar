/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

import { ParamDefinition as PD } from '@molstar/core/util/param-definition';
import { readFileSync } from 'node:fs';
import { resolve } from 'node:path';
import { afterEach, describe, expect, it } from 'vitest';
import { keywordSources } from '../../commands/menu-selection.js';
import type { StructPlugin, StructPluginInternals } from '../../plugin.js';
import type { StructExtension } from '../../spec.js';
import { testStructPlugin } from '../../testing.js';

// plugin › Extensions: what an eager extension declares is read as a feature's (`ctx.parts`), and a reader of a category
// nobody knows is refused, never "loaded" with nothing to show (plugin › Loading › Formats).

let plugin: StructPlugin | undefined;
afterEach(async () => {
  await plugin?.dispose();
  plugin = undefined;
});

const Cif = readFileSync(resolve(process.cwd(), 'data/examples/1crn.cif'), 'utf8');

const mine: StructExtension = {
  id: 'mine',
  title: 'Mine',
  settings: { depth: PD.Numeric(3) },
  presets: [{ id: 'mine-preset', label: 'Mine', description: '', group: 'Mine', choose: () => ({}) } as never],
  loadActions: [{ command: 'mine.fetch', title: 'Fetch mine' } as never],
  formats: [{ id: 'mine-format', label: 'Mine', extensions: ['mine'], category: 'other' } as never],
  commands: () => [{ id: 'mine.fetch', title: 'Fetch mine', run: () => undefined } as never],
};

describe('an eager extension declares as a feature does', () => {
  it('its settings, presets, load actions and formats are in the models', async () => {
    plugin = await testStructPlugin({ extensions: [mine] });
    const { models } = plugin;
    expect(models.settings.get('mine')).toEqual({ depth: 3 });
    expect(models.presets.get('mine-preset')?.label).toBe('Mine');
    expect(models.loadActions.value.at(-1)?.command).toBe('mine.fetch');
    expect(models.formats.value.some((f) => f.id === 'mine-format')).toBe(true);
  });

  it('its target keywords are in the menu, under its title', () => {
    const keyword = { name: 'hot', description: 'Hot', expression: undefined };
    const sources = keywordSources({
      parts: [{ ...mine, targets: { keywords: [keyword] } }],
      lazy: [],
      targets: { keywords: [] },
    } as never);
    expect(sources[0]).toMatchObject({ id: 'mine', title: 'Mine' });
  });
});

describe('a reader of an unknown category', () => {
  /** The engine's mmCIF reader under another name and category. */
  const reads = (category: string): StructExtension => ({
    ...mine,
    formats: [],
    engineHook({ engine, registrar }) {
      const { visuals: _, ...reader } = engine.dataFormats.get('mmcif')!;
      registrar.registryEntry({
        formats: [{ ...reader, name: 'stand', stringExtensions: ['stand'], category } as never],
      });
    },
  });

  it('is refused with the words it may have; a known one loads', async () => {
    plugin = await testStructPlugin({ extensions: [reads('Structure')] });
    const r = await plugin.api.data.loadData({ data: Cif, format: 'stand' });
    expect(r).toMatchObject({ ok: false, detail: { code: 'struct.data.unknown-category' } });
    expect(!r.ok && r.message).toContain('"Structure"');
    expect((plugin as StructPluginInternals).models.scene.roots.value).toHaveLength(0);
    await plugin.dispose();
    plugin = await testStructPlugin({ extensions: [reads('Trajectory')] });
    expect(await plugin.api.data.loadData({ data: Cif, format: 'stand' })).toMatchObject({ ok: true });
  });
});

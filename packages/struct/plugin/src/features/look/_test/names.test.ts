/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

import { afterEach, describe, expect, it } from 'vitest';
import type { StructPluginInternals } from '../../../plugin.js';
import { testStructPlugin } from '../../../testing.js';
import { ensureLookNames } from '../index.js';
import { EngineColorThemeNames, StructureSizeThemeNames } from '../choices.js';
import { LazyRepresentations, LazyThemes, LookRegistry } from '../lazy.js';
import { resolveNames } from '../names.js';

// The names a document uses, registered on demand (plugin › Themes › On demand): each on its own, a failed one left
// to the engine's default.

let q: StructPluginInternals | undefined;
afterEach(async () => {
  await q?.dispose();
  q = undefined;
});

describe('names on demand', () => {
  it('registers color, size and volume color themes by name; an unknown one is missing', async () => {
    q = (await testStructPlugin()) as StructPluginInternals;
    const { structure, volume } = q.host.engine.representation;
    const missing = await ensureLookNames(q.config, {
      colorThemes: ['secondary-structure', 'illustrative', 'no-such-theme'],
      sizeThemes: ['shape-group'],
      volumeColorThemes: ['volume-segment'],
    });
    expect(missing).toEqual(['no-such-theme']);
    expect(structure.themes.colorThemeRegistry.has('illustrative')).toBe(true);
    expect(structure.themes.colorThemeRegistry.has('secondary-structure')).toBe(true);
    expect(structure.themes.sizeThemeRegistry.has('shape-group')).toBe(true);
    expect(volume.themes.colorThemeRegistry.has('volume-segment')).toBe(true);
  });

  it('a name whose chunk fails is missing; the others still register', async () => {
    q = (await testStructPlugin()) as StructPluginInternals;
    const engine = q.host.engine;
    // the sequence theme's chunk fails to load
    class Failing extends LookRegistry {
      override async theme(name: string) {
        if (name === 'sequence-id') throw new Error('chunk failed');
        return super.theme(name);
      }
    }
    const registry = new Failing(engine);
    const missing = await resolveNames(registry, engine, { colorThemes: ['sequence-id', 'illustrative'] });
    expect(missing).toEqual(['sequence-id']);
    expect(engine.representation.structure.themes.colorThemeRegistry.has('illustrative')).toBe(true);
    registry.dispose();
  });

  it('the catalog lists each name by its provider’s own label and category, and each registers (plugin › Themes › Catalog)', async () => {
    q = (await testStructPlugin()) as StructPluginInternals;
    const s = q.host.engine.representation.structure;
    const missing = await ensureLookNames(q.config, {
      representations: Object.keys(LazyRepresentations),
      colorThemes: [...Object.keys(EngineColorThemeNames), ...Object.keys(LazyThemes)],
      sizeThemes: Object.keys(StructureSizeThemeNames),
    });
    expect(missing).toEqual([]);
    for (const [name, r] of Object.entries(LazyRepresentations)) expect(s.registry.get(name).label).toBe(r.label);
    for (const [name, t] of Object.entries({ ...EngineColorThemeNames, ...LazyThemes })) {
      const provider = s.themes.colorThemeRegistry.get(name);
      expect([name, provider.label, provider.category]).toEqual([name, t.label, t.category]);
    }
    for (const [name, t] of Object.entries(StructureSizeThemeNames))
      expect(s.themes.sizeThemeRegistry.get(name).label).toBe(t.label);
  });
});

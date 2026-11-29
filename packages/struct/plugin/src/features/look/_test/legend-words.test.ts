/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

import { afterAll, beforeAll, describe, expect, it } from 'vitest';
import { load1cbs, type SceneTestPlugin, sceneFeatures, sceneTestPlugin } from '../../../models/_test/scene-fixture.js';
import { Look } from '../index.js';
import { LookMenu } from '../menu.js';

// The legends' words (plugin › Themes › Legends): every categorical legend in words, never a raw name: a test per
// legend whose entries were raw keys, then a sweep over every theme of the engine on 1CBS.

let p: SceneTestPlugin;
beforeAll(async () => {
  p = await sceneTestPlugin({ features: [...sceneFeatures().filter((f) => f.id !== 'look'), Look, LookMenu] });
  await load1cbs(p.engine);
  await p.run('look.load-themes', {});
});
afterAll(() => p.dispose());

/** A theme's legend entries over the current structures, the theme loaded first. */
async function entries(name: string): Promise<string[]> {
  await p.models.themes.ensure(name);
  const info = p.models.themes.catalog.value.find((t) => t.name === name)!;
  const legend = info.legend({ structures: p.models.scene.current.value });
  return legend?.kind === 'categorical' ? legend.items.map((i) => i.label) : [];
}

describe('the legends’ words (plugin › Themes › Legends)', () => {
  it('secondary structure: its color map’s keys as the form names them, "3-10 helix"', async () => {
    const labels = await entries('secondary-structure');
    expect(labels.slice(0, 5)).toEqual(['Alpha helix', '3-10 helix', 'Pi helix', 'Beta turn', 'Beta strand']);
  });

  it('uniform: its one entry, the theme’s name in words', async () => {
    expect(await entries('uniform')).toEqual(['Uniform']);
  });

  it('entity id: each key as its entity', async () => {
    expect(await entries('entity-id')).toEqual(['Entity 1', 'Entity 2', 'Entity 3']);
  });

  it('illustrative: its entities, as entity id’s', async () => {
    expect(await entries('illustrative')).toEqual(['Entity 1', 'Entity 2', 'Entity 3']);
  });

  it('every categorical legend of the engine’s themes: no camelCase key, no entity key, no theme name as written', async () => {
    const names = p.models.themes.catalog.value.map((t) => t.name);
    expect(names.length).toBeGreaterThan(20);
    const raw: string[] = [];
    for (const name of names) {
      for (const label of await entries(name)) {
        if (/^[a-z]+(?:[A-Z][a-z0-9]*)+$/.test(label) || /^[^|,\s]+\|\d+$/.test(label) || label === name)
          raw.push(`${name}: ${label}`);
      }
    }
    expect(raw).toEqual([]);
  });
});

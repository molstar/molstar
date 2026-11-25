/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

import { Asset } from '@molstar/core/util/assets';
import { describe, expect, it } from 'vitest';
import { MinimalStructPluginSpec } from '../spec-minimal.js';
import { fixtureAssets, manualClock, testStructPlugin } from '../testing.js';

describe('@molstar/struct-plugin/testing (plugin › Testing)', () => {
  it('fixture assets read the repository’s fixtures by a URL’s last segment, and never fetch anything else', async () => {
    const { manager } = fixtureAssets('1cbs_updated.cif')();
    try {
      const read = await manager.resolve(Asset.Url('https://files.example/pdb/1cbs_updated.cif'), 'string').run();
      expect(read.data.startsWith('data_1CBS')).toBe(true);
      read.dispose();
      const named = await manager.resolve(Asset.Url('fixture:1cbs_updated.cif'), 'string').run();
      expect(named.data.length).toBe(read.data.length);
      named.dispose();
      await expect(manager.resolve(Asset.Url('https://files.example/pdb/4v6x.cif'), 'string').run()).rejects.toThrow(
        /Not a fixture/,
      );
    } finally {
      manager.dispose();
    }
  });

  it('a manual clock runs the frames asked for when stepped', () => {
    const clock = manualClock();
    const seen: number[] = [];
    clock.requestFrame((t) => seen.push(t));
    expect(seen).toEqual([]);
    clock.step(16);
    expect(seen).toHaveLength(1);
  });

  it('testStructPlugin is the minimal spec plus what a test names, with the core', async () => {
    const plugin = await testStructPlugin({ features: [{ id: 'mine', title: 'Mine' }] });
    expect(plugin.spec.features.map((f) => f.id)).toEqual([
      ...MinimalStructPluginSpec().features.map((f) => f.id),
      'mine',
    ]);
    expect(plugin.spec.features[0].id).toBe('core');
    plugin.dispose();
  });
});

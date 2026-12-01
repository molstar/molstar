/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

import type { StructPlugin } from '@molstar/struct-plugin';
import { DefaultStructPluginSpec } from '@molstar/struct-plugin/default';
import { testStructPlugin } from '@molstar/struct-plugin/testing';
import { afterEach, describe, expect, it } from 'vitest';
import { Kinemage } from '../struct-plugin.js';
import { Kin } from './kin-fixture.js';

// Kinemage's Struct* part (the package's `_spec`): the format listed lazy before the part loads, a `.kin` file opened
// through the files dispatcher loading it and read as v5 reads it (a controller per kinemage, its shapes).

let plugin: StructPlugin | undefined;
afterEach(async () => {
  await plugin?.dispose();
  plugin = undefined;
});

const state = (p: StructPlugin) => p.extensions.list.value.find((e) => e.id === 'kinemage')?.state;

describe('Kinemage (Struct*)', () => {
  it('lists the format lazy before the part loads: no engine code at the start', async () => {
    plugin = await testStructPlugin({ extensions: [Kinemage] });
    const f = plugin.models.formats.value.find((x) => x.id === 'KIN');
    expect(f).toMatchObject({
      label: 'Kinemage',
      extensions: ['kin'],
      binary: false,
      owner: 'kinemage',
      state: 'lazy',
    });
    expect(state(plugin)).toBe('stub');
  });

  it('a .kin file opened loads the part and reads as v5: the kinemage and its shapes', async () => {
    plugin = await testStructPlugin({
      features: DefaultStructPluginSpec().features,
      replace: true,
      extensions: [Kinemage],
    });
    const r = await plugin.api.data.loadFiles({ files: [{ name: 'test.kin', bytes: new TextEncoder().encode(Kin) }] });
    expect(r.ok, r.ok ? '' : r.message).toBe(true);
    await plugin.settle();
    expect(state(plugin)).toBe('loaded');
    expect(plugin.models.formats.value.find((x) => x.id === 'KIN')?.state).toBe('loaded');
    // a shape per list kind the kinemage has (its dots, vectors and balls), each a root of the scene with its eye
    expect(plugin.models.scene.roots.value.map((n) => [n.kind, n.label])).toEqual([
      ['shape', 'Dots'],
      ['shape', 'Lines'],
      ['shape', 'Spheres'],
    ]);
  });
});

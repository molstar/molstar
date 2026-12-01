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

  it('a garbage .kin reports an error, never an empty success', async () => {
    plugin = await testStructPlugin({
      features: DefaultStructPluginSpec().features,
      replace: true,
      extensions: [Kinemage],
    });
    const bytes = new TextEncoder().encode('this is not a kinemage\nnor is this');
    const r = await plugin.api.data.loadFiles({ files: [{ name: 'garbage.kin', bytes }] });
    await plugin.settle();
    expect(r.ok).toBe(false);
    expect(r.ok ? '' : r.message).toMatch(/kinemage/i);
    expect(plugin.models.scene.roots.value).toEqual([]);
  });

  it('a session holding a kinemage opens in a fresh plugin: its kinds load the part, its nodes made', async () => {
    const spec = () => ({ features: DefaultStructPluginSpec().features, replace: true, extensions: [Kinemage] });
    plugin = await testStructPlugin(spec());
    expect(
      (await plugin.api.data.loadFiles({ files: [{ name: 'test.kin', bytes: new TextEncoder().encode(Kin) }] })).ok,
    ).toBe(true);
    await plugin.settle();
    const saved = await plugin.commands.run('session.save' as never, { form: 'archive' } as never);
    expect(saved.ok, saved.ok ? '' : saved.message).toBe(true);
    const file = (saved as { value: { name: string; bytes: Uint8Array } }).value;
    await plugin.dispose();
    plugin = await testStructPlugin(spec());
    expect(state(plugin)).toBe('stub');
    const opened = await plugin.commands.run(
      'session.open' as never,
      { file: { name: file.name, bytes: file.bytes }, confirm: true } as never,
    );
    expect(opened.ok, opened.ok ? '' : opened.message).toBe(true);
    await plugin.settle();
    expect(state(plugin)).toBe('loaded');
    // the kinemage's own nodes made (its kinds load the part); the shapes' representations, the engine's
    // `shape-representation-3d`, are in no composition yet (Struct*'s TODO): kept as placeholders, the only issue
    const issues = (opened as { value: { issues: { message: string }[] } }).value.issues.map((i) => i.message);
    expect(issues).toEqual(['"shape-representation-3d" is not in this composition: kept as a placeholder']);
    expect(issues.some((m) => m.includes('sb-kinemage'))).toBe(false);
  });
});

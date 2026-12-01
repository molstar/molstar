/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

import { afterAll, beforeAll, beforeEach, describe, expect, it } from 'vitest';
import { clearScene, load1cbs, type SceneTestPlugin, sceneTestPlugin } from '../../../models/_test/scene-fixture.js';
import type { SceneNodeParams } from '../read-node.js';

// `scene.read-node` (plugin › Scene › Read a node): a node's params and their definition, a read; no picked state.

let p: SceneTestPlugin;
let one: Awaited<ReturnType<typeof load1cbs>>;
beforeAll(async () => {
  p = await sceneTestPlugin();
});
afterAll(() => p.dispose());
beforeEach(async () => {
  await clearScene(p.engine);
  await p.settle();
  one = await load1cbs(p.engine);
  await p.settle();
});

describe('scene.read-node', () => {
  it('a representation: its params and their definition; a read, no step, not recorded', async () => {
    const steps = p.models.history.steps.value.length;
    const r = await p.run<SceneNodeParams>('scene.read-node', { node: one.cartoon });
    expect(r.changed).toBe(false);
    expect((r.data?.params as { type: { name: string } }).type.name).toBe('cartoon');
    expect(Object.keys(r.data?.definition ?? {})).toEqual(expect.arrayContaining(['type', 'colorTheme', 'sizeTheme']));
    expect(p.models.history.steps.value.length).toBe(steps);
    expect(p.command('scene.read-node')).toMatchObject({ effect: 'read', safe: true, record: false });
    expect('inspected' in p.models).toBe(false);
  });

  it('a representation’s Type, Color theme and Size theme list the catalog: the unloaded by name and category, a pick loads one (plugin › Themes › Catalog)', async () => {
    type Mapped = { select: { options: [string, string, string?][] }; map(n: string): { params: object } };
    const r = await p.run<SceneNodeParams>('scene.read-node', { node: one.cartoon });
    const def = r.data!.definition as unknown as Record<string, Mapped>;
    const names = (k: string) => def[k].select.options.map(([v]) => v);
    // v5's types, each listed though none is loaded yet
    for (const t of ['putty', 'backbone', 'point', 'line', 'carbohydrate', 'ellipsoid', 'label', 'orientation'])
      expect(names('type')).toContain(t);
    expect(names('type')).toEqual(expect.arrayContaining(['plane', 'gaussian-volume', 'molecular-surface']));
    expect(def.colorTheme.select.options).toContainEqual(['polymer-id', 'Polymer Chain Id', 'Chain Property']);
    expect(def.colorTheme.select.options).toContainEqual(['residue-name', 'Residue Name', 'Residue Property']);
    expect(names('sizeTheme')).toContain('uncertainty');
    expect(r.data!.pending?.type).toContain('putty');
    expect(r.data!.pending?.colorTheme).toContain('hydrophobicity');
    expect(def.type.map('putty').params).toEqual({});

    // picked as the form sends it (the stub's empty case): registered first, its case's defaults
    await p.run('representation.update', {
      ref: one.cartoon,
      path: 'colorTheme',
      value: { name: 'hydrophobicity', params: {} },
    });
    await p.run('representation.update', { ref: one.cartoon, path: 'type', value: { name: 'putty', params: {} } });
    const after = await p.run<SceneNodeParams>('scene.read-node', { node: one.cartoon });
    const values = after.data!.params as Record<string, { name: string; params: Record<string, unknown> }>;
    expect(values.colorTheme.name).toBe('hydrophobicity');
    expect(Object.keys(values.colorTheme.params).length).toBeGreaterThan(0);
    expect(values.type.name).toBe('putty');
    expect(values.type.params).toHaveProperty('sizeFactor');
    expect(after.data!.pending?.type ?? []).not.toContain('putty');
    expect(after.data!.pending?.colorTheme ?? []).not.toContain('hydrophobicity');
  });

  it('reads what an edit wrote', async () => {
    await p.run('representation.update', { ref: one.cartoon, path: 'type.params.alpha', value: 0.5 });
    const r = await p.run<SceneNodeParams>('scene.read-node', { node: one.cartoon });
    expect((r.data?.params as { type: { params: { alpha: number } } }).type.params.alpha).toBe(0.5);
  });

  it('a ref that is no scene node is struct.scene.not-found', async () => {
    await expect(p.run('scene.read-node', { node: 'nope' })).rejects.toMatchObject({ code: 'struct.scene.not-found' });
  });
});

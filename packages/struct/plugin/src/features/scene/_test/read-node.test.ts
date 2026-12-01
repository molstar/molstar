/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

import { afterEach, beforeEach, describe, expect, it, vi } from 'vitest';
import type { Structure } from '@molstar/model/model/structure/structure/structure';
import { ensureLookNames } from '../../look/index.js';
import { RepresentationApplies, SizeThemeApplies, ThemeApplies } from '../../look/choices.js';
import { LazyRepresentations, LookRegistry } from '../../look/lazy.js';
import { load1cbs, type SceneTestPlugin, sceneTestPlugin } from '../../../models/_test/scene-fixture.js';
import type { SceneNodeParams } from '../read-node.js';

// `scene.read-node` (plugin › Scene › Read a node): a node's params and their definition, a read; no picked state.

// A plugin a test: the look's catalog loads types and themes into the plugin's registry for good (a pick, a check of
// every provider), and the tests read what is not loaded yet, in any order (`--sequence.shuffle`).
let p: SceneTestPlugin;
let one: Awaited<ReturnType<typeof load1cbs>>;
beforeEach(async () => {
  p = await sceneTestPlugin();
  one = await load1cbs(p.engine);
  await p.settle();
});
afterEach(() => p.dispose());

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
    // (Carbohydrate and Ellipsoid are absent: 1CBS has no sugar, no anisotropic B; see the next test)
    for (const t of ['putty', 'backbone', 'point', 'line', 'label', 'orientation']) expect(names('type')).toContain(t);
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

  it('an unloaded choice is offered only where it applies: its cheap check is its provider’s `isApplicable` (1CBS: no carbohydrate, one model)', async () => {
    type Mapped = { select: { options: [string, string, string?][] } };
    const r = await p.run<SceneNodeParams>('scene.read-node', { node: one.cartoon });
    const def = r.data!.definition as unknown as Record<string, Mapped>;
    const names = (k: string) => def[k].select.options.map(([v]) => v);
    expect(names('type')).not.toContain('carbohydrate');
    expect(names('colorTheme')).not.toContain('carbohydrate-symbol');
    expect(names('colorTheme')).not.toContain('trajectory-index');
    expect(names('type')).not.toContain('ellipsoid');
    expect(names('sizeTheme')).toContain('uncertainty');
    // each check against its provider on this structure, once loaded
    const structure = p.engine.state.data.cells.get(p.engine.state.data.cells.get(one.cartoon)!.transform.parent)!.obj!
      .data as Structure;
    await ensureLookNames(p.plugin.config, {
      representations: Object.keys(RepresentationApplies),
      colorThemes: Object.keys(ThemeApplies),
      sizeThemes: Object.keys(SizeThemeApplies),
    });
    const s = p.engine.representation.structure;
    for (const [name, check] of Object.entries(RepresentationApplies))
      expect([name, check(structure)]).toEqual([name, s.registry.get(name).isApplicable(structure)]);
    for (const [name, check] of Object.entries(ThemeApplies))
      expect([name, check(structure)]).toEqual([
        name,
        s.themes.colorThemeRegistry.get(name).isApplicable({ structure }),
      ]);
    for (const [name, check] of Object.entries(SizeThemeApplies))
      expect([name, check(structure)]).toEqual([
        name,
        s.themes.sizeThemeRegistry.get(name).isApplicable({ structure }),
      ]);
    expect(Object.keys(LazyRepresentations)).toEqual(expect.arrayContaining(Object.keys(RepresentationApplies)));
  });

  it('a pick that turns out not to apply is said plainly; one whose chunk fails says it could not load', async () => {
    // registered, but not among this structure's choices (no carbohydrate in 1CBS)
    await ensureLookNames(p.plugin.config, { colorThemes: ['carbohydrate-symbol'] });
    await expect(
      p.run('representation.update', { ref: one.cartoon, path: 'colorTheme.name', value: 'carbohydrate-symbol' }),
    ).rejects.toMatchObject({ message: expect.stringContaining("doesn't apply to this structure") });
    const fail = vi.spyOn(LookRegistry.prototype, 'ensure').mockRejectedValue(new Error('chunk'));
    try {
      await expect(
        p.run('representation.update', { ref: one.cartoon, path: 'type', value: { name: 'point', params: {} } }),
      ).rejects.toMatchObject({ message: expect.stringContaining('could not be loaded') });
    } finally {
      fail.mockRestore();
    }
  });

  it('the definition is the one now (a theme registered after the cell’s last update has its case); a whole pick keeps its params over the case’s defaults', async () => {
    type Mapped = { map(n: string): { params: object } };
    type Params = Record<string, { name: string; params: Record<string, unknown> }>;
    const params = () => p.engine.state.data.cells.get(one.cartoon)!.transform.params as Params;
    // names no other test here loads (the plugin is the file's)
    await ensureLookNames(p.plugin.config, { colorThemes: ['molecule-type'] });
    const r = await p.run<SceneNodeParams>('scene.read-node', { node: one.cartoon });
    expect(r.data!.pending?.colorTheme ?? []).not.toContain('molecule-type');
    expect(Object.keys((r.data!.definition.colorTheme as unknown as Mapped).map('molecule-type').params)).toContain(
      'saturation',
    );
    // loaded meanwhile, picked with no params: its defaults
    await p.run('representation.update', {
      ref: one.cartoon,
      path: 'colorTheme',
      value: { name: 'molecule-type', params: {} },
    });
    expect(params().colorTheme).toMatchObject({ name: 'molecule-type', params: { saturation: 0, lightness: 0 } });
    // an unloaded one picked with some params: kept, the rest its defaults
    await p.run('representation.update', {
      ref: one.cartoon,
      path: 'type',
      value: { name: 'point', params: { alpha: 0.5 } },
    });
    expect(params().type).toMatchObject({ name: 'point', params: { alpha: 0.5 } });
    expect(Object.keys(params().type.params).length).toBeGreaterThan(5);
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

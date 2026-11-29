/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

import { ParamDefinition as PD } from '@molstar/core/util/param-definition';
import { describe, expect, it } from 'vitest';
import type { StructCommand } from '../commands/types.js';
import { createStructPlugin } from '../plugin.js';
import { featureWithOptions, type LazyStructExtension, type StructFeature } from '../spec.js';
import { Core } from '../features/core/index.js';
import { DefaultStructPluginSpec } from '../spec-default.js';
import { MinimalStructPluginSpec } from '../spec-minimal.js';
import { fixtureAssets, testStructPlugin } from '../testing.js';

const feature = (id: string, extra: Partial<StructFeature> = {}): StructFeature => ({ id, title: id, ...extra });
const command = (id: string): StructCommand => ({
  id,
  title: id,
  category: 'Test',
  effect: 'view',
  run: async () => ({}),
});

describe('the plugin spec', () => {
  it('the default and the minimal spec are fresh values a host edits, the core first', () => {
    const a = DefaultStructPluginSpec();
    a.features.push(feature('mine'));
    expect(DefaultStructPluginSpec().features.map((f) => f.id)).not.toContain('mine');
    expect(MinimalStructPluginSpec().features[0]).toBe(Core);
  });

  it('every feature left out once still creates (its dependents with it)', async () => {
    const spec = DefaultStructPluginSpec();
    const extra = [feature('a'), feature('b', { depends: ['a'] }), feature('c')];
    const all = [...spec.features, ...extra] as StructFeature[];
    for (const left of all.filter((f) => f.id !== 'core')) {
      const out = new Set([left.id]);
      for (const f of all) if (f.depends?.some((d) => out.has(d))) out.add(f.id);
      const plugin = await createStructPlugin(
        { ...spec, features: all.filter((f) => !out.has(f.id)) },
        { assets: fixtureAssets() },
      );
      plugin.dispose();
    }
  });

  it('a spec without the core first fails creation (`struct.compose.core-missing`)', async () => {
    await expect(createStructPlugin({ features: [feature('a')] })).rejects.toMatchObject({
      code: 'struct.compose.core-missing',
    });
    await expect(testStructPlugin({ overrides: { core: null } })).rejects.toMatchObject({
      code: 'struct.compose.core-missing',
    });
  });

  it("an extension's command areas: its id and its stub's; two extensions declaring one fail (struct.compose.duplicate-area)", async () => {
    const lazy = (id: string, areas: string[]): LazyStructExtension => ({
      id,
      title: id,
      stub: { areas },
      load: async () => ({ id, title: id }),
    });
    await expect(
      testStructPlugin({ extensions: [lazy('x-ext', ['pae']), lazy('y-ext', ['pae'])] }),
    ).rejects.toMatchObject({
      code: 'struct.compose.duplicate-area',
      data: { area: 'pae', parts: ['x-ext', 'y-ext'] },
    });
    await expect(testStructPlugin({ extensions: [lazy('x-ext', ['y-ext']), feature('y-ext')] })).rejects.toMatchObject({
      code: 'struct.compose.duplicate-area',
    });
    const p = await testStructPlugin({ extensions: [lazy('x-ext', ['pae']), lazy('y-ext', ['other'])] });
    await p.dispose();
  });

  it('EC-12: a duplicate id fails naming it', async () => {
    await expect(testStructPlugin({ features: [feature('a')], extensions: [feature('a')] })).rejects.toMatchObject({
      code: 'struct.compose.duplicate-id',
      data: { id: 'a' },
    });
  });

  it('EC-12: a missing dependency fails naming the feature and what it needs', async () => {
    await expect(testStructPlugin({ features: [feature('b', { depends: ['a'] })] })).rejects.toMatchObject({
      code: 'struct.compose.missing-dependency',
      data: { id: 'b', needs: 'a' },
    });
  });

  it('EC-12: a dependency cycle fails naming both', async () => {
    const cycle = [feature('a', { depends: ['b'] }), feature('b', { depends: ['a'] })];
    await expect(testStructPlugin({ features: cycle })).rejects.toMatchObject({
      code: 'struct.compose.cycle',
      data: { ids: ['a', 'b', 'a'] },
    });
  });

  it('a dependency later in the list is moved before its dependent, with a warning', async () => {
    const order: string[] = [];
    const rec = (id: string, depends?: string[]) =>
      feature(id, { ...(depends ? { depends } : {}), init: () => void order.push(id) });
    const plugin = await testStructPlugin({ features: [rec('b', ['a']), rec('a')] });
    expect(order).toEqual(['a', 'b']);
    // the minimal composition's skipped bindings (EC-390) are said beside it
    expect(plugin.issues.value.filter((i) => i.code.startsWith('struct.compose.'))).toMatchObject([
      { code: 'struct.compose.dependency-order', severity: 'warning' },
    ]);
    plugin.dispose();
  });

  it('EC-12: a command id two features register fails naming both owners', async () => {
    const twice = [
      feature('a', { commands: () => [command('x.go')] }),
      feature('b', { commands: () => [command('x.go')] }),
    ];
    await expect(testStructPlugin({ features: twice })).rejects.toMatchObject({
      code: 'struct.compose.duplicate-command',
      data: { id: 'x.go', owners: ['a', 'b'] },
    });
  });

  it('a model name two features give fails naming it', async () => {
    const twice = [feature('a', { models: () => ({ thing: {} }) }), feature('b', { models: () => ({ thing: {} }) })];
    await expect(testStructPlugin({ features: twice })).rejects.toMatchObject({
      code: 'struct.compose.duplicate-model',
      data: { name: 'thing' },
    });
  });

  it('models join `plugin.models`, an extension’s under `models.ext[id]`', async () => {
    const plugin = await testStructPlugin({
      features: [feature('a', { models: () => ({ things: { n: 1 } }) })],
      extensions: [feature('anvil', { models: () => ({ membrane: { n: 2 } }) })],
    });
    expect((plugin.models as unknown as Record<string, unknown>).things).toEqual({ n: 1 });
    expect(plugin.models.ext.anvil).toEqual({ membrane: { n: 2 } });
    plugin.dispose();
  });

  it('F-COMPOSE-4: overrides by part id: `null` removes a feature or a command, an object patches it', async () => {
    const a = feature('a', { commands: () => [command('a.one'), command('a.two')] });
    const plugin = await testStructPlugin({
      features: [a, feature('gone', { commands: () => [command('gone.x')] })],
      overrides: { gone: null, 'a.command.a.one': null, 'a.command.a.two': { title: 'Two, renamed' } },
    });
    expect(plugin.commands.get('gone.x')).toBeUndefined();
    expect(plugin.commands.get('a.one')).toBeUndefined();
    expect(plugin.commands.get('a.two')?.title).toBe('Two, renamed');
    plugin.dispose();
  });

  it('EC-221: an override of an id nothing registers fails naming it; a lazy part’s command is checked against its stub', async () => {
    await expect(testStructPlugin({ overrides: { 'nobody.tab': null } })).rejects.toMatchObject({
      code: 'struct.compose.unknown-override',
      data: { id: 'nobody.tab' },
    });
    await expect(
      testStructPlugin({ features: [feature('a')], overrides: { 'a.command.a.missing': null } }),
    ).rejects.toMatchObject({ code: 'struct.compose.unknown-override', data: { id: 'a.command.a.missing' } });
    const stub: LazyStructExtension = {
      id: 'later',
      title: 'Later',
      stub: { commands: [{ id: 'later.go', title: 'Go', category: 'Later' }] },
      load: async () => feature('later'),
    };
    const plugin = await testStructPlugin({
      extensions: [stub],
      overrides: { 'later.command.later.go': { title: 'Go!' } },
    });
    plugin.dispose();
  });

  it('two overrides of one command under two parts fail naming both (`struct.compose.override-conflict`)', async () => {
    const a = feature('a', { commands: () => [command('x.go')] });
    await expect(
      testStructPlugin({ features: [a, feature('b')], overrides: { 'a.command.x.go': null, 'b.command.x.go': null } }),
    ).rejects.toMatchObject({ code: 'struct.compose.override-conflict', data: { id: 'x.go', parts: ['a', 'b'] } });
  });

  it('F-COMPOSE-2: `Feature.with(options)` checks its options against its params', () => {
    const Formats = featureWithOptions<{ formats?: string[]; level?: number }>(
      feature('data'),
      {
        formats: PD.MultiSelect(['mmcif'], PD.arrayToOptions(['mmcif', 'bcif', 'pdb'])),
        level: PD.Numeric(1, { min: 0, max: 3 }),
      },
      (f, o) => ({ ...f, title: `Data (${o.formats?.join(', ')})` }),
    );
    expect(Formats.with({ formats: ['mmcif', 'bcif'] }).title).toBe('Data (mmcif, bcif)');
    expect(() => Formats.with({ formats: ['xyz'] })).toThrow(
      expect.objectContaining({ code: 'struct.compose.invalid-options' }),
    );
    expect(() => Formats.with({ level: 9 })).toThrow(
      expect.objectContaining({ data: expect.objectContaining({ field: 'level' }) }),
    );
    expect(() => Formats.with({ other: 1 } as object)).toThrow(
      expect.objectContaining({ data: expect.objectContaining({ allowed: ['formats', 'level'] }) }),
    );
  });

  it('`config` is a patch over the defaults at any depth', async () => {
    const plugin = await testStructPlugin({ config: { history: { limit: 3 }, reporting: { log: { debug: true } } } });
    expect(plugin.config.history).toEqual({ limit: 3, maxCheckpointBytes: 200_000_000, applyBudgetMs: 500 });
    expect(plugin.config.reporting.log).toMatchObject({ debug: true, max: 1000 });
    expect(plugin.models.history.limits.checkpoints).toBe(3);
    plugin.dispose();
  });
});

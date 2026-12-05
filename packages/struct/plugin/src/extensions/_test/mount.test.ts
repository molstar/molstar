/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

import { afterEach, beforeAll, describe, expect, it } from 'vitest';
import type { StructPlugin, StructPluginInternals } from '../../plugin.js';
import { testStructPlugin } from '../../testing.js';
import { standIn, standLog, standStub } from './stand-in.js';

// plugin › Extensions › Mount (F-COMPOSE-6): an extension mounted on a running plugin, all or nothing, returning its
// removal; plugin › Loading › Formats (F-LOAD-10, EC-54): a file of a lazy owner's format loads that owner first.

let plugin: StructPlugin | undefined;
afterEach(async () => {
  await plugin?.dispose();
  plugin = undefined;
});
beforeAll(async () => {
  await import('../../models/run-task.js');
});

const ext = (p: StructPlugin) => (p.models as { ext: Record<string, object> }).ext;

describe('mounting at run time', () => {
  it('F-COMPOSE-6: a mounted extension brings its commands, models, behaviors, menu part and formats; its removal takes them', async () => {
    const log = standLog();
    plugin = await testStructPlugin();
    const remove = await plugin.extensions.mount(standIn(log, { reader: true }));
    expect(plugin.extensions.list.value).toEqual([
      { id: 'stand', title: 'Stand-in', lazy: false, mounted: true, state: 'loaded' },
    ]);
    expect(await plugin.commands.run('stand.set', { value: 2 })).toMatchObject({ ok: true, value: { value: 2 } });
    expect(ext(plugin)).toHaveProperty('stand');
    expect(plugin.models.behaviors.value.find((b) => b.id === 'stand.behavior.echo')).toMatchObject({ owner: 'stand' });
    expect((plugin as StructPluginInternals).menuHost.parts.map((p) => p.id)).toContain('stand');
    expect(plugin.models.formats.value.find((f) => f.id === 'stand')).toMatchObject({
      owner: 'stand',
      state: 'loaded',
    });
    await remove();
    await remove();
    expect(plugin.commands.get('stand.set')).toBeUndefined();
    expect(ext(plugin)).not.toHaveProperty('stand');
    expect(plugin.models.behaviors.value.find((b) => b.id === 'stand.behavior.echo')).toBeUndefined();
    expect((plugin as StructPluginInternals).menuHost.parts.map((p) => p.id)).not.toContain('stand');
    expect(plugin.models.formats.value.find((f) => f.id === 'stand')).toBeUndefined();
    expect(plugin.extensions.list.value).toEqual([]);
    expect(log.events).toEqual([
      'hook:engine:models',
      'models',
      'init',
      'register',
      '-init',
      '-register',
      '-hook',
      '-registrar',
    ]);
  });

  it('F-COMPOSE-6: a mounted stub composes as a stub, loads on first use, and its removal takes the stub too', async () => {
    const log = standLog();
    plugin = await testStructPlugin();
    const remove = await plugin.extensions.mount(standStub(async () => standIn(log, { reader: true }), 'stand', true));
    expect(plugin.extensions.list.value[0]).toMatchObject({ lazy: true, mounted: true, state: 'stub' });
    expect(plugin.models.formats.value.find((f) => f.id === 'stand')).toMatchObject({ state: 'lazy' });
    expect(await plugin.commands.run('stand.info')).toMatchObject({ ok: true, value: { value: 0 } });
    expect(plugin.models.formats.value.find((f) => f.id === 'stand')).toMatchObject({ state: 'loaded' });
    await remove();
    expect(plugin.commands.get('stand.info')).toBeUndefined();
    expect(plugin.models.formats.value.find((f) => f.id === 'stand')).toBeUndefined();
    expect(log.events.at(-1)).toBe('-registrar');
  });

  it('a mount of a composed id, of one with a dependency absent, or after disposal fails naming it', async () => {
    const log = standLog();
    plugin = await testStructPlugin({ extensions: [standIn(log)] });
    await expect(plugin.extensions.mount(standIn(log))).rejects.toMatchObject({
      code: 'struct.compose.duplicate-id',
      data: { id: 'stand' },
    });
    await expect(
      plugin.extensions.mount({ ...standIn(log, { id: 'other' }), depends: ['nobody'] }),
    ).rejects.toMatchObject({
      code: 'struct.compose.missing-dependency',
      data: { id: 'other', needs: 'nobody' },
    });
    const p = plugin;
    await p.dispose();
    plugin = undefined;
    await expect(p.extensions.mount(standIn(log, { id: 'late' }))).rejects.toMatchObject({
      code: 'struct.plugin.disposed',
    });
  });

  it('a mounted extension’s format id another part reads fails the mount (`struct.extension.duplicate-format`)', async () => {
    plugin = await testStructPlugin();
    const remove = await plugin.extensions.mount(standIn(standLog(), { reader: true }));
    const twin = { ...standIn(standLog(), { id: 'twin', reader: true }), engine: undefined };
    await expect(plugin.extensions.mount(twin)).rejects.toMatchObject({ code: 'struct.extension.duplicate-format' });
    expect(plugin.commands.get('twin.set')).toBeUndefined();
    await remove();
  });
});

describe('lazy owners of formats', () => {
  it('F-LOAD-10, EC-54: a file of a lazy owner’s format loads the owner first, then the file', async () => {
    const log = standLog();
    plugin = await testStructPlugin({
      extensions: [standStub(async () => standIn(log, { reader: true }), 'stand', true)],
    });
    expect(plugin.models.formats.value.find((f) => f.id === 'stand')).toMatchObject({ state: 'lazy' });
    // told by its extension: the stub's format
    const bytes = new TextEncoder().encode('a stand-in file');
    const r = await plugin.commands.run('data.load-files', { files: [{ name: 'x.stand', bytes }] });
    expect(r.ok).toBe(true);
    expect(log.parsed).toEqual(['a stand-in file']);
    expect(plugin.extensions.list.value[0].state).toBe('loaded');
    expect(plugin.models.formats.value.find((f) => f.id === 'stand')).toMatchObject({ state: 'loaded' });
  });

  it('EC-54, EC-220: an owner that cannot load fails the file naming both, nothing made, a later file retries', async () => {
    const log = standLog();
    let fail = true;
    plugin = await testStructPlugin({
      extensions: [
        standStub(
          async () => {
            if (fail) throw new Error('offline');
            return standIn(log, { reader: true });
          },
          'stand',
          true,
        ),
      ],
    });
    const r = await plugin.commands.run('data.load-data', { data: 'x', format: 'stand' });
    expect(r).toMatchObject({ ok: false, detail: { code: 'struct.data.lazy-format', data: { owner: 'stand' } } });
    if (!r.ok)
      expect(r.message).toBe('Stand-in is read by "stand", which could not load: "stand" could not load: offline');
    expect(plugin.models.history.steps.value).toHaveLength(0);
    fail = false;
    expect(await plugin.commands.run('data.load-data', { data: 'y', format: 'stand' })).toMatchObject({ ok: true });
    expect(log.parsed).toEqual(['y']);
  });

  it('a lazy mount is all or nothing: a format id taken fails it, its stub commands not left behind', async () => {
    plugin = await testStructPlugin();
    const remove = await plugin.extensions.mount(standIn(standLog(), { reader: true }));
    await expect(
      plugin.extensions.mount(standStub(async () => standIn(standLog(), { id: 'twin' }), 'twin', true)),
    ).rejects.toMatchObject({ code: 'struct.extension.duplicate-format' });
    expect(plugin.commands.get('twin.set')).toBeUndefined();
    expect(plugin.extensions.list.value.map((e) => e.id)).toEqual(['stand']);
    await remove();
  });
});

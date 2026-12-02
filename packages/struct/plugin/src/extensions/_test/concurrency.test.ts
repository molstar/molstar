/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

import { PluginConfig } from '@molstar/plugin/config';
import { afterEach, beforeAll, describe, expect, it, vi } from 'vitest';
import type { StructPlugin, StructPluginInternals } from '../../plugin.js';
import type { StructExtension } from '../../spec.js';
import { testStructPlugin } from '../../testing.js';
import { standIn, standLog, standStub } from './stand-in.js';

// plugin › Extensions › Concurrency: one host per plugin, an id reserved while it activates, nothing after disposal;
// an `init` that fails takes its behaviors; mounts that need each other go in order; engine config by a stack.

let plugin: StructPlugin | undefined;
afterEach(async () => {
  await plugin?.dispose();
  plugin = undefined;
});
beforeAll(async () => {
  await import('../../models/run-task.js');
});

const engineOf = (p: StructPlugin) => (p as StructPluginInternals).host.engine;

describe('the host under concurrency', () => {
  it('two mounts at once on a plugin composed without extensions make one host: both listed, both removed at disposal', async () => {
    const a = standLog();
    const b = standLog();
    plugin = await testStructPlugin();
    await Promise.all([
      plugin.extensions.mount(standIn(a, { id: 'a' })),
      plugin.extensions.mount(standIn(b, { id: 'b' })),
    ]);
    expect(plugin.extensions.list.value.map((e) => e.id).sort()).toEqual(['a', 'b']);
    await plugin.dispose();
    plugin = undefined;
    expect(a.events).toContain('-init');
    expect(b.events).toContain('-init');
  });

  it('a mount after disposal is refused before any host is made', async () => {
    const log = standLog();
    const p = await testStructPlugin();
    await p.dispose();
    await expect(p.extensions.mount(standIn(log))).rejects.toMatchObject({ code: 'struct.plugin.disposed' });
    expect(log.events).toEqual([]);
    expect(p.extensions.list.value).toEqual([]);
  });

  it('a second mount of an id while the first activates is refused; the first lands', async () => {
    const log = standLog();
    plugin = await testStructPlugin();
    const first = plugin.extensions.mount(standIn(log));
    const second = plugin.extensions.mount(standIn(standLog()));
    await expect(second).rejects.toMatchObject({ code: 'struct.compose.duplicate-id' });
    const remove = await first;
    expect(plugin.extensions.list.value.map((e) => e.id)).toEqual(['stand']);
    await remove();
  });

  it('an `init` that registers a behavior and then throws leaves nothing registered', async () => {
    const log = standLog();
    plugin = await testStructPlugin();
    const base = standIn(log);
    const ext: StructExtension = {
      ...base,
      behaviors: [],
      async init(ctx) {
        await ctx.behaviors.register({ ...base.behaviors![0], id: 'stand.behavior.late' });
        throw new Error('after registering');
      },
    };
    await expect(plugin.extensions.mount(ext)).rejects.toMatchObject({ code: 'struct.extension.failed' });
    expect(plugin.models.behaviors.value.map((b) => b.id)).not.toContain('stand.behavior.late');
    expect(log.events).toContain('-register');
  });

  it('a mounted extension another one needs is removed after it: before, its removal is refused', async () => {
    plugin = await testStructPlugin();
    const removeBase = await plugin.extensions.mount(standIn(standLog(), { id: 'base' }));
    const removeTop = await plugin.extensions.mount({ ...standIn(standLog(), { id: 'top' }), depends: ['base'] });
    await expect(removeBase()).rejects.toMatchObject({
      code: 'struct.extension.in-use',
      data: { id: 'base', by: 'top' },
    });
    await removeTop();
    await removeBase();
    expect(plugin.extensions.list.value).toEqual([]);
  });

  it('engine config through registrars is a stack: A’s removal keeps B’s value, B’s puts back the default', async () => {
    plugin = await testStructPlugin();
    const engine = engineOf(plugin);
    const item = PluginConfig.General.PixelScale;
    const setting = (id: string, value: number): StructExtension => ({
      id,
      title: id,
      engineHook: ({ registrar }) => registrar.config(item, value),
    });
    const removeA = await plugin.extensions.mount(setting('a', 2));
    const removeB = await plugin.extensions.mount(setting('b', 3));
    expect(engine.config.get(item)).toBe(3);
    await removeA();
    expect(engine.config.get(item)).toBe(3);
    await removeB();
    expect(engine.config.get(item)).toBe(1);
  });

  it('an unmount while its load is in flight ends the load `struct.extension.unmounted`, nothing kept', async () => {
    const log = standLog();
    let release: ((e: StructExtension) => void) | undefined;
    plugin = await testStructPlugin();
    const remove = await plugin.extensions.mount(
      standStub(
        () =>
          new Promise<StructExtension>((r) => {
            release = r;
          }),
        'stand',
      ),
    );
    const loading = plugin.extensions.load('stand');
    await vi.waitFor(
      () => {
        if (!release) throw new Error('not yet');
      },
      { timeout: 10_000, interval: 0 },
    );
    await remove();
    release!(standIn(log));
    expect(await loading).toMatchObject({ ok: false, code: 'struct.extension.unmounted' });
    expect(log.events).toEqual([]);
  });

  it('a load of an id nothing composed or mounted names it (`struct.extension.unknown`)', async () => {
    plugin = await testStructPlugin();
    expect(await plugin.extensions.load('nobody')).toEqual({
      ok: false,
      code: 'struct.extension.unknown',
      message: 'No extension "nobody"',
    });
  });
});

/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

import { afterEach, describe, expect, it } from 'vitest';
import type { StructPlugin, StructPluginInternals } from '../../plugin.js';
import type { StructExtensionContext } from '../../spec.js';
import { testStructPlugin } from '../../testing.js';
import { StandConfigItem, standIn, standLog, standStub } from './stand-in.js';

// plugin › Extensions › Lazy, All or nothing (EC-220): an activation that fails undoes, in reverse, everything it
// registered (the engine's entries and config, the hook, models, commands, menu part, behaviors, formats, session).

let plugin: StructPlugin | undefined;
afterEach(async () => {
  await plugin?.dispose();
  plugin = undefined;
});

const internals = (p: StructPlugin) => p as StructPluginInternals;

describe('an activation is all or nothing', () => {
  it('EC-220: a lazy part whose init throws leaves nothing: engine, models, commands, menu, behaviors, formats', async () => {
    const log = standLog();
    let broken = true;
    plugin = await testStructPlugin({
      extensions: [standStub(async () => standIn(log, { failInit: broken, reader: true }), 'stand', true)],
    });
    const engine = internals(plugin).host.engine;
    const r = await plugin.extensions.load('stand');
    expect(r).toMatchObject({ ok: false, code: 'struct.extension.failed' });
    if (!r.ok) expect(r.message).toBe('"stand" could not load: init failed on purpose');
    // reverse order: its init threw (no disposal of its own), then its hook and registrar
    expect(log.events).toEqual(['hook:engine:models', 'models', 'init', '-hook', '-registrar']);
    expect(engine.config.get(StandConfigItem)).toBe(false);
    expect(engine.dataFormats.has('stand')).toBe(false);
    expect((plugin.models as { ext: object }).ext).not.toHaveProperty('stand');
    expect(plugin.models.behaviors.value.map((b) => b.id)).not.toContain('stand.behavior.echo');
    expect(internals(plugin).menuHost.parts.map((p) => p.id)).not.toContain('stand');
    expect(plugin.models.formats.value.find((f) => f.id === 'stand')).toMatchObject({ owner: 'stand', state: 'lazy' });
    // the stub's command still loads: the retry
    broken = false;
    expect(await plugin.commands.run('stand.set', { value: 9 })).toMatchObject({ ok: true, value: { value: 9 } });
    expect(engine.config.get(StandConfigItem)).toBe(true);
    expect(engine.dataFormats.has('stand')).toBe(true);
    expect(plugin.models.formats.value.find((f) => f.id === 'stand')).toMatchObject({ state: 'loaded' });
    expect(internals(plugin).menuHost.parts.map((p) => p.id)).toContain('stand');
  });

  it('EC-220: a mount that fails rejects and leaves nothing (its commands not registered, not listed)', async () => {
    const log = standLog();
    plugin = await testStructPlugin();
    const engine = internals(plugin).host.engine;
    await expect(plugin.extensions.mount(standIn(log, { failInit: true, reader: true }))).rejects.toMatchObject({
      code: 'struct.extension.failed',
      data: { id: 'stand' },
    });
    expect(plugin.commands.get('stand.set')).toBeUndefined();
    expect(plugin.extensions.list.value).toEqual([]);
    expect(engine.config.get(StandConfigItem)).toBe(false);
    expect(engine.dataFormats.has('stand')).toBe(false);
    expect(plugin.models.formats.value.find((f) => f.id === 'stand')).toBeUndefined();
    // the same mount, fixed, goes through
    const remove = await plugin.extensions.mount(standIn(log, { reader: true }));
    expect(plugin.commands.get('stand.set')).toBeDefined();
    await remove();
  });

  it('a read seam is a built-in’s only: an extension with one fails its activation (`struct.compose.policy-not-built-in`)', async () => {
    const log = standLog();
    plugin = await testStructPlugin();
    await expect(plugin.extensions.mount({ ...standIn(log), assets: () => (m) => m } as never)).rejects.toMatchObject({
      code: 'struct.compose.policy-not-built-in',
    });
    expect(log.events).toEqual([]);
  });

  it('parts applied only at creation are said once and left out (`struct.extension.not-applied`)', async () => {
    const log = standLog();
    plugin = await testStructPlugin();
    const remove = await plugin.extensions.mount({ ...standIn(log), labels: [], targets: { keywords: [] } });
    const said = plugin.issues.value.at(-1);
    expect(said).toMatchObject({ code: 'struct.extension.not-applied', source: 'stand' });
    expect(said!.message).toMatch(/labels, targets/);
    await remove();
  });
});

describe("an extension's context (plugin › Composition)", () => {
  it('its commands are the manager’s run, group and registered by id, not the manager', async () => {
    let seen: StructExtensionContext | undefined;
    const p = await testStructPlugin({
      extensions: [
        {
          id: 'narrow',
          title: 'Narrow',
          version: '1',
          init: (ctx) => {
            seen = ctx;
            return undefined;
          },
        },
      ],
    });
    plugin = p;
    expect(Object.keys(seen!.commands).sort()).toEqual(['group', 'registered', 'run']);
    expect(seen!.commands).not.toBe(p.commands as unknown);
    expect(seen!.commands.registered('history.undo')).toBeDefined();
    const r = await seen!.commands.group('Nothing', async () => 42);
    expect(r.ok && r.value).toBe(42);
  });
});

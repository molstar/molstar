/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

import { Asset } from '@molstar/core/util/assets';
import { fetchData } from '@molstar/core/util/data-source';
import { afterAll, beforeAll, describe, expect, it } from 'vitest';
import { MemoryStorageArea, memoryStorage } from '../../persistence/storage.js';
import { createStructPlugin, type StructPluginInternals } from '../../plugin.js';
import { MinimalStructPluginSpec } from '../../spec-minimal.js';
import { testStructPlugin } from '../../testing.js';

// The security and settings features on the real plugin (the minimal composition): the read seam over the engine's
// manager, the link guard, the prompt and the settings models, the commands through the runner, the stores over
// `options.storage` and `options.persistKey`.

let plugin: StructPluginInternals;
beforeAll(async () => {
  plugin = (await testStructPlugin()) as StructPluginInternals;
});
afterAll(() => plugin.dispose());

describe('F-SEC-1: the read seam on the engine', () => {
  it("the engine's manager judges every read: no scope is file, a private address refused and reported", async () => {
    const manager = plugin.host.engine.managers.asset;
    await expect(manager.resolve(Asset.Url('https://127.0.0.1/x.cif'), 'string').run()).rejects.toMatchObject({
      code: 'struct.security.location-refused',
    });
    expect(plugin.issues.value.at(-1)).toMatchObject({ code: 'struct.security.location-refused', severity: 'warning' });
    // the refusal names the option that would allow it, at the defaults in force (`config.security.test`)
    expect(plugin.issues.value.at(-1)?.message).toBe(
      "https://127.0.0.1/x.cif: 127.0.0.1 is on the private network (allowed by listing 127.0.0.1 in config.security.test.file.hosts, or config.security.test.file.privateNetwork: 'allow')",
    );
  });
});

describe("the engine's own fetch", () => {
  it('goes through the read seam in every composition (no volume here), per plugin, put back on dispose', async () => {
    const engine = plugin.host.engine;
    // judged: a private address refused before anything is fetched
    await expect(engine.fetch({ url: 'https://127.0.0.1/header', type: 'json' }).run()).rejects.toMatchObject({
      code: 'struct.security.location-refused',
    });
    // a second plugin routes its own engine; its dispose puts its engine's back, the first stays routed
    const other = (await testStructPlugin()) as StructPluginInternals;
    expect(other.host.engine.fetch).not.toBe(fetchData);
    expect(other.host.engine.fetch).not.toBe(engine.fetch);
    await other.dispose();
    expect(other.host.engine.fetch).toBe(fetchData);
    await expect(engine.fetch({ url: 'https://127.0.0.1/header', type: 'json' }).run()).rejects.toMatchObject({
      code: 'struct.security.location-refused',
    });
  });
});

describe('the features in the minimal composition', () => {
  it('give plugin.models.hostsPrompt and plugin.models.settings', () => {
    expect(plugin.models.hostsPrompt.pending.value).toBeUndefined();
    // the canvas feature's settings are the device's area
    expect(plugin.models.settings.ids).toEqual(['device', 'layout', 'behaviors']);
  });

  it('F-SEC-4, EC-284: a link runs no unsafe command: refused with its code, nothing changed', async () => {
    const r = await plugin.commands.run(
      'settings.set',
      { area: 'layout', values: { panel: 'u' } },
      {
        origin: 'link',
      },
    );
    expect(r).toMatchObject({ ok: false, detail: { code: 'struct.security.link-refused' } });
    expect(plugin.models.settings.get('layout')).toEqual({});
  });

  it('F-SET-2, EC-246: settings.set through the runner: invalid, with the specific code', async () => {
    const r = await plugin.commands.run('settings.set', { area: 'nope', values: {} });
    expect(r).toMatchObject({ ok: false, code: 'invalid' });
    const s = await plugin.commands.run('settings.set', { area: 'layout', values: { panel: () => 3 } });
    expect(s).toMatchObject({ ok: false, code: 'invalid', detail: { code: 'struct.settings.invalid' } });
  });
});

describe('F-STORE-1: options.storage and options.persistKey', () => {
  it('what one plugin kept the next reads; the key is one plugin at a time', async () => {
    const area = new MemoryStorageArea();
    const options = { storage: memoryStorage({ area }), persistKey: 'feature-test' };
    const a = await createStructPlugin(MinimalStructPluginSpec(), options);
    await expect(createStructPlugin(MinimalStructPluginSpec(), options)).rejects.toMatchObject({
      code: 'struct.compose.feature-failed',
    });
    expect((await a.commands.run('settings.set', { area: 'layout', values: { panel: 'u' } })).ok).toBe(true);
    await a.dispose();
    expect([...area.values.keys()]).toEqual(['feature-test/layout/v1']);
    const b = await createStructPlugin(MinimalStructPluginSpec(), {
      storage: memoryStorage({ area }),
      persistKey: 'feature-test',
    });
    expect(b.models.settings.get('layout')).toEqual({ panel: 'u' });
    await b.dispose();
  });
});

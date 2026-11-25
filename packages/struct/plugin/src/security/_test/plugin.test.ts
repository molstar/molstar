/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

import { Asset } from '@molstar/core/util/assets';
import { afterAll, beforeAll, describe, expect, it } from 'vitest';
import { linkGuard } from '../../features/security/index.js';
import { MemoryStorageArea, memoryStorage } from '../../persistence/storage.js';
import { createStructPlugin, type StructPluginInternals } from '../../plugin.js';
import { MinimalStructPluginSpec } from '../../spec.js';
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
    expect(plugin.issues.value.at(-1)?.message).toBe('https://127.0.0.1/x.cif: 127.0.0.1 is on the private network');
  });
});

describe('the features in the minimal composition', () => {
  it('give plugin.models.hostsPrompt and plugin.models.settings', () => {
    expect(plugin.models.hostsPrompt.pending.value).toBeUndefined();
    expect(plugin.models.settings.ids).toEqual(['keys', 'layout']);
  });

  it('F-SEC-4, EC-284: a link runs no unsafe command: refused with its code, nothing changed', async () => {
    const r = await plugin.commands.run(
      'settings.set',
      { area: 'keys', values: { 'history.undo': 'u' } },
      {
        origin: 'link',
      },
    );
    expect(r).toMatchObject({ ok: false, detail: { code: 'struct.security.link-refused' } });
    expect(plugin.models.settings.get('keys')).toEqual({});
  });

  it('F-SEC-4: a run nested in a link run keeps link, whatever origin it gives', () => {
    const guard = linkGuard(
      () => 'safe',
      () => ({ origin: 'link' }),
    );
    expect(
      guard({ id: 'data.load', title: '', category: '', effect: 'commit', run: async () => ({}) }, { origin: 'host' }),
    ).toMatchObject({ code: 'struct.security.link-refused' });
  });

  it('F-SET-2, EC-246: settings.set through the runner: invalid, with the specific code', async () => {
    const r = await plugin.commands.run('settings.set', { area: 'nope', values: {} });
    expect(r).toMatchObject({ ok: false, code: 'invalid' });
    const s = await plugin.commands.run('settings.set', { area: 'keys', values: { 'history.undo': 3 } });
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
    expect((await a.commands.run('settings.set', { area: 'keys', values: { 'history.undo': 'u' } })).ok).toBe(true);
    await a.dispose();
    expect([...area.values.keys()]).toEqual(['feature-test/keymap/v1']);
    const b = await createStructPlugin(MinimalStructPluginSpec(), {
      storage: memoryStorage({ area }),
      persistKey: 'feature-test',
    });
    expect(b.models.settings.get('keys')).toEqual({ 'history.undo': 'u' });
    await b.dispose();
  });
});

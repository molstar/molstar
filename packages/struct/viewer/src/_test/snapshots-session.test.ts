/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

import type { StructPlugin, StructResult } from '@molstar/struct-plugin';
import { afterAll, beforeAll, describe, expect, it } from 'vitest';
import { shareLink, SnapshotsPanelModel } from '../views/snapshots/snapshots-model.js';
import { defaultPlugin, load1cbs } from './fixture.js';

// The Snapshots tab's session actions in Node (viewer › Snapshots, Session): Save (the archive, v5's Session; the tree,
// v5's State) and Open carry the story; Share uploads the state (`session.upload`, v5's remote states) and makes the
// page's link with `?snapshot-url=`, copied; greyed with why without a state server.

let plugin: StructPlugin;
beforeAll(async () => {
  plugin = await defaultPlugin();
  await load1cbs(plugin);
});
afterAll(async () => {
  await plugin?.dispose();
});

type File = { readonly name: string; readonly bytes: Uint8Array };
const person = (id: string, args: object = {}) =>
  (plugin.commands as unknown as { run(id: string, a: object, o: object): Promise<StructResult> }).run(id, args, {
    origin: 'person',
  });

describe('Save, Open, share (viewer › Snapshots)', () => {
  it('Save writes the session with its story (archive or tree); Open brings the story back', async () => {
    const saved: File[] = [];
    const m = new SnapshotsPanelModel({ plugin, run: person, save: (f) => void saved.push(f) });
    await plugin.commands.run('snapshot.add', { title: 'Overview', description: 'See [the site](#site).' });
    await plugin.commands.run('snapshot.add', { title: 'Site' });
    expect((await m.save('archive')).ok).toBe(true);
    expect((await m.save('tree')).ok).toBe(true);
    expect(saved.map((f) => f.name.split('.').pop())).toEqual(['molsx', 'molsj']);
    expect(m.busy.value).toBeUndefined();
    await plugin.commands.run('snapshot.clear', { confirm: true });
    expect(plugin.models.snapshots.steps.value).toEqual([]);
    const r = await m.open(saved[0]);
    expect(r.ok ? 'ok' : r.message).toBe('ok');
    await plugin.settle();
    expect(plugin.models.snapshots.steps.value.map((s) => [s.key, s.title, s.description])).toEqual([
      ['overview', 'Overview', 'See [the site](#site).'],
      ['site', 'Site', ''],
    ]);
    expect(m.accept).toBe('.molx,.molj,.molsx,.molsj');
    m.dispose();
  });

  it("Share is greyed with why without a state server (the plugin's `when`)", () => {
    const m = new SnapshotsPanelModel({ plugin, run: person });
    expect(m.shareReason()).toBe('No state server is set (config.session.stateServer)');
    m.dispose();
  });

  it("Share uploads the state, then the page's link with ?snapshot-url=, copied", async () => {
    const copied: string[] = [];
    const runs: { id: string; args: object }[] = [];
    const m = new SnapshotsPanelModel({
      plugin,
      // the state server's answer stood in for (no network in tests)
      run: async (id, args = {}) => {
        runs.push({ id, args });
        return id === 'session.upload'
          ? ({ ok: true, value: { url: 'https://state.test/get/abc', id: 'abc' } } as StructResult)
          : person(id, args);
      },
      copyText: async (t) => void copied.push(t),
      page: () => 'https://molstar.test/viewer/?pdb=1cbs#x',
    });
    await m.shareLink({ name: 'My story' });
    expect(runs).toEqual([{ id: 'session.upload', args: { name: 'My story' } }]);
    const link = 'https://molstar.test/viewer/?snapshot-url=https%3A%2F%2Fstate.test%2Fget%2Fabc';
    expect(m.share.value).toBe(link);
    expect(copied).toEqual([link]);
    m.closeShare();
    expect(m.share.value).toBeUndefined();
    expect(shareLink('https://a.test/', 'https://s.test/get/1?x=1')).toBe(
      'https://a.test/?snapshot-url=https%3A%2F%2Fs.test%2Fget%2F1%3Fx%3D1',
    );
    m.dispose();
  });
});

/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

import type { StructPlugin, StructResult } from '@molstar/struct-plugin';
import { afterAll, beforeAll, describe, expect, it } from 'vitest';
import { SnapshotsPanelModel } from '../views/snapshots/snapshots-model.js';
import { defaultPlugin, load1cbs } from './fixture.js';

// The Snapshots tab's session actions in Node (viewer › Snapshots, Session): Save (the archive, v5's Session; the tree,
// v5's State) and Open carry the story. No Share: the viewer has no state server.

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

describe('Save, Open (viewer › Snapshots)', () => {
  it('Save writes the session with its story (archive or tree); Open brings the story back', async () => {
    const saved: File[] = [];
    const m = new SnapshotsPanelModel({ plugin, run: person, save: (f) => void saved.push(f) });
    await plugin.commands.run('snapshot.add', { title: 'Overview', description: 'See [the site](#site).' });
    await plugin.commands.run('snapshot.add', { title: 'Site' });
    expect((await m.save('archive')).ok).toBe(true);
    expect((await m.save('tree')).ok).toBe(true);
    expect(saved.map((f) => f.name.split('.').pop())).toEqual(['molsx', 'molsj']);
    expect(m.busy.value).toBe(false);
    await plugin.commands.run('snapshot.clear', { confirm: true });
    expect(plugin.models.snapshots.steps.value).toEqual([]);
    const r = await m.open(async () => saved[0]);
    expect(r?.ok ? 'ok' : r?.message).toBe('ok');
    await plugin.settle();
    expect(plugin.models.snapshots.steps.value.map((s) => [s.key, s.title, s.description])).toEqual([
      ['overview', 'Overview', 'See [the site](#site).'],
      ['site', 'Site', ''],
    ]);
    expect(m.accept).toBe('.molx,.molj,.molsx,.molsj');
    m.dispose();
  });

  it('one at a time: a second save or open while one runs is refused, whatever asks for it', async () => {
    const saved: File[] = [];
    const m = new SnapshotsPanelModel({ plugin, run: person, save: (f) => void saved.push(f) });
    let read = 0;
    const first = m.save('archive');
    expect(m.busy.value).toBe(true);
    const others = await Promise.all([
      m.save('tree'),
      m.open(async () => {
        read++;
        return undefined;
      }),
    ]);
    expect(others.map((r) => r?.ok)).toEqual([false, false]);
    expect(read).toBe(0);
    expect((await first).ok).toBe(true);
    expect(saved.map((f) => f.name.split('.').pop())).toEqual(['molsx']);
    expect(m.busy.value).toBe(false);
    // and then the next
    expect((await m.save('tree')).ok).toBe(true);
    m.dispose();
  });
});

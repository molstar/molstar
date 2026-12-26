/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

import { describe, expect, it, vi } from 'vitest';
import { StateTransformer } from '@molstar/core/state';
import { Asset } from '@molstar/core/util/assets';
import { Unzip } from '@molstar/core/util/zip/zip';
import { PluginContext } from '@molstar/engine/context';
import { DefaultPluginSpec } from '@molstar/engine/default-spec';
import { Download } from '@molstar/engine/state/transforms/data/fetch';
import type { PluginState } from '@molstar/engine/state';
import { PluginStateSnapshotManager } from '../snapshots.js';

const Valid = StateTransformer.ROOT.id;

function snapshot(id: string, transformer: string): PluginState.Snapshot {
  return {
    id: id as any,
    data: { tree: { transforms: [{ parent: 'ref', transformer, params: void 0, ref: 'ref', version: '1' }] } },
  };
}

function stateSnapshot(...entries: PluginState.Snapshot[]): PluginStateSnapshotManager.StateSnapshot {
  return {
    timestamp: 1,
    version: 'test',
    current: void 0,
    playback: { isPlaying: false, nextSnapshotDelayInMs: 1000 },
    entries: entries.map((s) => PluginStateSnapshotManager.Entry(s, {})),
  };
}

describe('PluginStateSnapshotManager.setStateSnapshot', () => {
  function create() {
    const setSnapshot = vi.fn(async (_snapshot: PluginState.Snapshot) => {});
    const plugin = { state: { setSnapshot }, managers: { asset: { delete: vi.fn() } } } as unknown as PluginContext;
    return { manager: new PluginStateSnapshotManager(plugin), setSnapshot };
  }

  it('loads a valid multi-entry state', async () => {
    const { manager, setSnapshot } = create();
    const a = snapshot('a', Valid);
    const b = snapshot('b', Valid);
    expect(await manager.setStateSnapshot(stateSnapshot(a, b))).toBe(a);
    expect(manager.state.entries.size).toBe(2);
    expect(setSnapshot).toHaveBeenCalledWith(a);
    manager.dispose();
  });

  it('leaves the manager unchanged when any entry names an unregistered transformer', async () => {
    const { manager, setSnapshot } = create();
    await manager.setStateSnapshot(stateSnapshot(snapshot('old-1', Valid), snapshot('old-2', Valid)));
    setSnapshot.mockClear();
    const before = manager.state;
    const changed = vi.fn();
    manager.events.changed.subscribe(changed);

    const next = stateSnapshot(snapshot('new-1', Valid), snapshot('new-2', 'test.missing'));
    await expect(manager.setStateSnapshot(next)).rejects.toThrow(
      'Snapshot uses transformers that are not available in this plugin: test.missing.',
    );

    expect(manager.state).toBe(before);
    expect(manager.state.entries.toArray().map((e) => e.snapshot.id)).toEqual(['old-1', 'old-2']);
    expect(manager.getEntry('old-1')).toBeDefined();
    expect(manager.getEntry('new-1')).toBeUndefined();
    expect(changed).not.toHaveBeenCalled();
    expect(setSnapshot).not.toHaveBeenCalled();
    manager.dispose();
  });

  it('an entry replaced and named by its old id changes no other entry', async () => {
    const { manager } = create();
    await manager.setStateSnapshot(stateSnapshot(snapshot('a', Valid), snapshot('b', Valid)));
    manager.replace('a', snapshot('a2', Valid));
    const ids = () => manager.state.entries.toArray().map((e) => e.snapshot.id);
    expect(ids()).toEqual(['a2', 'b']);
    manager.replace('a', snapshot('a3', Valid));
    manager.move('a', 1);
    manager.remove('a');
    expect(ids()).toEqual(['a2', 'b']);
    manager.dispose();
  });
});

describe('a password of an address', () => {
  const At = 'https://me:pw@files.test/1cbs.bcif';
  const Text = `See [it](${At}), mail me@here.org (https://files.test/a)`;

  async function create() {
    const plugin = new PluginContext(DefaultPluginSpec());
    await plugin.init();
    const asset = Asset.getUrlAsset(plugin.managers.asset, At);
    plugin.managers.asset.set(asset, new File(['x'], '1cbs.bcif'));
    await plugin.build().toRoot().apply(Download, { url: asset, label: At }).commit();
    const { snapshot } = plugin.managers;
    const held = plugin.state.getSnapshot({ camera: false });
    snapshot.add(PluginStateSnapshotManager.Entry(held, { key: 'a', name: 'a', description: Text, sourceUrl: At }));
    const warned: string[] = [];
    plugin.log.warn = (m: string) => void warned.push(m);
    const url = () => [...plugin.state.data.cells.values()].flatMap((c) => c.transform.params?.url?.url ?? []);
    return { plugin, snapshot, warned, url };
  }

  it.each(['molj', 'molx'] as const)('is in no %s, and the log says so; the open scene keeps its own', async (type) => {
    const { plugin, snapshot, warned, url } = await create();
    try {
      const extra = { fields: { from: At } };
      const file = (await snapshot.serialize({ type, extra, params: { camera: false } })) as Blob;
      let texts = [await file.text()];
      if (type === 'molx') {
        const zip = (await plugin.runTask(Unzip(await file.arrayBuffer()))) as Record<string, Uint8Array>;
        texts = ['state.json', 'assets.json'].map((name) => new TextDecoder().decode(zip[name]));
      }
      for (const text of texts) {
        expect(text).toContain('https://files.test/1cbs.bcif');
        expect(text).not.toContain('pw@');
      }
      expect(texts[0]).toContain('See [it](https://files.test/1cbs.bcif), mail me@here.org (https://files.test/a)');
      expect(warned).toHaveLength(1);
      expect(warned[0]).toContain('password');
      expect(url()).toEqual([At]);
      expect(snapshot.state.entries.get(0)!.sourceUrl).toBe(At);
      snapshot.clear();
      warned.length = 0;
      await plugin.clear();
      await snapshot.serialize({ type: 'molj', params: { camera: false } });
      expect(warned).toEqual([]);
    } finally {
      plugin.dispose();
    }
  });
});

/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

import { Task } from '@molstar/core/task';
import { Asset, type AssetManager, DefaultAssetManager } from '@molstar/core/util/assets';
import type { StructPlugin } from '@molstar/struct-plugin';
import { hemeCif, testStructPlugin } from '@molstar/struct-plugin/testing';
import { until } from '@molstar/test-harness/wait';
import { afterEach, describe, expect, it } from 'vitest';
import { appPluginSpec } from '../compose.js';

// A command stopped while it reads (its signal) stops the read (plugin › Loading): the port, which never answers here,
// is told by the read's own signal, and the command ends as stopped, not as the service's failure.

let plugin: StructPlugin | undefined;
afterEach(async () => {
  await plugin?.dispose();
  plugin = undefined;
});

/** A network that never answers: each read's signal, what it is stopped by. */
function silent() {
  const reads: { url: string; signal: AbortSignal | undefined }[] = [];
  class SilentAssetManager extends DefaultAssetManager {
    override resolve(asset: Asset, type: any, options?: boolean | AssetManager.ResolveOptions): Task<any> {
      if (!Asset.isUrl(asset)) return super.resolve(asset, type, options);
      const signal = typeof options === 'object' ? options.signal : undefined;
      reads.push({ url: asset.url, signal });
      return Task.create(
        'Read',
        () => new Promise((_, no) => signal?.addEventListener('abort', () => no(signal.reason), { once: true })),
      );
    }
  }
  return Object.assign(() => ({ manager: new SilentAssetManager() }), { reads });
}

const Reads: Record<string, (structure: string) => [string, object]> = {
  'a SeqViewSpec': () => ['data.load-svs', { url: 'https://files.test/a.svsj' }],
  'PDBe’s preferred assembly': (structure) => ['pdbe.preferred-assembly', { structure }],
  'PDBe’s domains': (structure) => ['pdbe.domains', { structure }],
  'a Zenodo record': () => ['zenodo.list', { record: '1234' }],
  'ChannelsDB’s tunnels': () => ['sb-ncbr.load-tunnels', { source: 'pdb', id: '1tqn' }],
};

describe('a stopped command stops its read', () => {
  for (const [name, command] of Object.entries(Reads))
    it(name, async () => {
      const assets = silent();
      const spec = appPluginSpec();
      plugin = await testStructPlugin({
        features: spec.features,
        extensions: spec.extensions,
        replace: true,
        assets,
        config: { security: { host: 'app' } as never },
      });
      const r = await plugin.api.data.loadData(
        { data: hemeCif().replace(/HEME/g, '1TQN'), format: 'mmcif' },
        { origin: 'host' },
      );
      if (!r.ok) throw new Error(r.message);
      const structure = (r.value as { structures: string[] }).structures[0];
      const stop = new AbortController();
      const [id, args] = command(structure);
      const going = plugin.commands.run(id as never, args as never, { signal: stop.signal } as never);
      await until(() => assets.reads.length > 0, { timeout: 2000 });
      expect(assets.reads[0].signal).toBeDefined();
      stop.abort();
      expect(assets.reads[0].signal!.aborted).toBe(true);
      expect(await going).toMatchObject({ ok: false, code: 'aborted' });
      expect(plugin.models.log.entries.value.filter((e) => e.kind === 'error')).toEqual([]);
    });
});

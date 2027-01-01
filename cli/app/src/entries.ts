/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

// What an entry's id (`1tup`, `AF-P04637-F1`) reads: asked of Mol*'s own loader, headless, with every address it reads
// written down. Not built here from a pattern: a database's index is read on the way to some files.

import type { DataFile } from '@molstar/app-builder-extension';
import { createStructPlugin, MinimalStructPluginSpec } from '@molstar/struct-plugin';
import { entryFile, entryOf } from '@molstar/struct-plugin/extension';
import { Task } from '@molstar/core/task';
import { Asset, type AssetManager, DefaultAssetManager } from '@molstar/core/util/assets';
import { download } from './disk.js';
import { ExitCode, Failure, messageOf } from './failure.js';

class Recorder extends DefaultAssetManager {
  readonly read = new Map<string, Uint8Array>();

  override resolve<T extends Parameters<AssetManager['resolve']>[1]>(
    asset: Asset,
    type: T,
    options?: boolean | AssetManager.ResolveOptions,
  ): Task<Asset.Wrapper<T>> {
    if (!Asset.isUrl(asset)) return super.resolve(asset, type, options);
    return Task.create('Read', async (ctx) => {
      if (!this.has(asset)) {
        const { bytes } = await download(asset.url);
        this.read.set(asset.url, bytes);
        this.set(asset, new File([bytes as Uint8Array<ArrayBuffer>], asset.url));
      }
      return super.resolve(asset, type, options).runInContext(ctx);
    });
  }
}

export type EntryReader = (ids: readonly string[]) => Promise<DataFile[]>;

/** Whether a text is an entry's id. */
export const isEntry = (text: string) => entryOf(text) !== undefined;

export const readEntries: EntryReader = async (ids) => {
  if (!ids.length) return [];
  const manager = new Recorder();
  const plugin = await createStructPlugin(
    // (its reads are this person's own, as an app's)
    { ...MinimalStructPluginSpec(), config: { security: { host: 'app' } } },
    { assets: () => ({ manager }) },
  );
  try {
    const files: DataFile[] = [];
    for (const id of ids) {
      const entry = entryOf(id);
      if (!entry) throw new Failure(`'${id}' is no entry of a database`, ExitCode.Usage);
      try {
        const { url } = await entryFile(plugin, entry);
        for (const [address, bytes] of manager.read) files.push({ address, bytes });
        manager.read.clear();
        files.push({ address: url, bytes: (await download(url)).bytes });
      } catch (e) {
        throw new Failure(`The entry '${id}' cannot be read: ${messageOf(e)}`, ExitCode.Io);
      }
    }
    return files;
  } finally {
    await plugin.dispose();
  }
};

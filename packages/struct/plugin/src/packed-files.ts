/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

// `@molstar/struct-plugin/packed-files` (plugin › Security › Packed files): the files a page carries with it, by the
// address they are read from, so that what it says (`structure('1tup')`) is drawn with no network. The page's own
// script writes the table (`globalThis.molstarPacked`) before Mol* starts; nothing read by the plugin can add to it.

import { Task } from '@molstar/core/task';
import { Asset, type AssetManager, DefaultAssetManager, SizeLimitExceeded } from '@molstar/core/util/assets';
import { fromBase64 } from '@molstar/core/util/base64';
import type { RangeReadOptions } from '@molstar/core/util/assets-range';
import type { AssetManagerProvider } from './engine/ports.js';

/** A packed file: its bytes in the page, or the file beside the page that has them. */
export type PackedFile =
  | { readonly base64: string; readonly type?: string }
  | { readonly file: string; readonly type?: string };

/** By address: an absolute one, or relative to the page as its code writes it (`./my.cif`). */
export type PackedFiles = Readonly<Record<string, PackedFile>>;

/** What stands for the folder of a page opened from a disk, which has no address of a server: never a real host. */
export const PackedBase = 'https://packed.invalid/';

/** The table the page has, if it has one. */
export function pagePackedFiles(): PackedFiles | undefined {
  const table = (globalThis as { molstarPacked?: unknown }).molstarPacked;
  return typeof table === 'object' && table !== null ? (table as PackedFiles) : undefined;
}

/** The address a page's relative ones are read against. */
function pageBase(): string {
  const at = typeof document === 'undefined' ? undefined : document.baseURI;
  return at && /^https?:/.test(at) ? at : PackedBase;
}

const normal = (address: string, base: string): string | undefined => {
  try {
    const url = new URL(address, base);
    url.hash = '';
    return url.href;
  } catch {
    return undefined;
  }
};

/** Finds a packed file by any spelling of its address. */
class Table {
  private readonly files = new Map<string, PackedFile>();

  constructor(
    files: PackedFiles,
    readonly base: string,
  ) {
    for (const [address, file] of Object.entries(files)) {
      const key = normal(address, base);
      if (key) this.files.set(key, file);
    }
  }

  find(address: string): PackedFile | undefined {
    const key = normal(address, this.base);
    return key === undefined ? undefined : this.files.get(key);
  }
}

async function bytesOf(file: PackedFile, address: string, signal?: AbortSignal): Promise<Uint8Array<ArrayBuffer>> {
  if ('base64' in file) {
    const bytes = fromBase64(file.base64);
    if (!bytes) throw new Error(`The packed file of ${address} is damaged: pack the page again`);
    return bytes as Uint8Array<ArrayBuffer>;
  }
  // biome-ignore lint/style/noRestrictedGlobals: a file the page's own table names, never a document's
  const response = await fetch(file.file, signal ? { signal } : {});
  if (!response.ok) throw new Error(`${file.file} is not beside the page (${response.status}): it was packed with it`);
  return new Uint8Array(await response.arrayBuffer());
}

/** An asset manager that reads the packed files by their addresses, and any other address as `DefaultAssetManager` does. */
export class PackedAssets extends DefaultAssetManager {
  private readonly table: Table;

  constructor(files: PackedFiles, base = pageBase()) {
    super();
    this.table = new Table(files, base);
    const { openRange } = this;
    // (a range reader of a packed file reads the file itself)
    Object.defineProperty(this, 'openRange', {
      value: (asset: Asset, options: RangeReadOptions = {}) => {
        const file = this.fileOf(asset);
        if (!file) return openRange(asset, options);
        return Task.create('Open a packed file', async (ctx) => {
          const { url } = asset as Asset.Url;
          const held = Asset.File(new File([await bytesOf(file, url, options.signal)], url));
          return openRange(held, options).runInContext(ctx);
        });
      },
    });
  }

  /** The packed file of an asset, unless it is held already; an address only a packed page has is refused. */
  private fileOf(asset: Asset): PackedFile | undefined {
    if (!Asset.isUrl(asset) || asset.body || this.has(asset)) return undefined;
    const file = this.table.find(asset.url);
    if (!file && asset.url.startsWith(PackedBase))
      throw new Error(
        `./${asset.url.slice(PackedBase.length)} is not packed with this page, and a page opened from a disk reads no other file`,
      );
    return file;
  }

  override resolve<T extends Parameters<AssetManager['resolve']>[1]>(
    asset: Asset,
    type: T,
    options: boolean | AssetManager.ResolveOptions = true,
  ): Task<Asset.Wrapper<T>> {
    return Task.create('Read a file', async (ctx) => {
      const file = this.fileOf(asset);
      if (file) {
        const { url } = asset as Asset.Url;
        const { maxBytes, signal } = typeof options === 'object' ? options : {};
        const bytes = await bytesOf(file, url, signal);
        // refused before it is held: nobody would let go of it
        if (maxBytes !== undefined && bytes.length > maxBytes) throw new SizeLimitExceeded(maxBytes, url);
        if (signal?.aborted) throw Task.Aborted('');
        if (!this.has(asset)) this.set(asset, new File([bytes], url));
      }
      return super.resolve(asset, type, options).runInContext(ctx);
    });
  }
}

/** The `assets` of a page with a table; none: the plugin's own. */
export function packedAssets(): AssetManagerProvider | undefined {
  const files = pagePackedFiles();
  return files && (() => ({ manager: new PackedAssets(files), disposeWithPlugin: true }));
}

/** A page's own files, for its own scripts. */
export const files = {
  /**
   * `fetch(address)`, from the files packed with the page where it is one of them: the same line works while the app is
   * made and once it is packed, from a disk too. For addresses the page itself writes: no read policy judges them.
   */
  async get(address: string): Promise<Response> {
    const packed = pagePackedFiles();
    const file = packed && new Table(packed, pageBase()).find(address);
    // biome-ignore lint/style/noRestrictedGlobals: the page's own script asks, as it would by `fetch`
    if (!file) return fetch(address);
    return new Response(await bytesOf(file, address), file.type ? { headers: { 'Content-Type': file.type } } : {});
  },
};

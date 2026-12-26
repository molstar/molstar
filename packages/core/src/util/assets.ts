/**
 * Copyright (c) 2020-2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 * @author Alexander Rose <alexander.rose@weirdbyte.de>
 */

import { UUID } from './uuid.js';
import {
  checkMaxBytes,
  fetchData,
  HttpStatusError,
  NetworkError,
  SizeLimitExceeded,
  type FetchDataParams,
  type DataType,
  type DataResponse,
  decodeData,
  readFromFile,
} from './data-source.js';
import { Task, type RuntimeContext } from '@molstar/core/task';
import { locationName } from './location-name.js';
import { File_ as File } from './nodejs-shims.js';
import { iterableToArray } from '@molstar/core/data/util/array';
import { gzipDeclaredSize, isGzip, MaxDeflateRatio, ungzip } from './zip/zip.js';
import type { AssetRangeReader, AssetRequests, RangeReadOptions } from './assets-range.js';
import { defaultRanges, httpRequests } from './internal/range-pages.js';

export { AssetManager, DefaultAssetManager, Asset, HttpStatusError, NetworkError, SizeLimitExceeded };
export {
  type AssetRange,
  AssetRangeError,
  type AssetAnswer,
  type AssetRangeReader,
  type AssetRequest,
  type AssetRequests,
  openRanges,
  type RangeReadOptions,
} from './assets-range.js';

type _File = File;
type Asset = Asset.Url | Asset.File;

namespace Asset {
  export type Url = {
    kind: 'url';
    id: UUID;
    url: string;
    title?: string;
    body?: string;
    headers?: Record<string, string>;
  };
  export type File = { kind: 'file'; id: UUID; name: string; file?: _File };

  export function Url(url: string, options?: { body?: string; title?: string; headers?: Record<string, string> }): Url {
    return { kind: 'url', id: UUID.create22(), url, ...options };
  }

  export function File(file: _File): File {
    return { kind: 'file', id: UUID.create22(), name: file.name, file };
  }

  export function isUrl(x?: Asset): x is Url {
    return x?.kind === 'url';
  }

  export function isFile(x?: Asset): x is File {
    return x?.kind === 'file';
  }

  export interface Wrapper<T extends DataType = DataType> {
    /** What the manager holds it as: the asset asked for, or its own of the same address. */
    readonly asset?: Asset;
    readonly data: DataResponse<T>;
    dispose: () => void;
  }

  export function Wrapper<T extends DataType = DataType>(data: DataResponse<T>, asset: Asset, manager: AssetManager) {
    return {
      data,
      asset,
      dispose: () => {
        manager.release(asset);
      },
    };
  }

  export function getUrl(url: string | Url) {
    return typeof url === 'string' ? url : url.url;
  }

  export function getUrlAsset(
    manager: AssetManager,
    url: string | Url,
    body?: string,
    headers?: Record<string, string>,
  ) {
    if (typeof url === 'string') {
      const asset = manager.tryFindUrl(url, body, headers);
      return asset || Url(url, { body, headers });
    }
    return url;
  }
}

function urlHeadersEqual(a?: Record<string, string>, b?: Record<string, string>) {
  const aKeys = a ? Object.keys(a) : [];
  const bKeys = b ? Object.keys(b) : [];
  if (aKeys.length !== bKeys.length) return false;

  for (const key of aKeys) {
    if (a![key] !== b![key]) return false;
  }
  return true;
}

/**
 * The key of the byte cache (`DefaultAssetManager`), or `undefined` for a request that is not cached.
 *
 * Only plain GETs are cached: a request with a body (POST: GraphQL, queries) can answer differently every time, so it
 * keeps the per-asset behavior (one download per `Asset.Url`). The headers are part of the key (an `Authorization` or
 * `Accept` header changes the response); the title is not. The response type is deliberately not part of the key: the
 * cache holds the raw bytes and every type (`string`, `json`, `binary`, ...) is decoded from them (`decodeData`), so
 * a text and a binary read of one URL share one download.
 */
function urlCacheKey(asset: Asset.Url, net: NetOptions): string | undefined {
  if (asset.body) return undefined;
  const headers = asset.headers
    ? Object.keys(asset.headers)
        .sort()
        .map((k) => [k, asset.headers![k]])
    : [];
  // what changes the response is part of the key: reads with other credentials or redirect rule do not share a download;
  // the bound is no part of it, what a reader accepts is its own (`util/_spec/assets.md` §8)
  return JSON.stringify(['GET', asset.url, headers, netKey(net)]);
}

/** The options of a read that go to the download (`AssetManager.ResolveOptions`, `util/_spec/assets.md` §8). */
type NetOptions = Pick<FetchDataParams, 'credentials' | 'redirect' | 'referrerPolicy' | 'maxBytes' | 'signal'> &
  Pick<AssetManager.ResolveOptions, 'partition'>;

/** What of a read's options changes the response, as held with an asset: another read does not take it as its own. */
function netKey(net: NetOptions) {
  return `${net.credentials ?? ''}|${net.redirect ?? ''}|${net.partition ?? ''}`;
}

function netOptions(options: boolean | AssetManager.ResolveOptions): NetOptions {
  if (typeof options === 'boolean') return {};
  const { credentials, redirect, referrerPolicy, signal, maxBytes, partition } = options;
  return {
    ...(partition !== undefined ? { partition } : {}),
    ...(credentials !== undefined ? { credentials } : {}),
    ...(redirect !== undefined ? { redirect } : {}),
    ...(referrerPolicy !== undefined ? { referrerPolicy } : {}),
    ...(signal !== undefined ? { signal } : {}),
    ...(maxBytes !== undefined ? { maxBytes } : {}),
  };
}

function abortedBy(signal: AbortSignal) {
  const { reason } = signal;
  return Task.Aborted(typeof reason === 'string' ? reason : reason instanceof Error ? reason.message : '');
}

/** `promise`, or the abort of `signal` as soon as it comes (the promise is left to finish). */
function untilAborted<T>(promise: Promise<T>, signal: AbortSignal | undefined): Promise<T> {
  if (!signal) return promise;
  return new Promise<T>((resolve, reject) => {
    const onAbort = () => reject(abortedBy(signal));
    if (signal.aborted) return onAbort();
    signal.addEventListener('abort', onAbort, { once: true });
    promise.then(
      (v) => {
        signal.removeEventListener('abort', onAbort);
        resolve(v);
      },
      (e) => {
        signal.removeEventListener('abort', onAbort);
        reject(e);
      },
    );
  });
}

/** A URL asset as a task or an error names it: never its address, which may hold a password or a key. */
const calledOf = (asset: Asset.Url) => asset.title || locationName(asset.url);

/** Refuses held bytes that are over the bound of this read (a hit of the cache, a file). */
function checkSize(size: number, net: NetOptions, what: string) {
  if (net.maxBytes !== undefined && size > net.maxBytes) throw new SizeLimitExceeded(net.maxBytes, what);
}

/** A cached download: in flight (`pending`) or done (`bytes`); `refCount` counts holders, in-flight waiters included. */
interface UrlCacheEntry extends InflatedCache {
  refCount: number;
  /** What the download stops at (its first reader's `maxBytes`). */
  readonly limit: number;
  bytes?: Uint8Array<ArrayBuffer>;
  pending?: Promise<Uint8Array<ArrayBuffer>>;
}

/** The inflated bytes of gzipped held bytes, made on the first `decompress` read (`util/_spec/assets.md` §5). */
interface InflatedCache {
  inflated?: Promise<Uint8Array<ArrayBuffer>>;
}

function inflateGzip(ctx: RuntimeContext, data: Uint8Array<ArrayBuffer>) {
  const size = gzipDeclaredSize(data);
  if (size > data.length * MaxDeflateRatio + 1024) {
    throw new Error(`gzip data declares ${size} bytes inflated, more than ${data.length} compressed bytes can hold`);
  }
  return ungzip(ctx, data);
}

/** Whether the task of `ctx` was aborted: its next update throws an abort. */
async function isAborted(ctx: RuntimeContext) {
  try {
    await ctx.update();
    return false;
  } catch (e) {
    return Task.isAbort(e);
  }
}

/**
 * A held asset. Its bytes are held once (`util/_spec/assets.md`): a download's bytes, or a file's read (and
 * decompressed) on its first shared read. `file` is the source file, or for a download one made from the bytes on
 * access.
 */
class HeldAsset implements AssetManager.Entry {
  refCount = 0;
  /** The credentials and redirect rule the download was made with (`netKey`); unset for a file or a static asset. */
  net: string | undefined;
  /** The decompressed bytes every read but `'zip'` decodes; `undefined` until a file's first shared read. */
  bytes: Uint8Array<ArrayBuffer> | undefined;

  get file(): File {
    return this.source ?? new File([this.bytes!], 'raw-data');
  }

  /** The size of what is held, for the bound of a read (the source file's, else the bytes'). */
  get size() {
    return this.source ? this.source.size : this.bytes!.length;
  }

  get name() {
    return this.source?.name ?? 'raw-data';
  }

  /** The file the bytes are read from, if any (a range reader's validators, §10). */
  get sourceFile(): File | undefined {
    return this.source;
  }

  /** The same bytes held as another asset: no other reader's download, let go of on its own. */
  as(asset: Asset): HeldAsset {
    const held = new HeldAsset(asset, this.source, this.bytes, undefined, this.isStatic, this.tag);
    held.net = this.net;
    return held;
  }

  /** What was inflated of them goes (made again on demand). */
  dropInflated() {
    this.inflatedCache.inflated = undefined;
  }

  /** Lets go of bytes read from the source file; a download's bytes are all it has and stay. */
  dropBytes() {
    if (!this.source) return;
    this.bytes = undefined;
    this.inflatedCache.inflated = undefined;
  }

  /**
   * Holds no bytes in memory: a file keeps its source; a download's bytes become one (a `Blob`, which a browser may keep
   * outside the JS heap), read again from it on the next read (§6).
   */
  toSource() {
    if (!this.source) this.source = new File([this.bytes!], 'raw-data');
    this.bytes = undefined;
    this.inflatedCache.inflated = undefined;
  }

  constructor(
    readonly asset: Asset,
    /** The file the bytes are read from; `undefined` for a download, until `toSource`. */
    private source: File | undefined,
    bytes?: Uint8Array<ArrayBuffer>,
    /** The URL cache entry it holds, with its key; `undefined` once it has let go of it (`letGoOfBytes`). */
    public cached?: { readonly key: string; readonly entry: UrlCacheEntry },
    readonly isStatic?: boolean,
    readonly tag?: string,
    /** A download's is its URL cache entry's, shared by every asset of the URL. */
    private readonly inflatedCache: InflatedCache = {},
  ) {
    this.bytes = bytes;
  }

  async read<T extends DataType>(
    ctx: RuntimeContext,
    type: T,
    shared: boolean,
    decompress: boolean,
  ): Promise<DataResponse<T>> {
    // A file is read from its source unless its bytes are held or asked for shared: holding them for every read would
    // keep in memory what the file keeps on disk. A zip keeps its entries apart, which `bytes` (one decompressed entry)
    // cannot stand for.
    const holds = this.bytes !== undefined || (shared && type === 'binary');
    if (this.source && (type === 'zip' || (!holds && !decompress))) {
      return readFromFile(this.source, type).runInContext(ctx);
    }
    // `owned`: bytes read or inflated for this read only, nobody else's: a binary read returns them without a copy
    let owned = false;
    let bytes = this.bytes;
    if (!bytes) {
      bytes = await readFromFile(this.source!, 'binary').runInContext(ctx);
      if (holds) this.bytes = bytes;
      else owned = true;
    }
    if (decompress && type !== 'zip' && isGzip(bytes)) {
      bytes = await this.inflate(ctx, bytes, holds);
      owned = !holds;
    }
    if (type === 'binary') return (shared || owned ? bytes : bytes.slice()) as DataResponse<T>;
    return decodeData(ctx, bytes, type);
  }

  /**
   * Held bytes inflate once, whoever asks first; a failure is not kept. The inflate runs in the first reader's task:
   * when that task is aborted, a reader that was not takes over, as a waiter of an aborted download does.
   */
  private async inflate(ctx: RuntimeContext, bytes: Uint8Array<ArrayBuffer>, held: boolean) {
    if (!held) return inflateGzip(ctx, bytes);
    const cache = this.inflatedCache;
    for (;;) {
      let inflated = cache.inflated;
      if (!inflated) {
        const started = inflateGzip(ctx, bytes);
        cache.inflated = inflated = started;
        started.catch(() => {
          if (cache.inflated === started) cache.inflated = undefined;
        });
      }
      try {
        return await inflated;
      } catch (e) {
        if (Task.isAbort(e) && !(await isAborted(ctx))) continue;
        throw e;
      }
    }
  }
}

/**
 * Holds assets (URL downloads and files) and their bytes, ref-counted: `resolve` takes a reference and
 * `Asset.Wrapper.dispose` (`release`) gives it back. `DefaultAssetManager` is the implementation; a plugin takes a
 * custom one from `PluginSpec.assetManager`.
 */
interface AssetManager {
  /** Every held asset with its bytes. */
  readonly assets: AssetManager.Entry[];
  tryFindUrl(url: string, body?: string, headers?: Record<string, string>): Asset.Url | undefined;
  tryFindFilename(name: string): Asset | undefined;
  /** Holds `file` as the bytes of `asset`, replacing what it held; a static asset outlives its last `release`. */
  set(asset: Asset, file: File, options?: { isStatic?: boolean; tag?: string }): void;
  get(asset: Asset): AssetManager.Entry | undefined;
  delete(asset: Asset): boolean;
  has(asset: Asset): boolean;
  /**
   * Reads the asset, taking a reference (`store` on, the default) that the returned wrapper's `dispose` gives back.
   * `shared`: a `'binary'` read may return the held bytes themselves, which the caller must not change (a manager may
   * still return a copy).
   */
  resolve<T extends DataType>(
    asset: Asset,
    type: T,
    store?: boolean | AssetManager.ResolveOptions,
  ): Task<Asset.Wrapper<T>>;
  release(asset: Asset): void;
  /** `resolve` honors `decompress` (`DefaultAssetManager` does); without it `AssetManager.resolveData` inflates. */
  readonly decompresses?: boolean;
  /**
   * The asset's bytes are not needed in memory any more (its reader holds them in another form, a response turned to
   * text): a manager may let go of them, keeping what it reads them again from. Optional, a hint.
   */
  letGoOfBytes?(asset: Asset): void;
  /**
   * What is held of `asset` now, whatever its holders do next: for who may need it again (an undo); the same object
   * for the same bytes. It takes no reference; the bytes go with the last who has it. Optional: without it such a
   * reader reads the asset again.
   */
  keep?(asset: Asset): AssetManager.Kept | undefined;
  /**
   * Byte ranges of the asset, read by page and cached by asset and page (`util/_spec/assets.md` §10). Optional:
   * `openRanges` serves a manager without it by reading the asset whole.
   */
  readonly openRange?: (asset: Asset, options?: RangeReadOptions) => Task<AssetRangeReader>;
  /**
   * Single range and HEAD requests to a URL, nothing cached (`util/_spec/assets.md` §10). Optional: without it such a
   * reader reads the asset whole. A manager that refuses the URL throws.
   */
  readonly openRequests?: (
    asset: Asset.Url,
    options?: Pick<AssetManager.ResolveOptions, 'credentials' | 'redirect' | 'referrerPolicy'>,
  ) => AssetRequests;
  clearTag(tag: string): void;
  clear(): void;
  dispose(): void;
}

namespace AssetManager {
  /**
   * `manager.resolve` with `decompress` honored by any manager: one that does not inflate (`decompresses` unset, a
   * custom one) is asked for the bytes, which are inflated, uncached, and read as `type` here (`util/_spec/assets.md`
   * §5).
   */
  export function resolveData<T extends DataType>(
    manager: AssetManager,
    asset: Asset,
    type: T,
    options: ResolveOptions = {},
  ): Task<Asset.Wrapper<T>> {
    if (!options.decompress || manager.decompresses) return manager.resolve(asset, type, options);
    return Task.create(`Read ${Asset.isUrl(asset) ? calledOf(asset) : asset.name}`, async (ctx) => {
      const held = await manager.resolve(asset, 'binary', { ...options, decompress: false }).runInContext(ctx);
      try {
        let bytes = held.data;
        if (type !== 'zip' && isGzip(bytes)) bytes = await inflateGzip(ctx, bytes);
        const data = (type === 'binary' ? bytes : await decodeData(ctx, bytes, type)) as DataResponse<T>;
        return { data, asset: held.asset ?? asset, dispose: held.dispose };
      } catch (e) {
        held.dispose();
        throw e;
      }
    });
  }

  export interface ResolveOptions {
    /**
     * Whether cookies and HTTP authentication go with a download (`fetch`'s `credentials`). A manager honors it or
     * refuses the read. `DefaultAssetManager`: `fetch`'s own default when absent (`util/_spec/assets.md` §8).
     */
    credentials?: 'omit' | 'same-origin' | 'include';
    /** What a redirect does: followed, or the read fails. A manager honors it or refuses the read (default `'follow'`). */
    redirect?: 'follow' | 'error';
    /**
     * What a download tells the server of the page that reads it (`fetch`'s `referrerPolicy`): `'no-referrer'`, nothing.
     * A manager honors it or refuses the read (default: the page's own).
     */
    referrerPolicy?: 'no-referrer';
    /**
     * Whose read it is, where a host tells its readers apart: bytes held or on their way for one partition are not
     * given to another, which reads its own. A hint: a manager may do without (default: one for all).
     */
    partition?: string;
    /** Cancels the read: it rejects as aborted and the download stops. A manager honors it or refuses the read. */
    signal?: AbortSignal;
    /**
     * The largest asset, in bytes as received, enforced while the body streams: a larger one fails with
     * `SizeLimitExceeded`. A manager honors it or refuses the read (default: no bound).
     */
    maxBytes?: number;
    /** Hold the asset (default `true`). */
    store?: boolean;
    /** A `'binary'` read may return the held bytes, read-only, instead of a copy (default `false`). */
    shared?: boolean;
    /**
     * Gzip bytes (told by their magic bytes, not the name) are inflated before the read, once for held bytes (default
     * `false`): a server that sends `.gz` files without `Content-Encoding`. Not for `'zip'` reads.
     */
    decompress?: boolean;
  }

  /** An asset as it was held (`keep`). */
  export interface Kept {
    /** In bytes as received. */
    readonly size: number;
    /** Whether the manager holds it still: its bytes cost nothing more. */
    readonly isHeld: boolean;
    /**
     * Holds it again, as `asset` unless that is held, for the next `resolve` to take; the returned function lets go of
     * it when none did.
     */
    holdAs(asset: Asset): () => void;
  }

  export interface Entry {
    readonly asset: Asset;
    readonly file: File;
    readonly isStatic?: boolean;
    readonly tag?: string;
  }
}

/**
 * The default `AssetManager`.
 *
 * URL assets read through a URL-keyed, ref-counted byte cache (`urlCacheKey`): the first `resolve` of a URL downloads,
 * later ones (another `Asset.Url` of the same URL and headers, or the same one) are served from the held bytes, and
 * concurrent ones share the download in flight, so a URL is fetched once whoever asks first. The bytes live while any
 * asset that resolved to them is held and are dropped with the last one.
 *
 * - A failed download is not cached, the next `resolve` fetches again. The waiters of that download get its error.
 * - An aborted download (its requester was aborted) does not fail the waiters: they that are still interested retry,
 *   one of them becoming the downloader. A waiter itself notices its own abort when its task next updates.
 * - `resolve(asset, type, false)` (`store` off) and requests with a body bypass the cache.
 *
 * Bytes are held once (`util/_spec/assets.md`): a download as received, a file read and decompressed on its first
 * `shared` read; every read decodes from them, and a `shared` binary read returns them without a copy.
 */
class DefaultAssetManager implements AssetManager {
  // TODO: when serializing, check for duplicates?
  readonly decompresses = true;

  private _assets = new Map<string, HeldAsset>();
  private readonly _kept = new WeakMap<HeldAsset, AssetManager.Kept>();
  private _urlCache = new Map<string, UrlCacheEntry>();
  /** Range readers' page stores, by the URL cache's key or the file (§10). */
  private _ranges = defaultRanges({
    manager: this,
    held: (asset) => {
      const entry = this._assets.get(asset.id);
      if (!entry) return undefined;
      // the entry's file, not the asset's: `set` may hold another one under the asset
      return entry.bytes ? { bytes: entry.bytes, file: entry.sourceFile } : { file: entry.file };
    },
    urlKey: urlCacheKey,
  });

  readonly openRange = (asset: Asset, options?: RangeReadOptions): Task<AssetRangeReader> =>
    this._ranges.open(asset, options);

  readonly openRequests = httpRequests;

  get assets(): AssetManager.Entry[] {
    return iterableToArray(this._assets.values());
  }

  /** The number of URLs the byte cache holds or is downloading. */
  get urlCacheSize() {
    return this._urlCache.size;
  }

  tryFindUrl(url: string, body?: string, headers?: Record<string, string>): Asset.Url | undefined {
    const assets = this.assets.values();
    while (true) {
      const v = assets.next();
      if (v.done) return;
      const asset = v.value.asset;
      if (
        Asset.isUrl(asset) &&
        asset.url === url &&
        (asset.body || '') === (body || '') &&
        urlHeadersEqual(asset.headers, headers)
      )
        return asset;
    }
  }

  tryFindFilename(name: string): Asset | undefined {
    const it = this._assets.values();
    while (true) {
      const { done, value } = it.next();
      if (done) break;
      if (value.name === name) return value.asset;
    }
  }

  set(asset: Asset, file: File, options?: { isStatic?: boolean; tag?: string }) {
    this._remove(asset.id);
    this._assets.set(asset.id, new HeldAsset(asset, file, undefined, undefined, options?.isStatic, options?.tag));
  }

  get(asset: Asset): AssetManager.Entry | undefined {
    return this._assets.get(asset.id);
  }

  delete(asset: Asset) {
    return this._remove(asset.id);
  }

  has(asset: Asset) {
    return this._assets.has(asset.id);
  }

  resolve<T extends DataType>(
    asset: Asset,
    type: T,
    options: boolean | AssetManager.ResolveOptions = true,
  ): Task<Asset.Wrapper<T>> {
    const store = typeof options === 'boolean' ? options : options.store !== false;
    const shared = typeof options === 'boolean' ? false : !!options.shared;
    const decompress = typeof options === 'boolean' ? false : !!options.decompress;
    const net = netOptions(options);
    if (Asset.isUrl(asset)) {
      return Task.create(`Download ${calledOf(asset)}`, async (ctx) => {
        checkMaxBytes(net.maxBytes);
        if (net.signal?.aborted) throw abortedBy(net.signal);
        if (this._assets.has(asset.id)) {
          const entry = this._assets.get(asset.id)!;
          // held bytes are what the credentials of their own read got: another read is refused, not served them
          if (entry.net !== undefined && entry.net !== netKey(net))
            throw new Error(
              `${calledOf(asset)} is held from another kind of read: other credentials, another partition or rule`,
            );
          checkSize(entry.size, net, asset.url);
          entry.refCount++;
          return this._readHeld(ctx, entry, type, shared, decompress);
        }

        if (!store) {
          if (!decompress)
            return Asset.Wrapper(await fetchData({ ...asset, ...net, type }).runInContext(ctx), asset, this);
          const entry = new HeldAsset(
            asset,
            undefined,
            await fetchData({ ...asset, ...net, type: 'binary' }).runInContext(ctx),
          );
          return Asset.Wrapper(await entry.read(ctx, type, true, true), asset, this);
        }

        const key = urlCacheKey(asset, net);
        if (key === undefined) {
          const data = await fetchData({ ...asset, ...net, type: 'binary' }).runInContext(ctx);
          const entry = new HeldAsset(asset, undefined, data);
          entry.net = netKey(net);
          this._assets.set(asset.id, entry);
          entry.refCount = 1;
          return this._readHeld(ctx, entry, type, shared, decompress);
        }

        // read through the byte cache: the asset takes one hold of the entry, given back when it leaves the manager
        const held = await this._acquireUrl(ctx, asset, key, net);
        let entry = this._assets.get(asset.id);
        if (entry) {
          // the same asset was resolved concurrently and registered first
          this._releaseUrl(key, held);
          if (entry.net !== undefined && entry.net !== netKey(net))
            throw new Error(
              `${calledOf(asset)} is held from another kind of read: other credentials, another partition or rule`,
            );
        } else {
          entry = new HeldAsset(asset, undefined, held.bytes!, { key, entry: held }, undefined, undefined, held);
          entry.net = netKey(net);
          this._assets.set(asset.id, entry);
        }
        entry.refCount++;
        return this._readHeld(ctx, entry, type, shared, decompress);
      });
    } else {
      return Task.create(`Read ${asset.name}`, async (ctx) => {
        checkMaxBytes(net.maxBytes);
        if (this._assets.has(asset.id)) {
          const entry = this._assets.get(asset.id)!;
          checkSize(entry.size, net, asset.name);
          entry.refCount++;
          return this._readHeld(ctx, entry, type, shared, decompress);
        }
        if (!(asset.file instanceof File)) {
          throw new Error(`Cannot resolve file asset '${asset.name}' (${asset.id})`);
        }
        if (net.signal?.aborted) throw abortedBy(net.signal);
        checkSize(asset.file.size, net, asset.name);
        if (!store && !decompress) {
          return Asset.Wrapper(await readFromFile(asset.file, type).runInContext(ctx), asset, this);
        }
        if (!store)
          return Asset.Wrapper(await new HeldAsset(asset, asset.file).read(ctx, type, false, true), asset, this);
        const entry = new HeldAsset(asset, asset.file);
        this._assets.set(asset.id, entry);
        entry.refCount = 1;
        return this._readHeld(ctx, entry, type, shared, decompress);
      });
    }
  }

  /** Reads an entry the caller took a hold of; a failed read gives the hold back (perf-audit-2 01/B12) */
  private async _readHeld<T extends DataType>(
    ctx: RuntimeContext,
    entry: HeldAsset,
    type: T,
    shared: boolean,
    decompress: boolean,
  ): Promise<Asset.Wrapper<T>> {
    try {
      return Asset.Wrapper(await entry.read(ctx, type, shared, decompress), entry.asset, this);
    } catch (e) {
      this.release(entry.asset);
      throw e;
    }
  }

  /** §6: the asset's entry holds no bytes in memory; not while other assets of its URL share them. */
  letGoOfBytes(asset: Asset) {
    const entry = this._assets.get(asset.id);
    if (!entry) return;
    if (entry.cached) {
      if (entry.cached.entry.refCount > 1) return;
      // the bytes leave the URL cache with its only hold, this entry's: the next download of the URL fetches again
      this._releaseUrl(entry.cached.key, entry.cached.entry);
      entry.cached = undefined;
    }
    entry.toSource();
  }

  keep(asset: Asset): AssetManager.Kept | undefined {
    const held = this._assets.get(asset.id);
    if (!held) return undefined;
    const known = this._kept.get(held);
    if (known) return known;
    let entry = held;
    const isHeld = () => this._assets.get(entry.asset.id) === entry;
    const kept: AssetManager.Kept = {
      size: entry.size,
      get isHeld() {
        return isHeld();
      },
      holdAs: (as) => {
        if (this._assets.has(as.id)) return () => {};
        const again = entry.as(as);
        this._assets.set(as.id, again);
        entry = again;
        this._kept.set(again, kept);
        return () => {
          if (again.refCount <= 0 && this._assets.get(as.id) === again) this._remove(as.id);
        };
      },
    };
    this._kept.set(held, kept);
    return kept;
  }

  release(asset: Asset) {
    const entry = this._assets.get(asset.id);
    if (!entry) return;
    entry.refCount--;
    if (entry.refCount > 0) return;
    if (!entry.isStatic) this._remove(asset.id);
    // a static file outlives its holders; its bytes do not, they are read again on the next resolve
    else entry.dropBytes();
  }

  clearTag(tag: string) {
    const keys = Array.from(this._assets.keys());
    for (const key of keys) {
      const entry = this._assets.get(key);
      if (entry && entry.tag === tag) {
        this._remove(key);
      }
    }
  }

  clear() {
    for (const id of Array.from(this._assets.keys())) this._remove(id);
    // range readers' pages go too: their reads reject from now on
    this._ranges.clear();
  }

  dispose() {
    this.clear();
  }

  /** Deletes an asset entry and gives back its hold of the byte cache. */
  private _remove(id: string) {
    const entry = this._assets.get(id);
    if (!entry) return false;
    this._assets.delete(id);
    if (entry.cached) this._releaseUrl(entry.cached.key, entry.cached.entry);
    // (kept past its last holder, its bytes alone)
    if (!entry.cached || entry.cached.entry.refCount <= 0) entry.dropInflated();
    return true;
  }

  private _releaseUrl(key: string, entry: UrlCacheEntry) {
    entry.refCount--;
    if (entry.refCount <= 0 && this._urlCache.get(key) === entry) this._urlCache.delete(key);
  }

  /** A hit, the download in flight, or a new download; returns an entry with `bytes` and one hold taken for the caller. */
  private async _acquireUrl(
    ctx: RuntimeContext,
    asset: Asset.Url,
    key: string,
    net: NetOptions,
  ): Promise<UrlCacheEntry> {
    for (;;) {
      const entry = this._urlCache.get(key);
      // one on its way that stops at less is not waited for: its refusal is its own reader's. This one takes its place
      if (!entry || (!entry.bytes && entry.limit < (net.maxBytes ?? Number.POSITIVE_INFINITY)))
        return this._download(ctx, asset, key, net);

      if (entry.bytes) checkSize(entry.bytes.length, net, asset.url);
      entry.refCount++;
      if (entry.bytes) return entry;

      // wait for the download in flight (an abort of this task, or of this read's signal, surfaces here)
      try {
        await ctx.update({ message: `Waiting for ${calledOf(asset)}` });
        const bytes = await untilAborted(entry.pending!, net.signal);
        checkSize(bytes.length, net, asset.url);
        return entry;
      } catch (e) {
        this._releaseUrl(key, entry);
        // the downloader was aborted, not this task nor this read's signal: not a failure for us, take over
        if (Task.isAbort(e) && !net.signal?.aborted && !(await isAborted(ctx))) continue;
        throw e;
      }
    }
  }

  private async _download(ctx: RuntimeContext, asset: Asset.Url, key: string, net: NetOptions): Promise<UrlCacheEntry> {
    const entry: UrlCacheEntry = { refCount: 1, limit: net.maxBytes ?? Number.POSITIVE_INFINITY };
    this._urlCache.set(key, entry);
    const pending = fetchData({ ...asset, ...net, type: 'binary' }).runInContext(ctx);
    entry.pending = pending;
    pending.then(
      (bytes) => {
        entry.bytes = bytes;
        entry.pending = undefined;
      },
      () => {
        // not cached: the next request fetches again
        if (this._urlCache.get(key) === entry) this._urlCache.delete(key);
      },
    );
    try {
      await pending;
      return entry;
    } catch (e) {
      this._releaseUrl(key, entry);
      throw e;
    }
  }
}

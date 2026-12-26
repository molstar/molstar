/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 * @author Alexander Rose <alexander.rose@weirdbyte.de>
 */

import { Task } from '@molstar/core/task';
import type { Asset, AssetManager } from '../assets.js';
import {
  type AssetRange,
  AssetRangeError,
  type AssetRangeReader,
  type AssetRequests,
  type RangeReadOptions,
} from '../assets-range.js';
import { checkMaxBytes, HttpStatusError, SizeLimitExceeded } from '../data-source.js';
import { RUNNING_IN_NODEJS } from '../nodejs-shims.js';
import { fileUrlPath, getFS } from './fs.js';
import { networkError, requestError } from './network-error.js';

// The range reads' implementation (`_spec/assets.md` §10): `DefaultAssetManager.openRange`'s page stores
// (`defaultRanges`) and `openRanges`' whole-asset fallback (`wholeReader`). Not published (`./util/internal/*` is not
// exported): `assets-range.ts` holds the public names.

const DefaultPageSize = 64 * 1024;
const DefaultMaxPages = 256;

type Validators = AssetRangeReader['validators'];
const NoValidators: Validators = Object.freeze({});

/** The validators of a response, each header as sent (a weak `ETag` kept): what the reader gives (§10). */
function httpValidators(response: Response): Validators {
  const etag = response.headers.get('ETag');
  const lastModified = response.headers.get('Last-Modified');
  return Object.freeze({ ...(etag !== null ? { etag } : {}), ...(lastModified !== null ? { lastModified } : {}) });
}

/** A modification time as an HTTP date (one spelling of `lastModified` whatever the source); none when unknown. */
function timeValidators(ms: number | undefined): Validators {
  return ms !== undefined && Number.isFinite(ms)
    ? Object.freeze({ lastModified: new Date(ms).toUTCString() })
    : NoValidators;
}

/** The validators of a file, made once (a `File`'s date does not change): one object for its readers, held or not. */
const fileValidators = new WeakMap<File, Validators>();

/** A `File`'s `lastModified`; a `Blob` with no name has none. */
function blobValidators(file: unknown): Validators {
  if (typeof File === 'undefined' || !(file instanceof File)) return NoValidators;
  let v = fileValidators.get(file);
  if (!v) fileValidators.set(file, (v = timeValidators(file.lastModified)));
  return v;
}
/** Requests of one asset in flight at once. */
const Concurrency = 4;

export function wholeReader(manager: AssetManager, asset: Asset, options: RangeReadOptions): Task<AssetRangeReader> {
  return Task.create(`Open ${nameOf(asset)}`, async (ctx) => {
    const { credentials, redirect, referrerPolicy, signal, maxBytes } = options;
    const held = await manager
      .resolve(asset, 'binary', {
        shared: true,
        ...(credentials !== undefined ? { credentials } : {}),
        ...(redirect !== undefined ? { redirect } : {}),
        ...(referrerPolicy !== undefined ? { referrerPolicy } : {}),
        ...(signal !== undefined ? { signal } : {}),
        ...(maxBytes !== undefined ? { maxBytes } : {}),
      })
      .runInContext(ctx);
    // `resolve` keeps no headers: no validators, the consumer compares the size alone
    return bytesReader(held.data, nameOf(asset), NoValidators, held.dispose);
  });
}

const nameOf = (asset: Asset) => (asset.kind === 'url' ? asset.url : asset.name);

function abortedBy(signal: AbortSignal) {
  const { reason } = signal;
  return Task.Aborted(typeof reason === 'string' ? reason : reason instanceof Error ? reason.message : '');
}

/** `[a, b)` of a range clipped to `size`; a range that is not one (negative, not an integer) throws. */
function clip(r: AssetRange, size: number): [number, number] {
  if (!Number.isSafeInteger(r.offset) || !Number.isSafeInteger(r.length) || r.offset < 0 || r.length < 0)
    throw new RangeError(`not a byte range: ${r.offset} + ${r.length}`);
  const a = Math.min(r.offset, size);
  return [a, Math.min(size, r.offset + r.length)];
}

/** A reader of bytes held whole: every range a view of them. */
function bytesReader(bytes: Uint8Array, name: string, validators: Validators, release: () => void): AssetRangeReader {
  let disposed = false;
  return {
    size: bytes.length,
    validators,
    async read(ranges, signal) {
      if (signal?.aborted) throw abortedBy(signal);
      if (disposed) throw new AssetRangeError('the reader was disposed', name);
      return ranges.map((r) => {
        const [a, b] = clip(r, bytes.length);
        return bytes.subarray(a, b);
      });
    },
    dispose() {
      if (disposed) return;
      disposed = true;
      release();
    },
  };
}

/**
 * Work shared by readers: started once, each reader waits on it with its own signal; when every waiter has left, the
 * work is aborted (a page nobody wants is not fetched to the end) and, failed, it is not kept.
 */
class Shared<T> {
  readonly promise: Promise<T>;
  readonly controller = new AbortController();
  private waiters = 0;
  settled = false;

  constructor(start: (signal: AbortSignal) => Promise<T>) {
    this.promise = start(this.controller.signal);
    this.promise.then(
      () => (this.settled = true),
      () => (this.settled = true),
    );
  }

  /** The result, or the abort of `signal` as soon as it comes (leaving: the last to leave aborts the work). */
  join(signal: AbortSignal | undefined): Promise<T> {
    this.waiters++;
    return new Promise<T>((resolve, reject) => {
      let left = false;
      const leave = () => {
        if (left) return false;
        left = true;
        this.waiters--;
        signal?.removeEventListener('abort', onAbort);
        return true;
      };
      const onAbort = () => {
        if (!leave()) return;
        if (this.waiters === 0 && !this.settled) this.controller.abort(signal!.reason);
        reject(abortedBy(signal!));
      };
      if (signal?.aborted) return onAbort();
      signal?.addEventListener('abort', onAbort, { once: true });
      this.promise.then(
        (v) => {
          if (leave()) resolve(v);
        },
        (e) => {
          if (leave()) reject(e);
        },
      );
    });
  }
}

/** Where a store's pages come from: `[a, b)` of the asset, exactly those bytes. */
type FetchBytes = (a: number, b: number, signal: AbortSignal) => Promise<Uint8Array>;

/**
 * The pages of one asset (one key: a URL with its options, or a file), held by its readers. `whole` when the asset's
 * bytes are all held (a server that ignores `Range`, a file the manager holds the bytes of): ranges are its views.
 */
class PageStore {
  holders = 0;
  size = 0;
  /** Read once, at open (the first response, the file's time): the same object for every reader of the store. */
  validators = NoValidators;
  whole: Uint8Array | undefined;
  closed: Error | undefined;
  /** Least recently used first (a page read again moves to the end). */
  private readonly pages = new Map<number, Uint8Array>();
  private readonly pending = new Map<number, { run: Shared<Uint8Array>; first: number }>();
  private active = 0;
  private readonly queue: (() => void)[] = [];

  constructor(
    readonly name: string,
    readonly pageSize: number,
    readonly maxPages: number,
    readonly fetch: FetchBytes,
    private readonly onEmpty: () => void,
  ) {}

  /**
   * Keeps the pages of a run read from `first`. A page of a run of several is copied out of the run's buffer: a view
   * would hold the whole run while the page is cached, and `maxPages` would bound no memory.
   */
  keep(first: number, bytes: Uint8Array) {
    const ps = this.pageSize;
    const own = bytes.length <= ps && bytes.byteLength === bytes.buffer.byteLength;
    for (let i = 0, p = first; i * ps < bytes.length; i++, p++) {
      const page = bytes.subarray(i * ps, Math.min(bytes.length, (i + 1) * ps));
      this.put(p, own ? page : page.slice());
    }
  }

  private put(page: number, bytes: Uint8Array) {
    this.pages.delete(page);
    this.pages.set(page, bytes);
    while (this.pages.size > this.maxPages) this.pages.delete(this.pages.keys().next().value!);
  }

  private hit(page: number): Uint8Array | undefined {
    const bytes = this.pages.get(page);
    if (bytes) {
      this.pages.delete(page);
      this.pages.set(page, bytes);
    }
    return bytes;
  }

  /** A request slot (at most `Concurrency` at once), released by the returned function. */
  private async slot(signal: AbortSignal): Promise<() => void> {
    while (this.active >= Concurrency) {
      await new Promise<void>((resolve) => this.queue.push(resolve));
      if (signal.aborted) {
        // the wake-up was for a request that is gone: pass it on
        this.queue.shift()?.();
        throw abortedBy(signal);
      }
    }
    this.active++;
    return () => {
      this.active--;
      this.queue.shift()?.();
    };
  }

  /** A run of missing pages, fetched in one request; kept page by page when it arrives, forgotten when it fails. */
  private startRun(first: number, count: number): Shared<Uint8Array> {
    const ps = this.pageSize;
    const run = new Shared(async (signal) => {
      const release = await this.slot(signal);
      try {
        const a = first * ps;
        const b = Math.min(this.size, (first + count) * ps);
        const bytes = await this.fetch(a, b, signal);
        if (bytes.length !== b - a)
          throw new AssetRangeError(`${bytes.length} bytes for a range of ${b - a}`, this.name);
        return bytes;
      } finally {
        release();
      }
    });
    for (let p = first; p < first + count; p++) this.pending.set(p, { run, first });
    const forget = () => {
      for (let p = first; p < first + count; p++) if (this.pending.get(p)?.run === run) this.pending.delete(p);
    };
    run.promise.then((bytes) => {
      forget();
      if (!this.closed) this.keep(first, bytes);
    }, forget);
    return run;
  }

  async read(ranges: readonly AssetRange[], signal?: AbortSignal): Promise<Uint8Array[]> {
    if (signal?.aborted) throw abortedBy(signal);
    if (this.closed) throw this.closed;
    const spans = ranges.map((r) => clip(r, this.size));
    if (this.whole) {
      const whole = this.whole;
      return spans.map(([a, b]) => whole.subarray(a, b));
    }
    const ps = this.pageSize;
    // the pages this read needs: held ones taken now (a later eviction does not take them from this read)
    const got = new Map<number, Uint8Array>();
    const runs = new Map<Shared<Uint8Array>, number>();
    const missing: number[] = [];
    for (const [a, b] of spans) {
      if (a === b) continue;
      for (let p = Math.floor(a / ps); p <= Math.floor((b - 1) / ps); p++) {
        if (got.has(p)) continue;
        const held = this.hit(p);
        if (held) {
          got.set(p, held);
          continue;
        }
        const pending = this.pending.get(p);
        // a request its waiters left is stopping: not joined, the page is fetched again
        if (pending && !pending.run.controller.signal.aborted) runs.set(pending.run, pending.first);
        else if (!missing.includes(p)) missing.push(p);
      }
    }
    // adjacent missing pages are one request
    missing.sort((x, y) => x - y);
    for (let i = 0; i < missing.length; ) {
      let j = i + 1;
      while (j < missing.length && missing[j] === missing[j - 1] + 1) j++;
      runs.set(this.startRun(missing[i], j - i), missing[i]);
      i = j;
    }
    let arrived: (readonly [number, Uint8Array])[];
    try {
      arrived = await Promise.all([...runs].map(([run, first]) => run.join(signal).then((b) => [first, b] as const)));
    } catch (e) {
      // another reader's abort stopped a request this read joined (it had no other waiter then): not this read's
      // failure, read again (as an open that joined an abandoned open does)
      if (!signal?.aborted && !this.closed && [...runs.keys()].some((r) => r.controller.signal.aborted))
        return this.read(ranges, signal);
      throw e;
    }
    if (this.closed) throw this.closed;
    for (const [first, bytes] of arrived)
      for (let i = 0; i * ps < bytes.length; i++)
        got.set(first + i, bytes.subarray(i * ps, Math.min(bytes.length, (i + 1) * ps)));
    return spans.map(([a, b]) => {
      if (a === b) return new Uint8Array(0);
      const p = Math.floor(a / ps);
      if (Math.floor((b - 1) / ps) === p) return got.get(p)!.subarray(a - p * ps, b - p * ps);
      const out = new Uint8Array(b - a);
      for (let q = p; q * ps < b; q++) {
        const page = got.get(q)!;
        const from = Math.max(a, q * ps);
        const to = Math.min(b, (q + 1) * ps);
        out.set(page.subarray(from - q * ps, to - q * ps), from - a);
      }
      return out;
    });
  }

  /** Closes the store: pages let go, requests in flight stopped, later reads rejected with `why`. */
  close(why: Error) {
    if (this.closed) return;
    this.closed = why;
    this.pages.clear();
    this.whole = undefined;
    for (const { run } of this.pending.values()) if (!run.settled) run.controller.abort(why);
    this.pending.clear();
  }

  release() {
    this.holders--;
    if (this.holders > 0) return;
    this.close(new AssetRangeError('the reader was disposed', this.name));
    this.onEmpty();
  }
}

/** A reader holding one reference of a store. */
function storeReader(store: PageStore): AssetRangeReader {
  let disposed = false;
  return {
    size: store.size,
    validators: store.validators,
    read(ranges, signal) {
      if (disposed) return Promise.reject(new AssetRangeError('the reader was disposed', store.name));
      return store.read(ranges, signal);
    },
    dispose() {
      if (disposed) return;
      disposed = true;
      store.release();
    },
  };
}

/**
 * The bytes of a response body, at most `limit` (`over` is thrown past it, also on a declared length over it); a body
 * that breaks off throws what `failure` makes of its error.
 */
async function readBody(
  response: Response,
  limit: number,
  over: () => Error,
  failure: (e: unknown) => unknown,
): Promise<Uint8Array> {
  const declared = Number(response.headers.get('Content-Length') ?? Number.NaN);
  const encoded = (response.headers.get('Content-Encoding') ?? 'identity') !== 'identity';
  if (!encoded && Number.isSafeInteger(declared) && declared > limit) {
    await response.body?.cancel().catch(() => {});
    throw over();
  }
  const chunks: Uint8Array[] = [];
  let loaded = 0;
  const reader = response.body?.getReader();
  while (reader) {
    const next = await reader.read().catch((e) => {
      throw failure(e);
    });
    if (next.done) break;
    if (loaded + next.value.length > limit) {
      await reader.cancel().catch(() => {});
      throw over();
    }
    chunks.push(next.value);
    loaded += next.value.length;
  }
  if (chunks.length === 1) return chunks[0];
  const out = new Uint8Array(loaded);
  for (let i = 0, o = 0; i < chunks.length; o += chunks[i].length, i++) out.set(chunks[i], o);
  return out;
}

/** `bytes a-b/total` of a `Content-Range`, or undefined when it is not one with a total. */
function contentRange(header: string | null): { a: number; b: number; total: number } | undefined {
  const m = /^\s*bytes\s+(\d+)-(\d+)\/(\d+)\s*$/i.exec(header ?? '');
  if (!m) return undefined;
  const [a, b, total] = [Number(m[1]), Number(m[2]), Number(m[3])];
  return Number.isSafeInteger(total) && a <= b && b < total ? { a, b, total } : undefined;
}

type Net = Pick<RangeReadOptions, 'credentials' | 'redirect' | 'referrerPolicy' | 'maxBytes' | 'partition'>;

/**
 * Opens a URL's store over HTTP: the first page is the probe, which says the size and the validator (a strong `ETag`,
 * else `Last-Modified`), or that the server ignores `Range` (a 200: the body read once, under `maxBytes`, and held
 * whole), or that it hides `Content-Range` from a cross-origin reader (the asset then read whole the same way). Later
 * pages must be what was asked of the same asset: their total and validator are compared here. No `If-Range`: RFC 9110
 * forbids it with a weak validator, and it is not CORS-safelisted (a preflight a page); `Range` alone is (§10).
 */
function httpStore(asset: Asset.Url, net: Net, pageSize: number, maxPages: number, onEmpty: () => void) {
  const url = asset.url;
  let validator: { name: 'ETag' | 'Last-Modified'; value: string } | undefined;
  /** What a body that broke off fails with. */
  const failure = (signal: AbortSignal) => (e: unknown) => (signal.aborted ? e : networkError(e, url));
  const request = async (a: number, b: number | undefined, signal: AbortSignal) => {
    const headers: Record<string, string> = { ...asset.headers };
    if (b !== undefined) headers.Range = `bytes=${a}-${b - 1}`;
    const init: RequestInit = {
      signal,
      method: 'GET',
      headers,
      ...(net.credentials !== undefined ? { credentials: net.credentials } : {}),
      ...(net.redirect !== undefined ? { redirect: net.redirect } : {}),
      ...(net.referrerPolicy !== undefined ? { referrerPolicy: net.referrerPolicy } : {}),
    };
    // biome-ignore lint/style/noRestrictedGlobals: the default asset manager's own read, below the policy
    return fetch(url, init).catch((e) => {
      throw signal.aborted ? e : requestError(e, url, init);
    });
  };
  const fail = async (response: Response, why: string) => {
    await response.body?.cancel().catch(() => {});
    return new AssetRangeError(why, url);
  };
  const status = async (response: Response) => {
    await response.body?.cancel().catch(() => {});
    return new HttpStatusError(response.status, url);
  };
  const store = new PageStore(
    url,
    pageSize,
    maxPages,
    async (a, b, signal) => {
      const response = await request(a, b, signal);
      if (response.status === 200)
        throw await fail(response, 'the asset changed, or its server stopped serving ranges');
      if (response.status === 416) throw await fail(response, `a range in the asset refused (416): ${a}-${b - 1}`);
      if (response.status !== 206) throw await status(response);
      const range = contentRange(response.headers.get('Content-Range'));
      if (!range || range.a !== a || range.b !== b - 1)
        throw await fail(response, `Content-Range ${response.headers.get('Content-Range')} for bytes ${a}-${b - 1}`);
      if (range.total !== store.size)
        throw await fail(response, `the size changed from ${store.size} to ${range.total}`);
      if (validator && response.headers.get(validator.name) !== validator.value)
        throw await fail(response, `the ${validator.name} changed between pages`);
      return readBody(response, b - a, () => new AssetRangeError('a body longer than its range', url), failure(signal));
    },
    onEmpty,
  );
  /** The probe: page 0, or the whole asset from a server that ignores `Range`. */
  const probe = async (signal: AbortSignal) => {
    let response = await request(0, pageSize, signal);
    if (response.status === 206 && response.headers.get('Content-Range') === null) {
      // a cross-origin server that does not expose `Content-Range`: its ranges cannot be checked, so the asset is read
      // whole, once, under `maxBytes`
      await response.body?.cancel().catch(() => {});
      response = await request(0, undefined, signal);
      if (response.status !== 200) throw await status(response);
    }
    if (response.status === 200) {
      const limit = net.maxBytes ?? Number.POSITIVE_INFINITY;
      const bytes = await readBody(response, limit, () => new SizeLimitExceeded(limit, url), failure(signal));
      store.validators = httpValidators(response);
      store.size = bytes.length;
      store.whole = bytes;
      return;
    }
    if (response.status === 416) {
      // an empty asset has no byte 0: the only refusal of the first page that is not an error
      if (/^\s*bytes\s+\*\/0\s*$/i.test(response.headers.get('Content-Range') ?? '')) {
        await response.body?.cancel().catch(() => {});
        store.validators = httpValidators(response);
        store.whole = new Uint8Array(0);
        return;
      }
      throw await fail(response, 'the first page refused (416)');
    }
    if (response.status !== 206) throw await status(response);
    const range = contentRange(response.headers.get('Content-Range'));
    if (!range || range.a !== 0 || range.b !== Math.min(pageSize, range.total) - 1)
      throw await fail(response, `Content-Range ${response.headers.get('Content-Range')} for bytes 0-${pageSize - 1}`);
    if (net.maxBytes !== undefined && range.total > net.maxBytes) {
      await response.body?.cancel().catch(() => {});
      throw new SizeLimitExceeded(net.maxBytes, url);
    }
    store.size = range.total;
    store.validators = httpValidators(response);
    // a weak ETag (`W/"…"`) says the bytes may differ: no validator of bytes, so `Last-Modified` is compared instead
    const tag = response.headers.get('ETag');
    const etag = tag && !/^W\//.test(tag) ? tag : null;
    const modified = response.headers.get('Last-Modified');
    validator = etag
      ? { name: 'ETag', value: etag }
      : modified
        ? { name: 'Last-Modified', value: modified }
        : undefined;
    const bytes = await readBody(
      response,
      range.b + 1,
      () => new AssetRangeError('a body longer than its range', url),
      failure(signal),
    );
    if (bytes.length !== range.b + 1)
      throw new AssetRangeError(`${bytes.length} bytes for a range of ${range.b + 1}`, url);
    store.keep(0, bytes);
  };
  return { store, probe };
}

/** A `file://` URL in Node.js: `stat` for the size (checked against `maxBytes`), then reads at an offset. */
function nodeFileStore(asset: Asset.Url, net: Net, pageSize: number, maxPages: number, onEmpty: () => void) {
  const filename = fileUrlPath(asset.url);
  const fs = getFS();
  const call = <T>(f: (cb: (err: Error | null, v: T) => void) => void) =>
    new Promise<T>((resolve, reject) => f((err, v) => (err ? reject(err) : resolve(v))));
  const store = new PageStore(
    filename,
    pageSize,
    maxPages,
    async (a, b, signal) => {
      const fd = await call<number>((cb) => fs.open(filename, 'r', cb));
      try {
        const out = new Uint8Array(b - a);
        let at = 0;
        while (at < out.length) {
          const n = await call<number>((cb) => fs.read(fd, out, at, out.length - at, a + at, cb));
          if (n === 0) break;
          at += n;
        }
        if (signal.aborted) throw abortedBy(signal);
        return at === out.length ? out : out.subarray(0, at);
      } finally {
        await call<void>((cb) => fs.close(fd, (err) => cb(err, undefined)));
      }
    },
    onEmpty,
  );
  const probe = async (signal: AbortSignal) => {
    const { size, mtimeMs } = await call<{ size: number; mtimeMs?: number }>((cb) => fs.stat(filename, cb));
    if (signal.aborted) throw abortedBy(signal);
    if (net.maxBytes !== undefined && size > net.maxBytes) throw new SizeLimitExceeded(net.maxBytes, filename);
    store.size = size;
    store.validators = timeValidators(mtimeMs);
  };
  return { store, probe };
}

/** A file or a `Blob`: its bytes as the manager holds them, else `Blob.slice` per run (never a whole read). */
function fileStore(name: string, file: Blob, pageSize: number, maxPages: number, onEmpty: () => void) {
  const store = new PageStore(
    name,
    pageSize,
    maxPages,
    async (a, b, signal) => {
      const bytes = new Uint8Array(await file.slice(a, b).arrayBuffer());
      if (signal.aborted) throw abortedBy(signal);
      return bytes;
    },
    onEmpty,
  );
  store.size = file.size;
  store.validators = blobValidators(file);
  return store;
}

/** `DefaultAssetManager.openRequests` (§10): each request a `fetch` of its own, its body read for a 206 alone. */
export function httpRequests(
  asset: Asset.Url,
  net: Pick<Net, 'credentials' | 'redirect' | 'referrerPolicy'> = {},
): AssetRequests {
  const { url } = asset;
  return async ({ range, signal }) => {
    const init: RequestInit = {
      method: range ? 'GET' : 'HEAD',
      headers: {
        ...asset.headers,
        ...(range ? { Range: `bytes=${range.offset}-${range.offset + range.length - 1}` } : {}),
      },
      ...(signal ? { signal } : {}),
      ...(net.credentials !== undefined ? { credentials: net.credentials } : {}),
      ...(net.redirect !== undefined ? { redirect: net.redirect } : {}),
      ...(net.referrerPolicy !== undefined ? { referrerPolicy: net.referrerPolicy } : {}),
    };
    // biome-ignore lint/style/noRestrictedGlobals: the default asset manager's own read, below the policy
    const response = await fetch(url, init).catch((e) => {
      throw signal?.aborted ? e : requestError(e, url, init);
    });
    const { status, headers } = response;
    if (!range || status !== 206) {
      // (a server that ignores ranges sends the asset whole)
      await response.body?.cancel().catch(() => {});
      return { status, headers, bytes: new Uint8Array(0) };
    }
    const bytes = await readBody(
      response,
      range.length,
      () => new AssetRangeError('a body longer than its range', url),
      (e) => (signal?.aborted ? e : networkError(e, url)),
    );
    return { status, headers, bytes };
  };
}

/** What `defaultRanges` reads of its manager. */
interface RangeHost {
  readonly manager: AssetManager;
  /** A held file asset: its bytes in memory with the file they were read from (none for a download), or its file. */
  held(asset: Asset.File): { bytes?: Uint8Array; file?: Blob } | undefined;
  /** The URL cache's key of a read (`urlCacheKey`), undefined for one that is not cached (a body). */
  urlKey(asset: Asset.Url, net: Net): string | undefined;
}

/**
 * @internal `DefaultAssetManager`'s range reads (`openRange`): one page store a key, its readers counted; `clear` closes
 * them all (their reads reject). Not part of the public surface: `assets.ts` re-exports what is.
 */
export function defaultRanges(host: RangeHost) {
  const stores = new Map<string, { store: PageStore; ready: Shared<void> }>();

  function open(asset: Asset, options: RangeReadOptions = {}): Task<AssetRangeReader> {
    return Task.create(`Open ${nameOf(asset)}`, async () => {
      const { credentials, redirect, referrerPolicy, signal, maxBytes } = options;
      checkMaxBytes(maxBytes);
      const pageSize = options.pageSize ?? DefaultPageSize;
      const maxPages = options.maxPages ?? DefaultMaxPages;
      if (!(pageSize >= 4096 && pageSize <= 4 * 1024 * 1024 && (pageSize & (pageSize - 1)) === 0))
        throw new Error(`pageSize must be a power of two from 4 KiB to 4 MiB, not ${pageSize}`);
      if (!(Number.isSafeInteger(maxPages) && maxPages >= 1))
        throw new Error(`maxPages must be a whole number of pages, not ${maxPages}`);
      if (signal?.aborted) throw abortedBy(signal);
      const net: Net = {
        ...(options.partition !== undefined ? { partition: options.partition } : {}),
        ...(credentials !== undefined ? { credentials } : {}),
        ...(redirect !== undefined ? { redirect } : {}),
        ...(referrerPolicy !== undefined ? { referrerPolicy } : {}),
        ...(maxBytes !== undefined ? { maxBytes } : {}),
      };

      let key: string;
      let make: (onEmpty: () => void) => { store: PageStore; probe?: (signal: AbortSignal) => Promise<void> };
      if (asset.kind === 'url') {
        const urlKey = host.urlKey(asset, net);
        // a request with a body is not a resource of bytes to range over: read whole, as `resolve` reads it
        if (urlKey === undefined) return wholeReader(host.manager, asset, options).run();
        // (the bound too: a page store's first request answers for it)
        key = `${urlKey}|${maxBytes ?? ''}|${pageSize}|${maxPages}`;
        make =
          RUNNING_IN_NODEJS && asset.url.startsWith('file://')
            ? (onEmpty) => nodeFileStore(asset, net, pageSize, maxPages, onEmpty)
            : (onEmpty) => httpStore(asset, net, pageSize, maxPages, onEmpty);
      } else {
        const held = host.held(asset);
        if (held?.bytes) {
          const bytes = held.bytes;
          if (maxBytes !== undefined && bytes.length > maxBytes) throw new SizeLimitExceeded(maxBytes, asset.name);
          return bytesReader(bytes, asset.name, blobValidators(held.file), () => {});
        }
        const file = held?.file ?? asset.file;
        if (!(file instanceof Blob)) throw new Error(`Cannot resolve file asset '${asset.name}' (${asset.id})`);
        if (maxBytes !== undefined && file.size > maxBytes) throw new SizeLimitExceeded(maxBytes, asset.name);
        key = `file|${asset.id}|${pageSize}|${maxPages}`;
        make = (onEmpty) => ({ store: fileStore(asset.name, file, pageSize, maxPages, onEmpty) });
      }

      for (;;) {
        let entry = stores.get(key);
        if (!entry) {
          const made = make(() => {
            if (stores.get(key) === created) stores.delete(key);
          });
          const probe = made.probe;
          const created = { store: made.store, ready: new Shared(async (s) => (probe ? probe(s) : undefined)) };
          // a failed or abandoned open is not kept: the next open starts again
          created.ready.promise.catch(() => {
            if (stores.get(key) === created) stores.delete(key);
          });
          stores.set(key, created);
          entry = created;
        }
        const { store, ready } = entry;
        store.holders++;
        try {
          await ready.join(signal);
          if (store.closed) throw store.closed;
          return storeReader(store);
        } catch (e) {
          // the hold goes back: the last one closes the store (an open nobody waits for any more is stopped)
          store.release();
          // the open joined was abandoned by the openers before this one: not a failure of this one, open again
          if (!signal?.aborted && ready.controller.signal.aborted) continue;
          throw e;
        }
      }
    });
  }

  function clear() {
    for (const { store } of stores.values())
      store.close(new AssetRangeError('the asset manager was cleared', store.name));
    stores.clear();
  }

  return { open, clear };
}

/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

// The policy-checking asset manager (`_spec/README.md`, Security › Policy): the `assets` port's manager wrapped so
// that every URL read the engine's transforms make through `resolve` is judged by the origin of the command scope it
// runs in (none: `file`, the strictest), before the inner manager is asked. Files the person picked or dropped are
// theirs and pass. The plugin's own readers (Seq*'s `AssetReader`, archives) read through `policyReader`, on the same
// manager.

import { Asset, type AssetManager, SizeLimitExceeded } from '@molstar/core/util/assets';
import { type AssetReader, policyAssets } from '@molstar/core/util/assets-policy';
import type { AssetRangeReader, RangeReadOptions } from '@molstar/core/util/assets-range';
import { Task } from '@molstar/core/task';
import { type ReadOrigin, SecurityRefusal } from './codes.js';
import type { AssetPolicy, ReadGrant, ReadJudgement, ReadRefusal, ReadScope } from './policy.js';

/** The policy a manager judges by: `readPolicy`'s. */
export interface JudgingPolicy extends AssetPolicy {
  judge(location: string, scope: ReadScope): ReadJudgement;
}

/** The policy-checking manager: an `AssetManager` that judges every URL read, and answers `check` without reading. */
export interface PolicyAssetManager extends AssetManager {
  check(location: string, origin: ReadOrigin): { allowed: true } | ReadRefusal;
  /** The same manager with every read judged as `scope` (a load that knows who asked). */
  forScope(scope: ReadScope): AssetManager;
  /** The manager it wraps. */
  readonly inner: AssetManager;
}

export interface PolicyAssetManagerOptions {
  /** The scope of the command run that reads, from the runner; none: `file`. */
  scope?: () => ReadScope | undefined;
  /** Each refused read, before it rejects: the plugin turns it into an issue on its source. */
  onRefused?: (refusal: SecurityRefusal) => void;
}

const FileScope: ReadScope = { origin: 'file' };

/** The stricter of what the caller asked and what the policy grants. */
function mergedOptions(
  store: boolean | AssetManager.ResolveOptions | undefined,
  grant: ReadGrant,
  signal: AbortSignal,
): AssetManager.ResolveOptions {
  const given: AssetManager.ResolveOptions = typeof store === 'object' ? store : { store: store ?? true };
  return {
    ...given,
    credentials: grant.credentials,
    redirect: given.redirect === 'error' ? 'error' : grant.redirect,
    maxBytes: given.maxBytes !== undefined ? Math.min(given.maxBytes, grant.maxBytes) : grant.maxBytes,
    signal,
  };
}

const isSizeLimit = (e: unknown) =>
  e instanceof SizeLimitExceeded || (e as { name?: string } | undefined)?.name === 'SizeLimitExceeded';

/** `f` under the caller's signal and the grant's time: a read past it rejects `bound-exceeded`. */
async function bounded<T>(
  uri: string,
  grant: ReadGrant,
  signal: AbortSignal | undefined,
  f: (s: AbortSignal) => Promise<T>,
): Promise<T> {
  if (signal?.aborted) throw signal.reason ?? new Error('aborted');
  const stop = new AbortController();
  const onAbort = () => stop.abort(signal!.reason);
  signal?.addEventListener('abort', onAbort, { once: true });
  let timer: ReturnType<typeof setTimeout> | undefined;
  const late = new Promise<never>((_, reject) => {
    timer = setTimeout(() => {
      const r = new SecurityRefusal(
        'struct.security.bound-exceeded',
        `the read took longer than ${grant.timeoutMs} ms`,
        uri,
      );
      stop.abort(r);
      reject(r);
    }, grant.timeoutMs);
  });
  const work = f(stop.signal);
  try {
    return await Promise.race([work, late]);
  } catch (e) {
    if (isSizeLimit(e))
      throw new SecurityRefusal('struct.security.bound-exceeded', `larger than ${grant.maxBytes} bytes`, uri);
    throw e;
  } finally {
    clearTimeout(timer);
    signal?.removeEventListener('abort', onAbort);
    // a read that lost the race (a manager that ignores the signal) still finishes: its result is let go
    if (stop.signal.aborted)
      work.then(
        (w) => (w as { dispose?: () => void } | undefined)?.dispose?.(),
        () => {},
      );
  }
}

/** Wraps `inner` so every URL read is judged first (`options.scope` names who asked; none: `file`). */
export function policyAssetManager(
  inner: AssetManager,
  policy: JudgingPolicy,
  options: PolicyAssetManagerOptions = {},
): PolicyAssetManager {
  const refused = (j: ReadRefusal, uri: string) => {
    const r = new SecurityRefusal(j.code, j.reason, uri);
    options.onRefused?.(r);
    return r;
  };

  /** The asset to ask the inner manager for: the same one when its location did not change on resolving. */
  const target = (asset: Asset.Url, url: string): Asset.Url =>
    asset.url === url
      ? asset
      : Asset.Url(url, {
          ...(asset.body !== undefined ? { body: asset.body } : {}),
          ...(asset.title !== undefined ? { title: asset.title } : {}),
          ...(asset.headers !== undefined ? { headers: asset.headers } : {}),
        });

  function resolveIn<T extends Parameters<AssetManager['resolve']>[1]>(
    scope: () => ReadScope,
    asset: Asset,
    type: T,
    store?: boolean | AssetManager.ResolveOptions,
  ) {
    if (!Asset.isUrl(asset)) return inner.resolve(asset, type, store);
    return Task.create(`Read ${asset.url}`, async (ctx) => {
      const j = policy.judge(asset.url, scope());
      if (!j.allowed) throw refused(j, asset.url);
      const given = typeof store === 'object' ? store.signal : undefined;
      return bounded(asset.url, j, given, (signal) =>
        inner.resolve(target(asset, j.url), type, mergedOptions(store, j, signal)).runInContext(ctx),
      );
    });
  }

  function openRangeIn(scope: () => ReadScope, asset: Asset, o: RangeReadOptions = {}): Task<AssetRangeReader> {
    const open = inner.openRange!;
    if (!Asset.isUrl(asset)) return open(asset, o);
    return Task.create(`Open ${asset.url}`, async (ctx) => {
      const j = policy.judge(asset.url, scope());
      if (!j.allowed) throw refused(j, asset.url);
      const reader = await bounded(asset.url, j, o.signal, (signal) =>
        open(target(asset, j.url), { ...o, ...mergedOptions(undefined, j, signal), pageSize: o.pageSize }).runInContext(
          ctx,
        ),
      );
      if (reader.size > j.maxBytes) {
        reader.dispose();
        throw new SecurityRefusal('struct.security.bound-exceeded', `larger than ${j.maxBytes} bytes`, asset.url);
      }
      return reader;
    });
  }

  function view(scope: () => ReadScope): AssetManager {
    return {
      get assets() {
        return inner.assets;
      },
      tryFindUrl: (url, body, headers) => inner.tryFindUrl(url, body, headers),
      tryFindFilename: (name) => inner.tryFindFilename(name),
      set: (asset, file, o) => inner.set(asset, file, o),
      get: (asset) => inner.get(asset),
      delete: (asset) => inner.delete(asset),
      has: (asset) => inner.has(asset),
      resolve: (asset, type, store) => resolveIn(scope, asset, type, store),
      release: (asset) => inner.release(asset),
      decompresses: inner.decompresses,
      ...(inner.letGoOfBytes ? { letGoOfBytes: (asset: Asset) => inner.letGoOfBytes!(asset) } : {}),
      ...(inner.openRange ? { openRange: (asset: Asset, o?: RangeReadOptions) => openRangeIn(scope, asset, o) } : {}),
      clearTag: (tag) => inner.clearTag(tag),
      clear: () => inner.clear(),
      dispose: () => inner.dispose(),
    };
  }

  const fromRunner = () => options.scope?.() ?? FileScope;
  return Object.assign(view(fromRunner), {
    inner,
    check: (location: string, origin: ReadOrigin) => policy.check(location, origin),
    forScope: (scope: ReadScope) => view(() => scope),
  });
}

/**
 * A reader (text, bytes, ranges) on the policy-checking manager, judged as `scope`: what Seq*'s sources and the
 * archive reader use. Core's `policyAssets` adds the reader's shape; the location rules are the manager's (it is
 * given a policy that lets every location through to the manager's judgement).
 */
export function policyReader(manager: PolicyAssetManager, scope: ReadScope): AssetReader {
  // the manager judges; core's reader only shapes the read (any scheme, no host list, no size or time of its own)
  return policyAssets(manager.forScope(scope), {
    schemes: ['https:', 'http:', 'file:', 'blob:', 'data:'],
    relative: false,
    redirect: 'follow',
  });
}

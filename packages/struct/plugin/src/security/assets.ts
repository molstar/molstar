/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

// The policy-checking asset manager (`_spec/security.md`, Security › Policy): the `assets` port's manager wrapped so
// that every URL read the engine's transforms make through `resolve` is judged by the origin of the command scope it
// runs in (none: `file`, the strictest), before the inner manager is asked. Files the person picked or dropped are
// theirs and pass. The plugin's own readers (Seq*'s `AssetReader`, archives) read through `policyReader`, on the same
// manager.

import { Asset, type AssetManager } from '@molstar/core/util/assets';
import { type AssetReader, bounded, policyAssets } from '@molstar/core/util/assets-policy';
import type { AssetRangeReader, RangeReadOptions } from '@molstar/core/util/assets-range';
import { Task } from '@molstar/core/task';
import { isSecurityRefusal, type ReadOrigin, SecurityRefusal } from './codes.js';
import type { AssetPolicy, ReadGrant, ReadJudgement, ReadRefusal, ReadScope } from './policy.js';
import { redactLocation, redactText } from './text.js';

/** The policy a manager judges by: `readPolicy`'s. */
export interface JudgingPolicy extends AssetPolicy {
  judge(location: string, scope: ReadScope): ReadJudgement;
}

/** The policy-checking manager: an `AssetManager` that judges every URL read, and answers `check` without reading. */
export interface PolicyAssetManager extends AssetManager {
  check(location: string, origin: ReadOrigin): { allowed: true } | ReadRefusal;
  /** The same manager with every read judged as `scope` (a load that knows who asked). */
  forScope(scope: ReadScope): AssetManager;
  /**
   * The engine's own reads under `prefix` judged as `scope` (a streaming behavior's, by the origin it was set up with),
   * never by whichever run holds the lane; the latest binding of a prefix wins. Returns its removal.
   */
  bindScope(prefix: string, scope: ReadScope): () => void;
  /**
   * Why the latest read of `location` stopped at the policy's bound (its size or time), if it did: a read the engine's
   * transform ran fails without its reason (the state reverts the node), and the load that asked says it.
   */
  refusalOf(location: string): SecurityRefusal | undefined;
}

export interface PolicyAssetManagerOptions {
  /** The scope of the command run that reads, from the runner; none: `file`. */
  scope?: () => ReadScope | undefined;
  /** Each refused read, before it rejects: the plugin turns it into an issue on its source. */
  onRefused?: (refusal: SecurityRefusal) => void;
}

const FileScope: ReadScope = { origin: 'file' };

/** What of a read's options decides the response (the inner manager holds bytes by them). */
type Net = Pick<AssetManager.ResolveOptions, 'credentials' | 'redirect'>;

/** The stricter of what the caller asked and what the policy grants; a held asset's own net options when given. */
function mergedOptions(
  store: boolean | AssetManager.ResolveOptions | undefined,
  grant: ReadGrant,
  signal: AbortSignal,
  held?: Net,
): AssetManager.ResolveOptions {
  const given: AssetManager.ResolveOptions = typeof store === 'object' ? store : { store: store ?? true };
  return {
    ...given,
    credentials: held ? held.credentials : grant.credentials,
    redirect: held ? held.redirect : given.redirect === 'error' ? 'error' : grant.redirect,
    maxBytes: given.maxBytes !== undefined ? Math.min(given.maxBytes, grant.maxBytes) : grant.maxBytes,
    signal,
  };
}

/** A size bound in the person's words: `50 MB`, `1 GB`. */
function bytesWord(n: number): string {
  const units = ['bytes', 'KB', 'MB', 'GB', 'TB'];
  let i = 0;
  let v = n;
  while (v >= 1024 && i < units.length - 1) {
    v /= 1024;
    i++;
  }
  return `${Number(v.toFixed(1))} ${units[i]}`;
}

/** What a read past `maxBytes` says: the limit, in words (not "the limit"). */
const largerThan = (maxBytes: number) => `larger than the ${bytesWord(maxBytes)} this viewer reads`;

/** Core's refusals of a read in progress, coded: a refused redirect, else a size or time bound. */
const coded = (uri: string, grant: ReadGrant) => (why: string) =>
  new SecurityRefusal(
    /redirect/.test(why) ? 'struct.security.redirect-refused' : 'struct.security.bound-exceeded',
    why === 'larger than the limit' ? largerThan(grant.maxBytes) : why,
    uri,
  );

/** `f` under the caller's signal and the grant's time and size (core's `bounded`), its other errors redacted. */
async function within<T>(
  uri: string,
  grant: ReadGrant,
  signal: AbortSignal | undefined,
  f: (s: AbortSignal) => Promise<T>,
): Promise<T> {
  try {
    return await bounded(uri, signal, f, {
      timeoutMs: grant.timeoutMs,
      redirect: grant.redirect,
      refuse: coded(uri, grant),
    });
  } catch (e) {
    if (isSecurityRefusal(e) || Task.isAbort(e) || signal?.aborted) throw e;
    // the inner manager's messages name the location whole (a query's token): what the log shows is redacted
    const message = e instanceof Error ? e.message : String(e);
    throw new Error(redactText(message), { cause: e });
  }
}

/** Origins whose reads may not carry a request body or headers: a file must not make the opener POST. */
const PlainReads: ReadonlySet<string> = new Set(['url', 'file', 'link']);

/** Wraps `inner` so every URL read is judged first (`options.scope` names who asked; none: `file`). */
export function policyAssetManager(
  inner: AssetManager,
  policy: JudgingPolicy,
  options: PolicyAssetManagerOptions = {},
): PolicyAssetManager {
  const refused = (j: Pick<ReadRefusal, 'code' | 'reason'>, uri: string) => {
    const r = new SecurityRefusal(j.code, j.reason, uri);
    options.onRefused?.(r);
    return r;
  };
  /** Why each URL's latest read stopped at a bound (the latest few: a load asks right after its read failed). */
  const stopped = new Map<string, SecurityRefusal>();
  /** The key of a location: the URL as the parser writes it (a load and the manager name one URL alike). */
  const keyOf = (location: string) => {
    try {
      return new URL(location).href;
    } catch {
      return location;
    }
  };
  const stoppedAt = (location: string, e: unknown) => {
    if (!isSecurityRefusal(e) || e.code !== 'struct.security.bound-exceeded') return;
    const url = keyOf(location);
    stopped.delete(url);
    stopped.set(url, e);
    if (stopped.size > 16) stopped.delete(stopped.keys().next().value!);
  };
  /** The net options each held asset was read with: a held asset is judged by origin, served by its own read. */
  const heldNet = new Map<string, Net>();

  /** The asset to ask the inner manager for: the same one when its location did not change on resolving. */
  const target = (asset: Asset.Url, url: string): Asset.Url =>
    asset.url === url
      ? asset
      : Asset.Url(url, {
          ...(asset.body !== undefined ? { body: asset.body } : {}),
          ...(asset.title !== undefined ? { title: asset.title } : {}),
          ...(asset.headers !== undefined ? { headers: asset.headers } : {}),
        });

  /** The policy's judgement, then the request's shape: no body or headers from a file, a URL parameter or a link. */
  function judge(asset: Asset.Url, scope: ReadScope): ReadGrant {
    const j = policy.judge(asset.url, scope);
    if (!j.allowed) throw refused(j, asset.url);
    const shaped = asset.body !== undefined || (asset.headers !== undefined && Object.keys(asset.headers).length > 0);
    if (shaped && PlainReads.has(scope.origin))
      throw refused(
        {
          code: 'struct.security.location-refused',
          reason: `a request with a body or headers from origin ${scope.origin}`,
        },
        asset.url,
      );
    return j;
  }

  /** The held asset's own net options, while the inner manager holds it. */
  function held(asset: Asset.Url): Net | undefined {
    const n = heldNet.get(asset.id);
    if (n && !inner.has(asset)) heldNet.delete(asset.id);
    return n && inner.has(asset) ? n : undefined;
  }

  function resolveIn<T extends Parameters<AssetManager['resolve']>[1]>(
    scope: (url: string) => ReadScope,
    asset: Asset,
    type: T,
    store?: boolean | AssetManager.ResolveOptions,
  ) {
    if (!Asset.isUrl(asset)) return inner.resolve(asset, type, store);
    return Task.create(`Read ${redactLocation(asset.url)}`, async (ctx) => {
      // any later outcome of the URL (a success, another failure) replaces what an earlier read stopped at
      stopped.delete(keyOf(asset.url));
      const j = judge(asset, scope(asset.url));
      const given = typeof store === 'object' ? store.signal : undefined;
      const t = target(asset, j.url);
      const h = t === asset ? held(asset) : undefined;
      const result = await within(asset.url, j, given, (signal) => {
        const o = mergedOptions(store, j, signal, h);
        return inner.resolve(t, type, o).runInContext(ctx);
      }).catch((e) => {
        stoppedAt(asset.url, e);
        throw e;
      });
      const keeps = typeof store === 'object' ? store.store !== false : store !== false;
      if (t === asset && keeps && !h) {
        const o = mergedOptions(store, j, new AbortController().signal);
        heldNet.set(asset.id, { credentials: o.credentials, redirect: o.redirect });
      }
      return result;
    });
  }

  function openRangeIn(
    scope: (url: string) => ReadScope,
    asset: Asset,
    o: RangeReadOptions = {},
  ): Task<AssetRangeReader> {
    const open = inner.openRange!;
    if (!Asset.isUrl(asset)) return open(asset, o);
    return Task.create(`Open ${redactLocation(asset.url)}`, async (ctx) => {
      const j = judge(asset, scope(asset.url));
      const reader = await within(asset.url, j, o.signal, (signal) =>
        open(target(asset, j.url), { ...o, ...mergedOptions(undefined, j, signal), pageSize: o.pageSize }).runInContext(
          ctx,
        ),
      );
      if (reader.size > j.maxBytes) {
        reader.dispose();
        throw new SecurityRefusal('struct.security.bound-exceeded', largerThan(j.maxBytes), asset.url);
      }
      return reader;
    });
  }

  function view(scope: (url: string) => ReadScope): AssetManager {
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

  // the engine's reads by prefix: bound to the origin that set them up (`bindScope`), else the running command's
  const bindings: { prefix: string; scope: ReadScope }[] = [];
  const fromRunner = (url: string): ReadScope => {
    for (let i = bindings.length - 1; i >= 0; i--) if (url.startsWith(bindings[i].prefix)) return bindings[i].scope;
    return options.scope?.() ?? FileScope;
  };
  return Object.assign(view(fromRunner), {
    check: (location: string, origin: ReadOrigin) => policy.check(location, origin),
    refusalOf: (location: string) => stopped.get(keyOf(location)),
    forScope: (scope: ReadScope) => view(() => scope),
    bindScope: (prefix: string, scope: ReadScope) => {
      const binding = { prefix, scope };
      bindings.push(binding);
      return () => {
        const i = bindings.indexOf(binding);
        if (i >= 0) bindings.splice(i, 1);
      };
    },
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

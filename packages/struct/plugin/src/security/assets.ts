/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

// The policy-checking asset manager (`_spec/security.md`, Security › Policy): the `assets` port's manager wrapped so
// that every URL read the engine's transforms make through `resolve` is judged by the origin of the command scope it
// runs in (none: what a run let the same cell read, else `file`, the strictest), before the inner manager is asked, and
// ends with the run that made it. Files the person picked or dropped are
// theirs and pass. The plugin's own readers (Seq*'s `AssetReader`, archives) read through `policyReader`, on the same
// manager.

import { locationName } from '@molstar/core/util/location-name';
import type { StateObjectCell } from '@molstar/core/state';
import { Asset, type AssetManager } from '@molstar/core/util/assets';
import { type AssetReader, bounded, policyAssets } from '@molstar/core/util/assets-policy';
import type { AssetRangeReader, AssetRequests, RangeReadOptions } from '@molstar/core/util/assets-range';
import { Task } from '@molstar/core/task';
import type { CanvasOwner } from './canvas-owner.js';
import { isSecurityRefusal, type ReadOrigin, SecurityRefusal } from './codes.js';
import { type HeldRead, type ReadGrants, type ReadKind, readKeyOf } from './grants.js';
import type { AssetPolicy, ReadGrant, ReadJudgement, ReadRefusal, ReadScope } from './policy.js';
import { bytesWord, redactText } from './text.js';

/** The policy a manager judges by: `readPolicy`'s. */
export interface JudgingPolicy extends AssetPolicy {
  judge(location: string, scope: ReadScope): ReadJudgement;
}

/** The policy-checking manager: an `AssetManager` that judges every URL read, and answers `check` without reading. */
export interface PolicyAssetManager extends AssetManager {
  check(location: string, origin: ReadOrigin): { allowed: true } | ReadRefusal;
  /**
   * The same manager with every read judged as `scope` (a load that knows who asked). It ends at the signal it is given
   * and the plugin's stop, never at a run's: a caller may share it between runs.
   */
  forScope(scope: ReadScope): AssetManager;
  /** The same manager as a canvas reads the images of its background: each as who named it (Security › The canvas's images). */
  forCanvas(): AssetManager;
  /**
   * The engine's own reads under `prefix` judged as `scope` (a streaming behavior's, by the origin it was set up with),
   * never by whichever run holds the lane; the latest binding of a prefix wins. `holds`, asked at each read: false, and
   * the read is judged as if it were not bound. Returns its removal.
   */
  bindScope(prefix: string, scope: ReadScope, holds?: () => boolean): () => void;
  /**
   * `work`, with a read of a URL in `failed` failing for its reason and not asked again: the caller just read it (a
   * document's files, before its run). Still judged first.
   */
  withFailed<T>(failed: ReadonlyMap<string, Error>, work: () => Promise<T>): Promise<T>;
  /**
   * `work`, a document's writing, with the running command's scope for what the document says alone (`says`): any other
   * cell evaluated meanwhile reads by its own grants, else as a file (`@molstar/mvs` › load.md §7, Trust).
   */
  whileSaid<T>(says: (cell: StateObjectCell) => boolean, work: () => Promise<T>): Promise<T>;
  /**
   * Why the latest read of `location` stopped at the policy's bound (its size or time), if it did: a read the engine's
   * transform ran fails without its reason (the state reverts the node), and the load that asked says it.
   */
  refusalOf(location: string): SecurityRefusal | undefined;
}

/** The cell that reads. */
export type Reader = Pick<StateObjectCell, 'transform'>;

export interface PolicyAssetManagerOptions {
  /** The scope of the command run that reads, from the runner; none: `file`. */
  scope?: () => ReadScope | undefined;
  /**
   * What ends a read made now: the running command's stop and the plugin's; `bound`, the plugin's alone (a read under a
   * bound prefix or of a scope is no run's).
   */
  signals?: (bound: boolean) => readonly AbortSignal[];
  /** What cells were let read, and the cell evaluated now (`_spec/security.md`, Reads again). */
  grants?: { readonly of: ReadGrants; reader(): Reader | undefined };
  /**
   * What a cell reading again outside any run is given instead of asking the network (`_spec/security.md`, Reads again):
   * asked once the policy let the read through.
   */
  again?: (asset: Asset, key: string) => KeptAsset | undefined;
  /** Whose the images of the canvas are. */
  canvas?: CanvasOwner;
  /** Each refused read, before it rejects: the plugin turns it into an issue on its source. */
  onRefused?: (refusal: SecurityRefusal) => void;
}

/** An asset kept (`AssetManager.keep`). */
export type KeptAsset = AssetManager.Kept;

const FileScope: ReadScope = { origin: 'file' };

/** How a read is judged and what ends it; `granted`: told the asset once it was let through. */
interface Asked {
  readonly scope: ReadScope;
  readonly signals?: readonly AbortSignal[];
  readonly granted?: () => void;
  /** Told what a read is held as. */
  readonly read?: (read: HeldRead) => void;
  /** A cell reads again what it had (`PolicyAssetManagerOptions.again`). */
  readonly isAgain?: boolean;
}

/** What of a read decides its bytes: the stricter of what the caller asked and what the policy grants, and whose it is. */
const kindOf = (
  store: boolean | AssetManager.ResolveOptions | undefined,
  grant: ReadGrant,
  { origin }: ReadScope,
): ReadKind => ({
  credentials: grant.credentials,
  redirect: typeof store === 'object' && store.redirect === 'error' ? 'error' : grant.redirect,
  partition: origin,
});

/** The stricter of what the caller asked and what the policy grants. */
function mergedOptions(
  store: boolean | AssetManager.ResolveOptions | undefined,
  grant: ReadGrant,
  kind: ReadKind,
  signal: AbortSignal,
): AssetManager.ResolveOptions {
  const given: AssetManager.ResolveOptions = typeof store === 'object' ? store : { store: store ?? true };
  return {
    ...given,
    ...kind,
    ...(grant.referrerPolicy ? { referrerPolicy: grant.referrerPolicy } : {}),
    maxBytes: given.maxBytes !== undefined ? Math.min(given.maxBytes, grant.maxBytes) : grant.maxBytes,
    signal,
  };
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

/** The first of `signals` to abort, while `f` runs (listeners that go with it: a plugin's own signal lives long). */
async function anyOf<T>(signals: readonly AbortSignal[], f: (s: AbortSignal | undefined) => Promise<T>): Promise<T> {
  if (signals.length < 2) return f(signals[0]);
  const stop = new AbortController();
  const listeners = signals.map((s) => () => stop.abort(s.reason));
  signals.forEach((s, i) => (s.aborted ? listeners[i]() : s.addEventListener('abort', listeners[i], { once: true })));
  try {
    return await f(stop.signal);
  } finally {
    signals.forEach((s, i) => s.removeEventListener('abort', listeners[i]));
  }
}

/**
 * `f` under the signals that end the read and the grant's time and size (core's `bounded`), its other errors redacted.
 * An end by a signal rejects as aborted, core's way: nobody's failure.
 */
const within = <T>(
  uri: string,
  grant: ReadGrant,
  signals: readonly AbortSignal[],
  f: (s: AbortSignal) => Promise<T>,
): Promise<T> => anyOf(signals, (signal) => withinOne(uri, grant, signal, f));

async function withinOne<T>(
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
    if (Task.isAbort(e)) throw e;
    if (signal?.aborted) {
      const { reason } = signal;
      throw Task.Aborted(reason instanceof Error ? reason.message : typeof reason === 'string' ? reason : '');
    }
    if (isSecurityRefusal(e)) throw e;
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
  let failing: ReadonlyMap<string, Error> | undefined;
  /** The latest `whileSaid` first: they may overlap. */
  let saying: readonly { readonly says: (cell: StateObjectCell) => boolean }[] = [];
  /** How each asset held or on its way was read, by its id; none: its bytes were given (`set`), and are anybody's. */
  const readBy = new Map<string, { readonly key: string; readonly asset: Asset.Url; reading: number }>();
  const isLive = (asset: Asset.Url) => inner.has(asset) || !!readBy.get(asset.id)?.reading;

  /**
   * The asset a read by `key` goes to: `asset`, unless that is held by another kind of read; then the one held by this
   * kind, else one of its own. Counted as on its way until the returned function is called.
   */
  function ownOf(asset: Asset.Url, key: string): { t: Asset.Url; done(): void } {
    let t = asset;
    const known = readBy.get(asset.id);
    if (known && known.key !== key && isLive(asset))
      t =
        [...readBy.values()].find((r) => r.key === key && isLive(r.asset))?.asset ??
        Asset.Url(asset.url, { body: asset.body, title: asset.title, headers: asset.headers });
    const given = inner.has(t) && !readBy.has(t.id);
    if (given) return { t, done: () => {} };
    const live = readBy.get(t.id);
    const entry = live?.key === key ? live : { key, asset: t, reading: 0 };
    entry.reading++;
    readBy.set(t.id, entry);
    return {
      t,
      done: () => {
        entry.reading--;
        for (const [id, r] of readBy) if (!isLive(r.asset)) readBy.delete(id);
      },
    };
  }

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

  function resolveIn<T extends Parameters<AssetManager['resolve']>[1]>(
    ask: (asset: Asset.Url) => Asked,
    asset: Asset,
    type: T,
    store?: boolean | AssetManager.ResolveOptions,
  ) {
    if (!Asset.isUrl(asset)) {
      // a file is its cell's own: held again where nobody holds it
      const kept = inner.has(asset) ? undefined : options.again?.(asset, asset.id);
      if (!kept) return inner.resolve(asset, type, store);
      return Task.create(`Read ${asset.name}`, async (ctx) => {
        const drop = kept.holdAs(asset);
        try {
          return await inner.resolve(asset, type, store).runInContext(ctx);
        } finally {
          drop();
        }
      });
    }
    return Task.create(`Read ${locationName(asset.url)}`, async (ctx) => {
      // any later outcome of the URL (a success, another failure) replaces what an earlier read stopped at
      stopped.delete(keyOf(asset.url));
      const asked = ask(asset);
      const j = judge(asset, asked.scope);
      asked.granted?.();
      const known = failing?.get(asset.url);
      if (known) throw known;
      const given = typeof store === 'object' ? store.signal : undefined;
      const signals = [...(given ? [given] : []), ...(asked.signals ?? [])];
      const kind = kindOf(store, j, asked.scope);
      const key = readKeyOf(asset, kind);
      const { t, done } = ownOf(target(asset, j.url), key);
      const drop = asked.isAgain && !inner.has(t) ? options.again?.(asset, key)?.holdAs(t) : undefined;
      // (a caller's own smaller bound is the one named)
      const maxBytes = Math.min(j.maxBytes, (typeof store === 'object' ? store.maxBytes : undefined) ?? j.maxBytes);
      const result = await within(asset.url, { ...j, maxBytes }, signals, (signal) => {
        const o = mergedOptions(store, j, kind, signal);
        return inner.resolve(t, type, o).runInContext(ctx);
      })
        .catch((e) => {
          stoppedAt(asset.url, e);
          throw e;
        })
        .finally(() => {
          drop?.();
          done();
        });
      asked.read?.({ key, asset: t });
      return result;
    });
  }

  function openRangeIn(
    ask: (asset: Asset.Url) => Asked,
    asset: Asset,
    o: RangeReadOptions = {},
  ): Task<AssetRangeReader> {
    const open = inner.openRange!;
    if (!Asset.isUrl(asset)) return open(asset, o);
    return Task.create(`Open ${locationName(asset.url)}`, async (ctx) => {
      const asked = ask(asset);
      const j = judge(asset, asked.scope);
      asked.granted?.();
      const signals = [...(o.signal ? [o.signal] : []), ...(asked.signals ?? [])];
      const reader = await within(asset.url, j, signals, (signal) =>
        open(target(asset, j.url), {
          ...o,
          ...mergedOptions(undefined, j, kindOf(o, j, asked.scope), signal),
          pageSize: o.pageSize,
        }).runInContext(ctx),
      );
      if (reader.size > j.maxBytes) {
        reader.dispose();
        throw new SecurityRefusal('struct.security.bound-exceeded', largerThan(j.maxBytes), asset.url);
      }
      return reader;
    });
  }

  /**
   * Judged once, as it is opened; each request under the grant's time and size (a range of its own: a pack of many GB
   * is read a part at a time). The run that opened it ends its requests while it lasts: a tile read later is no run's.
   */
  function openRequestsIn(ask: (asset: Asset.Url) => Asked, asset: Asset.Url): AssetRequests {
    const asked = ask(asset);
    const j = judge(asset, asked.scope);
    asked.granted?.();
    const request = inner.openRequests!(target(asset, j.url), {
      credentials: j.credentials,
      redirect: j.redirect,
      ...(j.referrerPolicy ? { referrerPolicy: j.referrerPolicy } : {}),
    });
    return async (o) => {
      if (o.range && o.range.length > j.maxBytes)
        throw new SecurityRefusal('struct.security.bound-exceeded', largerThan(j.maxBytes), asset.url);
      const live = options.signals?.(false) ?? [];
      const signals = [...(o.signal ? [o.signal] : []), ...(asked.signals ?? []).filter((s) => live.includes(s))];
      return within(asset.url, j, signals, (signal) => request({ ...o, signal }));
    };
  }

  function view(ask: (asset: Asset.Url) => Asked): AssetManager {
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
      resolve: (asset, type, store) => resolveIn(ask, asset, type, store),
      release: (asset) => inner.release(asset),
      decompresses: inner.decompresses,
      ...(inner.keep ? { keep: (asset: Asset) => inner.keep!(asset) } : {}),
      ...(inner.letGoOfBytes ? { letGoOfBytes: (asset: Asset) => inner.letGoOfBytes!(asset) } : {}),
      ...(inner.openRange ? { openRange: (asset: Asset, o?: RangeReadOptions) => openRangeIn(ask, asset, o) } : {}),
      ...(inner.openRequests ? { openRequests: (asset: Asset.Url) => openRequestsIn(ask, asset) } : {}),
      clearTag: (tag) => inner.clearTag(tag),
      clear: () => inner.clear(),
      dispose: () => inner.dispose(),
    };
  }

  // the engine's reads by prefix: bound to the origin that set them up (`bindScope`), else the running command's, else
  // whom the cell read as before
  const bindings: { prefix: string; scope: ReadScope; holds?: () => boolean }[] = [];
  const fromRunner = (asset: Asset.Url): Asked => {
    for (let i = bindings.length - 1; i >= 0; i--)
      if (asset.url.startsWith(bindings[i].prefix) && (bindings[i].holds?.() ?? true))
        return { scope: bindings[i].scope, signals: options.signals?.(true) ?? [] };
    const signals = options.signals?.(false) ?? [];
    const cell = options.grants?.reader();
    const params = cell?.transform.params as object | undefined;
    const run = options.scope?.();
    const isSaid = !!cell && saying.length > 0 && saying[0].says(cell as StateObjectCell);
    // (a step being opened is read as its file, with the hosts that was allowed)
    const kept =
      cell && !isSaid && run?.origin !== 'file' ? options.grants!.of.keptOf(cell.transform.version) : undefined;
    const isOthers = !!cell && saying.length > 0 && !isSaid;
    const scope = isOthers || kept ? undefined : run;
    if (!scope) {
      const known = params && options.grants!.of.scopeOf(params, asset);
      const held = known ? undefined : kept && options.grants!.of.scopeOf(kept, asset);
      const isAgain = !run;
      const read = params && ((r: HeldRead) => options.grants!.of.readAs(params, asset, r));
      if (!held) return { scope: known ?? FileScope, signals, isAgain, ...(read ? { read } : {}) };
      return { scope: held, signals, isAgain, read, granted: () => options.grants!.of.record(params!, asset, held) };
    }
    if (!params) return { scope, signals };
    return {
      scope,
      signals,
      granted: () => options.grants!.of.record(params, asset, scope),
      read: (r) => options.grants!.of.readAs(params, asset, r),
    };
  };
  return Object.assign(view(fromRunner), {
    check: (location: string, origin: ReadOrigin) => policy.check(location, origin),
    async withFailed<T>(failed: ReadonlyMap<string, Error>, work: () => Promise<T>): Promise<T> {
      const before = failing;
      failing = failed;
      try {
        return await work();
      } finally {
        failing = before;
      }
    },
    async whileSaid<T>(says: (cell: StateObjectCell) => boolean, work: () => Promise<T>): Promise<T> {
      const own = { says };
      saying = [own, ...saying];
      try {
        return await work();
      } finally {
        saying = saying.filter((s) => s !== own);
      }
    },
    refusalOf: (location: string) => stopped.get(keyOf(location)),
    forScope: (scope: ReadScope) => view(() => ({ scope, signals: options.signals?.(true) ?? [] })),
    forCanvas: () =>
      view((asset) => ({
        scope: options.canvas?.readerOf(asset.url) ?? FileScope,
        signals: options.signals?.(true) ?? [],
      })),
    bindScope: (prefix: string, scope: ReadScope, holds?: () => boolean) => {
      const binding = { prefix, scope, ...(holds ? { holds } : {}) };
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

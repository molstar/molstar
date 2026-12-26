/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

// The engine's own reads through its asset manager (plugin › Security › Policy, the reads that bypass the manager):
// the engine's `fetch` (the density server's header, the EMDB and PDBe APIs, a state's snapshot) answered by
// `managers.asset.resolve`, so the read policy judges each as any other read. Routed by the security feature: in every
// composition, the engine never fetches unjudged.

import { locationName } from '@molstar/core/util/location-name';
import { Task } from '@molstar/core/task';
import { Asset, type AssetManager } from '@molstar/core/util/assets';
import type { DataType } from '@molstar/core/util/data-source';
import type { PluginContext } from '@molstar/engine/context';

type FetchParams = {
  url: string;
  type?: DataType;
  body?: string;
  headers?: [string, string][] | Record<string, string>;
  signal?: AbortSignal;
};

const headersOf = (h: FetchParams['headers']) => (Array.isArray(h) ? Object.fromEntries(h) : h);

/**
 * Routes `engine.fetch` through its asset manager, per plugin; returns what puts the engine's own back (only while the
 * routed one is still the engine's).
 */
export function routeEngineFetch(engine: PluginContext): () => void {
  const own = engine.fetch;
  const routed = fetchThrough(() => engine.managers.asset);
  (engine as { fetch: unknown }).fetch = routed;
  return () => {
    if ((engine as { fetch: unknown }).fetch === routed) (engine as { fetch: unknown }).fetch = own;
  };
}

/** The engine's `fetch` over an asset manager (a run's own beside the lane: judged by its scope). */
export function fetchThrough(assets: () => AssetManager) {
  return (params: FetchParams | string) => {
    const p: FetchParams = typeof params === 'string' ? { url: params, type: 'string' } : params;
    const type = p.type ?? 'string';
    return Task.create(`Read ${locationName(p.url)}`, async (ctx) => {
      const headers = headersOf(p.headers);
      const asset = Asset.Url(p.url, {
        ...(p.body !== undefined ? { body: p.body } : {}),
        ...(headers ? { headers } : {}),
      });
      // not kept: one answer, read now (a header, an API's JSON)
      const options = { store: false, ...(p.signal ? { signal: p.signal } : {}) };
      const read = await assets().resolve(asset, type, options).runInContext(ctx);
      try {
        return read.data;
      } finally {
        read.dispose();
      }
    });
  };
}

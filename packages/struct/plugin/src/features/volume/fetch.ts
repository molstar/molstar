/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

// The engine's own reads through its asset manager (plugin › Security › Policy, the reads that bypass the manager):
// the engine's `fetch` (the density server's header, the EMDB and PDBe APIs a map's level and an entry's maps are
// asked of) answered by `managers.asset.resolve`, so the read policy judges each as any other read. Why here: these are
// the volume feature's reads; the engine fetches directly otherwise.

import { Task } from '@molstar/core/task';
import { Asset } from '@molstar/core/util/assets';
import type { DataType } from '@molstar/core/util/data-source';
import type { PluginContext } from '@molstar/plugin/context';

type FetchParams = {
  url: string;
  type?: DataType;
  body?: string;
  headers?: [string, string][] | Record<string, string>;
};

const headersOf = (h: FetchParams['headers']) => (Array.isArray(h) ? Object.fromEntries(h) : h);

/** Routes `engine.fetch` through its asset manager; returns what puts the engine's own back. */
export function routeEngineFetch(engine: PluginContext): () => void {
  const own = engine.fetch;
  const routed = (params: FetchParams | string) => {
    const p: FetchParams = typeof params === 'string' ? { url: params, type: 'string' } : params;
    const type = p.type ?? 'string';
    return Task.create(`Read ${p.url}`, async (ctx) => {
      const headers = headersOf(p.headers);
      const asset = Asset.Url(p.url, {
        ...(p.body !== undefined ? { body: p.body } : {}),
        ...(headers ? { headers } : {}),
      });
      // not kept: one answer, read now (a header, an API's JSON)
      const read = await engine.managers.asset.resolve(asset, type, false).runInContext(ctx);
      try {
        return read.data;
      } finally {
        read.dispose();
      }
    });
  };
  (engine as { fetch: unknown }).fetch = routed;
  return () => {
    if ((engine as { fetch: unknown }).fetch === routed) (engine as { fetch: unknown }).fetch = own;
  };
}

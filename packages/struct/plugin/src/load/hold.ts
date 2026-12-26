/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

// The files a run reads before it waits for the lane (plugin › Loading › A load under way), held until it is over: a
// cell that reads one takes the held bytes. DOM-free.

import { Asset, type AssetManager } from '@molstar/core/util/assets';
import type { PluginContext } from '@molstar/engine/context';

export interface HeldFiles {
  /** Resolves once each is there or failed. */
  readonly done: Promise<void>;
  readonly isDone: boolean;
  /** Whether some were let go before they were there. */
  readonly isPartial: boolean;
  /** Why the ones that failed did: a cell that reads one now is told so, not sent to read it again. */
  readonly failed: ReadonlyMap<string, Error>;
  /** Ends the reads of all but `keep`, which go on for whoever else waits for them. */
  drop(keep: ReadonlySet<string>): void;
  dispose(): void;
}

export interface HoldOptions {
  /** The most one may have, the bound of the read that takes it. */
  readonly maxBytes?: number;
  /** Called as one fails. */
  onFailed?(url: string, error: Error): void;
}

/** Reads `urls` through `assets`, the run's own (its scope judges each), which holds each once. */
export function holdFiles(
  engine: PluginContext,
  assets: AssetManager,
  urls: ReadonlySet<string>,
  { maxBytes, onFailed }: HoldOptions = {},
): HeldFiles {
  const failed = new Map<string, Error>();
  const held: Asset.Wrapper[] = [];
  const stops = new Map<string, AbortController>();
  let disposed = false;
  let isPartial = false;
  const reads = [...urls].map(async (url) => {
    const stop = new AbortController();
    stops.set(url, stop);
    const how = { shared: true, signal: stop.signal, ...(maxBytes === undefined ? {} : { maxBytes }) };
    try {
      const w = await engine.runTask(assets.resolve(Asset.Url(url), 'binary', how));
      if (disposed) w.dispose();
      else held.push(w);
    } catch (e) {
      if (!stop.signal.aborted) {
        const error = e instanceof Error ? e : new Error(String(e));
        failed.set(url, error);
        onFailed?.(url, error);
      }
    }
    stops.delete(url);
  });
  const drop = (keep: ReadonlySet<string>) => {
    for (const [url, stop] of stops)
      if (!keep.has(url)) {
        isPartial = true;
        stop.abort();
      }
  };
  let isDone = false;
  return {
    done: Promise.all(reads).then(() => {
      isDone = true;
    }),
    get isDone() {
      return isDone;
    },
    get isPartial() {
      return isPartial;
    },
    failed,
    drop,
    dispose() {
      disposed = true;
      for (const w of held.splice(0)) w.dispose();
    },
  };
}

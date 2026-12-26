/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

// What each load reads before it waits for the lane (plugin › Loading › A load under way): its files, through the run's
// own assets, held until it is over. A read refused or failed is the load's failure, in its words.

import type { AssetManager } from '@molstar/core/util/assets';
import type { PreparedRun, StructRunOptions } from '../commands/types.js';
import { isCodedError } from '../reporting/errors.js';
import { type HeldFiles, holdFiles } from './hold.js';
import { indexedUrl, type LoadContext, isAtHand, readRefusal, unreadUrl } from './pipeline.js';
import { type LoadHost, loadContext, planEntry } from './runs.js';
import type { DownloadArgs, LoadEntryArgs, LoadTrajectoryArgs, LoadUrlArgs } from './types.js';

/** The run whose files are read: its own assets (its scope judges them), its stop. */
export interface AheadRun {
  readonly assets?: AssetManager;
  readonly signal: AbortSignal;
  readonly options: StructRunOptions;
}

/** Files held for a run, each read once; the first that fails stops the others. */
export class AheadFiles implements PreparedRun {
  readonly #lc: LoadContext;
  readonly #held: HeldFiles[] = [];
  readonly #stop = new AbortController();
  #isOver = false;

  constructor(lc: LoadContext) {
    this.#lc = lc;
  }

  /** `url` is held; else why not, thrown as the load says it. `what`: what it is called. */
  async read(url: string, what?: string, maxBytes?: number): Promise<void> {
    const { engine, config, options, signal } = this.#lc;
    const refused = readRefusal(config, options, url);
    if (refused) throw refused;
    signal.throwIfAborted();
    const held = holdFiles(engine, this.#lc.assets ?? engine.managers.asset, new Set([url]), {
      ...(maxBytes === undefined ? {} : { maxBytes }),
    });
    if (this.#isOver) held.dispose();
    this.#held.push(held);
    const stop = () => held.drop(new Set());
    const any = AbortSignal.any([signal, this.#stop.signal]);
    any.addEventListener('abort', stop, { once: true });
    if (any.aborted) stop();
    try {
      await held.done;
    } finally {
      any.removeEventListener('abort', stop);
    }
    any.throwIfAborted();
    const error = held.failed.get(url);
    if (error) throw unreadUrl(this.#lc, url, what, error);
  }

  /** Each of `works`, together; the first failure ends the rest and is thrown. */
  async all(works: readonly (() => Promise<void>)[]): Promise<this> {
    let first: { readonly error: unknown } | undefined;
    await Promise.all(
      works.map((work) =>
        work().catch((error) => {
          first ??= { error };
          this.#stop.abort();
        }),
      ),
    );
    if (!first) return this;
    this.dispose();
    throw first.error;
  }

  dispose(): void {
    this.#isOver = true;
    for (const h of this.#held.splice(0)) h.dispose();
  }
}

const contextOf = (h: LoadHost, { assets, signal, options }: AheadRun): LoadContext => ({
  ...loadContext(h, signal, options),
  ...(assets ? { assets } : {}),
});

/** An entry's file; an index's entry (AlphaFold DB) first its index, for the address. */
export async function entryAhead(h: LoadHost, args: LoadEntryArgs, run: AheadRun): Promise<PreparedRun | undefined> {
  const { todo, failure } = planEntry(h, args);
  if (!todo.length) return undefined;
  const lc = contextOf(h, run);
  const files = new AheadFiles(lc);
  return files.all(
    todo.map((t) => async () => {
      try {
        await files.read(t.url, t.index ? t.id : t.label);
        if (!t.index) return;
        const url = await indexedUrl(lc, t.url, t.index, t.id);
        if (args.copy || !isAtHand(h.ctx.engine, url)) await files.read(url, t.label);
      } catch (e) {
        throw isCodedError(e) ? failure(e, t.id) : e;
      }
    }),
  );
}

export async function urlAhead(
  h: LoadHost,
  { url, label, copy }: LoadUrlArgs,
  run: AheadRun,
): Promise<PreparedRun | undefined> {
  if (!copy && isAtHand(h.ctx.engine, url)) return undefined;
  return urlsAhead(h, [{ url, ...(label ? { what: label } : {}) }], run);
}

export const downloadAhead = (h: LoadHost, { url, label }: DownloadArgs, run: AheadRun) =>
  urlsAhead(h, [{ url, ...(label ? { what: label } : {}) }], run);

export function trajectoryAhead(h: LoadHost, args: LoadTrajectoryArgs, run: AheadRun) {
  const parts = [args.model, args.coordinates, args.box];
  return urlsAhead(
    h,
    parts.flatMap((p) => (p?.url ? [{ url: p.url }] : [])),
    run,
  );
}

/** Files by their addresses, held together. */
export async function urlsAhead(
  h: LoadHost,
  urls: readonly { readonly url: string; readonly what?: string; readonly maxBytes?: number }[],
  run: AheadRun,
): Promise<PreparedRun | undefined> {
  if (!urls.length) return undefined;
  const files = new AheadFiles(contextOf(h, run));
  return files.all(urls.map((u) => () => files.read(u.url, u.what, u.maxBytes)));
}

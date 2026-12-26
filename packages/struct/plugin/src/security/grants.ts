/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

// What a cell was let read, and as whom (`_spec/security.md`, Security › Reads again): an undo, a redo and a rollback
// evaluate cells outside any run, and a cell reads again there what a run let it read, nothing else.

import { StateObject, type StateObjectCell } from '@molstar/core/state';
import type { Asset, AssetManager } from '@molstar/core/util/assets';
import type { ReadScope } from './policy.js';

interface Grant {
  readonly scope: ReadScope;
  /** The hosts allowed then: none added since counts. */
  readonly hosts?: ReadonlySet<string>;
  /** What its latest read is held as, and by what (`readKeyOf`). */
  read?: HeldRead;
}

/** A read as it is held: another is the same one only by the same key. */
export interface HeldRead {
  readonly key: string;
  readonly asset: Asset.Url;
}

/** By what was asked for: the address, the body and the headers. */
type Grants = Map<string, Grant>;

/** What of a read decides its bytes besides the request: `partition`, whose policy it is. */
export type ReadKind = Required<Pick<AssetManager.ResolveOptions, 'credentials' | 'redirect' | 'partition'>>;

/** One file with another only by the same request, credentials, redirect rule and policy (`_spec/security.md`). */
export const readKeyOf = (a: Asset.Url, k: ReadKind) => `${k.credentials}|${k.redirect}|${k.partition}|${requestOf(a)}`;

const requestOf = (a: Asset.Url) => JSON.stringify([a.url, a.body ?? null, a.headers ?? null]);

export class ReadGrants {
  /**
   * By a transform's params: the same object as long as its cell comes back by the history, another as soon as anyone
   * edits it or a file says it. An address changed in place is not in it.
   */
  readonly #byParams = new WeakMap<object, Grants>();
  /** By what the reads made: params that made it over without reading (a renamed download) take its grants. */
  readonly #byObject = new WeakMap<object, Grants>();

  /** What the listed steps hold, by the transform's version (a step's transform is made again, params and all). */
  readonly #kept = new Map<string, object>();

  /** A step holds a transform: whoever shows it, it reads what `params` were let read, else as a file. */
  keep(version: string, params: object): void {
    this.#kept.set(version, params);
  }
  /** There is no step any more. */
  keepNone(): void {
    this.#kept.clear();
  }
  /** The params a step holds of this transform. */
  keptOf(version: string): object | undefined {
    return this.#kept.get(version);
  }

  /** `asset` was let read as `scope` for `params`: the first time counts. */
  record(params: object, asset: Asset.Url, scope: ReadScope): void {
    let of = this.#byParams.get(params);
    if (!of) this.#byParams.set(params, (of = new Map()));
    const request = requestOf(asset);
    if (!of.has(request))
      of.set(request, { scope, ...(scope.allowedHosts ? { hosts: new Set(scope.allowedHosts) } : {}) });
  }

  /** `params` read `asset`: held as `read`. */
  readAs(params: object, asset: Asset.Url, read: HeldRead): void {
    const g = this.#byParams.get(params)?.get(requestOf(asset));
    if (g) g.read = read;
  }

  /** What `params` read, as it is held. */
  readsOf(params: object): HeldRead[] {
    return [...(this.#byParams.get(params)?.values() ?? [])].flatMap((g) => g.read ?? []);
  }

  /** The addresses `params` was let read. */
  readBy(params: object): string[] {
    return [...(this.#byParams.get(params)?.keys() ?? [])].map((request) => JSON.parse(request)[0]);
  }

  /** Whom `params` was let read `asset` as; judged again by the caller. */
  scopeOf(params: object, asset: Asset.Url): ReadScope | undefined {
    const g = this.#byParams.get(params)?.get(requestOf(asset));
    if (!g?.hosts) return g?.scope;
    // allowed then and still
    return { ...g.scope, allowedHosts: new Set([...g.hosts].filter((h) => g.scope.allowedHosts?.has(h))) };
  }

  /** A cell was evaluated: the grants go with the object that stayed, to the params it has now. */
  evaluated(cell: StateObjectCell): void {
    const { params } = cell.transform;
    const { obj } = cell;
    // (what a failed `canFail` read makes is one object for all cells: it says nothing of who read)
    if (cell.status !== 'ok' || !obj || obj === StateObject.Null || !params) return;
    const made = this.#byObject.get(obj);
    let of = this.#byParams.get(params);
    if (made && made !== of) {
      if (!of) this.#byParams.set(params, (of = new Map()));
      for (const [request, grant] of made) if (!of.has(request)) of.set(request, grant);
    }
    if (of) this.#byObject.set(obj, of);
  }
}

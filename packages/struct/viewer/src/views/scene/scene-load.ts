/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

// A load's row as data (viewer › Scene › Tree, Loads). DOM-free.

import { derive, type ReadonlyState } from '@molstar/core/reactive';
import type { PendingLoad, StructPlugin } from '@molstar/struct-plugin';

/** The load, while it is told. */
export const loadOf = (plugin: Pick<StructPlugin, 'models'>, id: number): ReadonlyState<PendingLoad | undefined> =>
  derive(plugin.models.loads.state, (all) => all.find((l) => l.id === id));

/** A load's place among the rows; `ended`: it is over, and why its row still stands. */
export interface LoadPlace {
  readonly id: number;
  readonly label: string;
  readonly ended?: string;
}

/**
 * The loads' places (viewer › Scene › Tree, Loads): one that ended leaves its place while others load, a structure that
 * came takes one, and all left go with the last load.
 */
export class LoadPlaces {
  #places: readonly LoadPlace[] = [];
  #before: ReadonlyMap<number, PendingLoad> = new Map();

  get(id: number): LoadPlace | undefined {
    return this.#places.find((p) => p.id === id);
  }

  /** The places now, `came` structures come since. */
  next(loads: readonly PendingLoad[], came: number): readonly LoadPlace[] {
    const now = new Map(loads.map((l) => [l.id, l]));
    const isLoading = loads.some((l) => l.state !== 'failed');
    const had = new Set(this.#places.map((p) => p.id));
    const out = this.#places.map((p) =>
      p.ended !== undefined || now.has(p.id) ? p : { ...p, ended: endedWords(this.#before.get(p.id)) },
    );
    for (const { id, label } of loads) {
      if (had.has(id)) continue;
      // (asked for again: where it was)
      const at = out.findIndex((p) => p.ended !== undefined && p.label === label);
      out.splice(at < 0 ? out.length : at, at < 0 ? 0 : 1, { id, label });
    }
    this.#before = now;
    for (let n = came; n > 0; n--) {
      const landed = out.findIndex((p) => p.ended === Landed);
      const at = landed >= 0 ? landed : out.findIndex((p) => p.ended !== undefined);
      if (at < 0) break;
      out.splice(at, 1);
    }
    this.#places = isLoading ? out : out.filter((p) => p.ended === undefined);
    return this.#places;
  }
}

const Landed = 'loaded';
const endedWords = (load: PendingLoad | undefined): string =>
  load?.state === 'failed' ? 'dismissed' : load?.state === 'building' ? Landed : 'stopped';

/** What a load's row says beside its name: "loading", "stopping", "after 4V6X", or why it failed. */
export function loadFacts(load: PendingLoad | undefined): string {
  if (!load) return '';
  if (load.state === 'failed') return load.message ?? 'failed';
  if (load.state === 'stopping') return 'stopping…';
  return load.after ? `after ${load.after}` : 'loading';
}

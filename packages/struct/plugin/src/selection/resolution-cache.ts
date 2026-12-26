/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

import { StructureElement } from '@molstar/model/model/structure/structure/element';
import type { Structure } from '@molstar/model/model/structure/structure/structure';

const structureIds = new WeakMap<Structure, number>();
let nextStructureId = 0;
/** A structure version's id: its object (a switch makes a new one). */
function versionOf(s: Structure) {
  let id = structureIds.get(s);
  if (id === undefined) structureIds.set(s, (id = nextStructureId++));
  return id;
}

/** A structure's hash as a bundle's `structureHash` names it. */
export function structureHash(s: Structure): string {
  return String(s.hashCode);
}

/** Resolved atoms by structure and key, the least recently used dropped. */
export class ResolutionCache {
  /** Resolved atoms by structure and key: they go with the structure (Undo makes another), which nothing here holds. */
  readonly #cache = new WeakMap<Structure, Map<string, StructureElement.Loci>>();
  /** What is in it by `<key>@<structure version>`, least recently used first. */
  readonly #cachedKeys = new Map<string, { readonly of: WeakRef<Structure>; readonly key: string }>();

  /** The atoms kept for a structure's key; a hit is the most recently used again. */
  get(structure: Structure, own: string): StructureElement.Loci | undefined {
    const k = `${own}@${versionOf(structure)}`;
    const hit = this.#cache.get(structure)?.get(own);
    const known = this.#cachedKeys.get(k);
    if (hit && known) {
      this.#cachedKeys.delete(k);
      this.#cachedKeys.set(k, known);
      return hit;
    }
    return undefined;
  }

  /** Keeps a structure's atoms by a key; past `size` the oldest go. */
  keep(structure: Structure, own: string, loci: StructureElement.Loci, size: number): void {
    let byKey = this.#cache.get(structure);
    if (!byKey) this.#cache.set(structure, (byKey = new Map()));
    byKey.set(own, loci);
    this.#cachedKeys.set(`${own}@${versionOf(structure)}`, { of: new WeakRef(structure), key: own });
    if (this.#cachedKeys.size > size) {
      const [oldest, { of, key: gone }] = this.#cachedKeys.entries().next().value!;
      this.#cachedKeys.delete(oldest);
      const s = of.deref();
      if (s) this.#cache.get(s)?.delete(gone);
    }
  }

  /** How many resolved targets are kept (for tests and the measurements). */
  get size(): number {
    let n = 0;
    for (const { of } of this.#cachedKeys.values()) if (of.deref()) n++;
    return n;
  }
}

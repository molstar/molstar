/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

import { isState, type ReadonlyState, State } from '@molstar/core/reactive';

// Contributions that come and go (stage §3.2; the shell's points take the same shape): a point's list, each module's
// registration returning its undo.

/**
 * A contribution point's list: each `register` adds its items, in order, and returns its undo, which takes away exactly
 * the entries it added (once; again is nothing: the same item registered twice stays once for the other); the point
 * reads them as one reactive list (`items`). A module not loaded registers nothing, and its point draws nothing of it.
 */
export class Contributions<T> {
  /** One box an entry: an undo removes its own boxes, never another registration's of the same item. */
  #entries: readonly { readonly item: T }[] = [];
  readonly #list = new State<readonly T[]>([]);
  /** Every registration's items, in the order registered. */
  readonly items: ReadonlyState<readonly T[]> = this.#list;

  register(...items: T[]): () => void {
    const added = items.map((item) => ({ item }));
    this.#write([...this.#entries, ...added]);
    let done = false;
    return () => {
      if (done) return;
      done = true;
      this.#write(this.#entries.filter((e) => !added.includes(e)));
    };
  }

  #write(entries: readonly { readonly item: T }[]): void {
    this.#entries = entries;
    this.#list.set(entries.map((e) => e.item));
  }
}

/** A point's items: a list, a reactive list, or a `Contributions`' registrations. */
export type Items<T> = readonly T[] | ReadonlyState<readonly T[]> | Contributions<T>;

/** A point's items as one reactive list (none: an empty one). */
export function itemsOf<T>(v: Items<T> | undefined): ReadonlyState<readonly T[]> {
  if (v === undefined) return new State<readonly T[]>([]);
  if (v instanceof Contributions) return v.items;
  return isState(v) ? (v as ReadonlyState<readonly T[]>) : new State(v as readonly T[]);
}

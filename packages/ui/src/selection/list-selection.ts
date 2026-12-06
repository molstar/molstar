/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

// The grammar (selection §1): one selection the app owns, reached through a port; a `ListSelection` per list says what
// the person did to it. DOM-free.

import type { ReadonlyState } from '@molstar/core/reactive';

/** The app's selection, as a list sees it (selection §1): read, replaced whole, cleared. */
export interface SelectionPort<K> {
  readonly value: ReadonlyState<ReadonlySet<K>>;
  set(keys: readonly K[]): void;
  clear(): void;
}

export interface ListSelectionOptions<K> {
  port: SelectionPort<K>;
  /** The rows as shown, in order (a filter's hits): what Shift ranges over and Mod+A takes. */
  rows: () => readonly K[];
  /** A click's selection of one, when the app's differs (it picks a parent, it flies to it); else `set([key])`. */
  selectOne?: (key: K) => void;
}

/**
 * One list's gestures on the app's selection (selection §1): click, toggle (Mod), extend (Shift), all (Mod+A),
 * escape. Its only state is the anchor.
 */
export class ListSelection<K> {
  readonly #port: SelectionPort<K>;
  readonly #rows: () => readonly K[];
  readonly #selectOne: ((key: K) => void) | undefined;
  #anchor: K | undefined = undefined;

  constructor(options: ListSelectionOptions<K>) {
    this.#port = options.port;
    this.#rows = options.rows;
    this.#selectOne = options.selectOne;
  }

  /** Where the next Shift ranges from: the last row clicked or toggled; none at first and after `escape`. */
  get anchor(): K | undefined {
    return this.#anchor;
  }

  /** Selects `key` alone (or the app's `selectOne`); the anchor. */
  click(key: K): void {
    this.#anchor = key;
    if (this.#selectOne) this.#selectOne(key);
    else this.#port.set([key]);
  }

  /** Adds `key`, or removes it when a member; the anchor. */
  toggle(key: K): void {
    this.#anchor = key;
    const now = this.#port.value.value;
    const keys: K[] = [];
    for (const k of now) if (k !== key) keys.push(k);
    if (!now.has(key)) keys.push(key);
    this.#port.set(keys);
  }

  /**
   * The shown rows from the anchor to `key`, in the rows' order, the anchor kept: one `set`. No anchor, or one the
   * filter hides, makes it a click (selection §1).
   */
  extend(key: K): void {
    const rows = this.#rows();
    const a = this.#anchor === undefined ? -1 : rows.indexOf(this.#anchor);
    const b = a < 0 ? -1 : rows.indexOf(key);
    if (b < 0) {
      this.click(key);
      return;
    }
    this.#port.set(a <= b ? rows.slice(a, b + 1) : rows.slice(b, a + 1));
  }

  /** The shown rows. */
  all(): void {
    this.#port.set(this.#rows());
  }

  /** Clears the selection and the anchor; false when already empty, so Escape goes on to the next rung (keys K2). */
  escape(): boolean {
    this.#anchor = undefined;
    if (this.#port.value.value.size === 0) return false;
    this.#port.clear();
    return true;
  }
}

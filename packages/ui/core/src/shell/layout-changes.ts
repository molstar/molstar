/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

import { type ReadonlyState, reportUnhandledError } from '@molstar/core/reactive';
import type { ShellLayout } from './layout.js';
import type { LayoutBy, LayoutChange } from './shell-types.js';

/**
 * Who changes the layout, and who is told (shell §2, Who did it), a collaborator of `ShellModel`. An act is one change,
 * whatever it writes on its way: its listeners are told once, at its end, by whom it began.
 */
export class LayoutChanges {
  readonly #layout: ReadonlyState<ShellLayout>;
  readonly #listeners = new Set<(change: LayoutChange) => void>();
  #by: LayoutBy | undefined;
  /** What waits for the act's end, and the changes not told yet (a listener that writes adds one). */
  readonly #after: (() => void)[] = [];
  #telling = false;

  constructor(layout: ReadonlyState<ShellLayout>) {
    this.#layout = layout;
  }

  /** Who the act in flight is by; none: no act. */
  get by(): LayoutBy | undefined {
    return this.#by;
  }

  /** Runs `fn` as `by`'s act; inside another act it is part of that one. */
  as<T>(by: LayoutBy, fn: () => T): T {
    if (this.#by !== undefined) return fn();
    this.#by = by;
    const previous = this.#layout.value;
    try {
      return fn();
    } finally {
      this.#by = undefined;
      const layout = this.#layout.value;
      // a drag writes a layout a frame: with nobody to tell, nothing is made
      if (layout !== previous && this.#listeners.size)
        this.#after.push(() => this.#tell({ layout, previous, by }));
      if (this.#after.length) this.#flush();
    }
  }

  /** Runs `fn` once no act is in flight. */
  after(fn: () => void): void {
    this.#after.push(fn);
    if (this.#by === undefined) this.#flush();
  }

  on(fn: (change: LayoutChange) => void): () => void {
    const own = (c: LayoutChange) => fn(c);
    this.#listeners.add(own);
    return () => void this.#listeners.delete(own);
  }

  #tell(change: LayoutChange): void {
    for (const fn of [...this.#listeners]) {
      if (!this.#listeners.has(fn)) continue;
      try {
        fn(change);
      } catch (e) {
        reportUnhandledError(e);
      }
    }
  }

  /** What waits, in order: a listener's own write is told after every listener heard the change before it. */
  #flush(): void {
    if (this.#telling) return;
    this.#telling = true;
    try {
      while (this.#after.length) this.#after.shift()!();
    } finally {
      this.#telling = false;
    }
  }
}

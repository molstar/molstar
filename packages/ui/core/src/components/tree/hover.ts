/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

// A hovered row the app sets (tree §1): the list writes the row under the pointer, delegated (one listener a list),
// only when it changes, so a move over the same row writes nothing and allocates nothing (`_test/hover.quick.ts`).

import type { State } from '@molstar/core/reactive';

/** What a pointer event's target needs here: an element's `closest` and `getAttribute`. */
export interface HoverTarget {
  closest(selector: string): { getAttribute(name: string): string | null } | null;
}

const RowKey = '[data-tree-key]';

/** Writes the key of the row under the pointer into `hovered`, only when it changes. */
export class RowHover {
  readonly #hovered: State<string | undefined>;
  /** The key this list wrote last (none after a leave): what it may clear; another writer's hover is not its own. */
  #wrote: string | undefined = undefined;

  constructor(hovered: State<string | undefined>) {
    this.#hovered = hovered;
  }

  /** A pointer over `target` (a `pointerover`'s): the row it is in, none between rows. */
  over(target: HoverTarget | null): void {
    const row = target?.closest(RowKey);
    const key = row ? (row.getAttribute('data-tree-key') ?? undefined) : undefined;
    this.#wrote = key;
    if (key !== this.#hovered.value) this.#hovered.set(key);
  }

  /** The pointer left the list. */
  leave(): void {
    this.#wrote = undefined;
    if (this.#hovered.value !== undefined) this.#hovered.set(undefined);
  }

  /** The list goes (disposed with the pointer over a row): the hover it wrote, if still current, is cleared. */
  release(): void {
    const key = this.#wrote;
    this.#wrote = undefined;
    if (key !== undefined && this.#hovered.value === key) this.#hovered.set(undefined);
  }

  /** The rows changed (a filter, a fold): the hover it wrote is cleared when its row is no longer shown. */
  keepIf(shown: (key: string) => boolean): void {
    const key = this.#wrote;
    if (key !== undefined && this.#hovered.value === key && !shown(key)) this.release();
  }
}

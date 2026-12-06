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

  constructor(hovered: State<string | undefined>) {
    this.#hovered = hovered;
  }

  /** A pointer over `target` (a `pointerover`'s): the row it is in, none between rows. */
  over(target: HoverTarget | null): void {
    const row = target?.closest(RowKey);
    const key = row ? (row.getAttribute('data-tree-key') ?? undefined) : undefined;
    if (key !== this.#hovered.value) this.#hovered.set(key);
  }

  /** The pointer left the list. */
  leave(): void {
    if (this.#hovered.value !== undefined) this.#hovered.set(undefined);
  }
}

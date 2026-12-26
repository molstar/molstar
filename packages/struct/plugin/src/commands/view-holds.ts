/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

// The view before each open step (plugin › History): given back when the step is not kept.

import type { CheckpointLevels, ViewHold } from './checkpoint.js';

export class ViewHolds {
  /** The view before each step that is open (a run, a group, a gesture). */
  readonly #holds = new Set<readonly ViewHold[]>();
  readonly #levels: CheckpointLevels;

  constructor(levels: CheckpointLevels) {
    this.#levels = levels;
  }

  /** The view held before a step; the returned function ends that: `kept`, or given back (plugin › History). */
  hold(): (kept: boolean, isStep?: boolean) => void {
    const held = this.#levels.list.flatMap((l) => l.hold?.() ?? []);
    this.#holds.add(held);
    return (kept, isStep = true) => {
      if (!this.#holds.delete(held)) return;
      for (const back of held) {
        if (kept) back.drop?.(isStep);
        else back();
      }
    };
  }

  /**
   * `run`, a view run of the open step's own (a script's `select`): what it leaves of the view is the step's to give
   * back. One that finds somebody else's change leaves it theirs.
   */
  async ofStep<R>(effect: string | undefined, run: () => Promise<R>): Promise<R> {
    if (effect !== 'view') return run();
    const own = [...this.#holds].flatMap((held) => held.filter((h) => h.isOwn?.()));
    try {
      return await run();
    } finally {
      for (const h of own) h.keep?.();
    }
  }
}

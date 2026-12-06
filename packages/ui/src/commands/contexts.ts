/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

// Key contexts (commands §6.2): names the app turns on and off; a command's `context` makes its key work only while its
// context is active, the last entered first. DOM-free.

import { type ReadonlyState, State } from '@molstar/core/reactive';

const None: readonly string[] = [];

/** The active key contexts of a command manager (`manager.contexts`). */
export class KeyContexts {
  readonly #active = new State<readonly string[]>(None);
  /** How many times each active context was entered and not yet left. */
  readonly #counts = new Map<string, number>();

  /** The active contexts, the last entered first; a new list on each change. */
  get active(): ReadonlyState<readonly string[]> {
    return this.#active.asReadonly;
  }

  /**
   * Turns a context on; the returned function leaves it. Entered again while active it stays where it is and is active
   * once, until its last leave. Why counted: two parts of an app may enter one context, and one leaving must not end
   * it for the other.
   */
  enter(id: string): () => void {
    const n = this.#counts.get(id) ?? 0;
    this.#counts.set(id, n + 1);
    if (n === 0) this.#active.set([id, ...this.#active.value]);
    let left = false;
    return () => {
      if (left) return;
      left = true;
      const k = (this.#counts.get(id) ?? 1) - 1;
      if (k > 0) {
        this.#counts.set(id, k);
        return;
      }
      this.#counts.delete(id);
      this.#active.set(this.#active.value.filter((c) => c !== id));
    };
  }

  /** Is the context active? */
  isActive(id: string): boolean {
    return this.#counts.has(id);
  }
}

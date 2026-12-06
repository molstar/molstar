/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

import { derive, type ReadonlyState, State } from '@molstar/core/reactive';
import type { ViewRef } from './layout.js';

const None: ReadonlySet<ViewRef> = new Set();

/**
 * The views that changed out of sight (shell §3.2, a changed view's mark): marked by the app (`ShellModel.markChanged`),
 * cleared when the view shows; a view showing is never marked. Whether a view shows is its frames' to say (`ViewBodies`:
 * its body's activity), so a shell with no views drawn marks every view and clears none.
 */
export class ChangedViews {
  readonly #changed = new State<ReadonlySet<ViewRef>>(None);
  readonly #shown = new Set<ViewRef>();
  readonly #marked = new Map<ViewRef, ReadonlyState<boolean>>();

  /** The marked views. */
  get changed(): ReadonlyState<ReadonlySet<ViewRef>> {
    return this.#changed.asReadonly;
  }

  /** Whether `ref` is marked, as a state (one per ref, shared by its rail button and its tabs). */
  marked(ref: ViewRef): ReadonlyState<boolean> {
    let s = this.#marked.get(ref);
    if (!s) this.#marked.set(ref, (s = derive(this.#changed, (c) => c.has(ref))));
    return s;
  }

  /** Marks `ref`, unless it shows now or is marked already. */
  mark(ref: ViewRef): void {
    const c = this.#changed.value;
    if (this.#shown.has(ref) || c.has(ref)) return;
    this.#changed.set(new Set(c).add(ref));
  }

  /** Its frames say whether `ref`'s body shows now: shown, its mark clears. */
  shown(ref: ViewRef, shown: boolean): void {
    if (!shown) {
      this.#shown.delete(ref);
      return;
    }
    this.#shown.add(ref);
    const c = this.#changed.value;
    if (!c.has(ref)) return;
    const next = new Set(c);
    next.delete(ref);
    this.#changed.set(next);
  }
}

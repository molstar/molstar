/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

import { derive, listen, type ReadonlyState, State } from '@molstar/core/reactive';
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
  readonly #host: ChangedViewsHost;

  /**
   * Follows `sources` (what decides whether a view is still there: the layout, the registered views, the layers): a
   * mark whose view is no longer `here` is forgotten, so a view shown again later is not marked from before.
   */
  constructor(host: ChangedViewsHost) {
    this.#host = host;
    for (const source of host.sources) listen(source, () => this.#prune());
  }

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

  /** Whether any of `refs` is marked, as a state (a button standing for several views: a folded group's, More). */
  anyMarked(refs: ReadonlyState<readonly ViewRef[]> | readonly ViewRef[]): ReadonlyState<boolean> {
    if (Array.isArray(refs)) return derive(this.#changed, (c) => refs.some((r) => c.has(r)));
    return derive([this.#changed, refs as ReadonlyState<readonly ViewRef[]>], (c, rs) => rs.some((r) => c.has(r)));
  }

  /** Marks `ref`, unless it shows now, is marked already or is not there (an unknown view warned). */
  mark(ref: ViewRef): void {
    const c = this.#changed.value;
    if (this.#shown.has(ref) || c.has(ref)) return;
    if (!this.#host.known(ref)) {
      console.warn('markChanged: no view is registered under this ref; nothing is marked.', ref);
      return;
    }
    if (!this.#host.here(ref)) return;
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

  #prune(): void {
    const c = this.#changed.value;
    if (c.size === 0) return;
    let next: Set<ViewRef> | undefined;
    for (const ref of c) {
      if (this.#host.here(ref)) continue;
      (next ??= new Set(c)).delete(ref);
      this.#marked.delete(ref);
    }
    if (next) this.#changed.set(next);
  }
}

/** What `ChangedViews` asks of the shell: whether a ref is a registered view, and whether it is still there. */
export interface ChangedViewsHost {
  /** Registered (its view's id). */
  known(ref: ViewRef): boolean;
  /** Registered, and in the layout, a layer or a placement over the content. */
  here(ref: ViewRef): boolean;
  /** What `here` reads: a change of any, the marks are checked again. */
  readonly sources: readonly ReadonlyState<unknown>[];
}

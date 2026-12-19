/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

import { type ReadonlyState, State } from '@molstar/core/reactive';
import type { ViewRef } from './layout.js';

/**
 * A view's own state (shell §2), a collaborator of `ShellModel`: what an instance is about (`show`'s `subject`) and the
 * section a `show` asked for, one state of each a ref, made on demand and forgotten with the ref.
 */
export class ViewState {
  readonly #subjects = new Map<ViewRef, State<unknown>>();
  readonly #focus = new Map<ViewRef, State<string | undefined>>();

  subject(ref: ViewRef): ReadonlyState<unknown> {
    return this.subjectOf(ref).asReadonly;
  }

  focus(ref: ViewRef): ReadonlyState<string | undefined> {
    return this.focusOf(ref).asReadonly;
  }

  subjectOf(ref: ViewRef): State<unknown> {
    let s = this.#subjects.get(ref);
    if (!s) this.#subjects.set(ref, (s = new State<unknown>(undefined)));
    return s;
  }

  focusOf(ref: ViewRef): State<string | undefined> {
    let s = this.#focus.get(ref);
    if (!s) this.#focus.set(ref, (s = new State<string | undefined>(undefined, () => false)));
    return s;
  }

  /** What was kept of a view that left the layout and every layer: its subject and section focus (shell §2, close). */
  forget(ref: ViewRef): void {
    this.#subjects.delete(ref);
    this.#focus.delete(ref);
  }
}

/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

import { derive } from '@molstar/core/reactive';
import { effect, runInScope, type ViewScope } from '../dom/index.js';
import { findView, type ViewRef } from './layout.js';
import { type ShellModel, type ShellViewDef, type ViewPlacement } from './shell-model.js';
import { viewBody, viewContext } from './view-frame.js';
import { samePlaced } from './view-helpers.js';

// ---------------------------------------------------------------------------------------------------------------------
// View bodies: kept per view while it moves

/**
 * Each placed view's body (shell §3.1): made once, in a scope of its own, and handed to whichever frame shows the view
 * now (a group's, a window's, the sheet's); paused while no frame shows it, so a view keeps its state (a scroll, a
 * draft, a plot's zoom) when it is popped out, docked back or folded. Disposed when the view leaves the layout.
 */
export class ViewBodies {
  readonly #bodies = new Map<
    ViewRef,
    { el: HTMLElement; scope: ViewScope; owner: object | undefined; def: ShellViewDef }
  >();
  readonly #placements = new Map<ViewRef, ViewPlacement>();

  constructor(
    readonly shell: ShellModel,
    readonly owner: ViewScope,
    /** What the shell's frames show (its props): the ⋯ button, the rail's Hide; the shell's main area. */
    readonly ui: { readonly menuButton: boolean; readonly railToggle: boolean; readonly main: HTMLElement },
  ) {
    // A view that leaves the layout and every layer, or is unregistered: its body goes. Followed by what is placed,
    // registered and layered (compared, not keyed by a string: not every layout write, a drag's sizes, sweeps).
    effect(
      derive(
        [shell.layout, shell.views, shell.card, shell.page, shell.modal],
        (l, v, c, p, m) => ({ l, v, c: c?.ref, p: p?.ref, m: m?.ref }),
        (a, b) => a.v === b.v && a.c === b.c && a.p === b.p && a.m === b.m && samePlaced(a.l, b.l),
      ),
      () => this.#sweep(),
    );
  }

  /** The body of `ref`, now shown by `owner` (a frame): active, `placement` where it shows. */
  take(ref: ViewRef, owner: object, placement: ViewPlacement): HTMLElement | undefined {
    const def = this.shell.view(ref);
    if (!def) return undefined;
    this.#placements.set(ref, placement);
    let b = this.#bodies.get(ref);
    // Registered anew (an extension reloaded): the old body was rendered by the old definition.
    if (b && b.def !== def) {
      this.#drop(ref);
      b = undefined;
    }
    if (!b) {
      const scope = this.owner.child();
      const ctx = viewContext(this.shell, ref, () => this.#placements.get(ref) ?? placement);
      const el = runInScope(scope, () => viewBody(def, ctx));
      b = { el, scope, owner: undefined, def };
      this.#bodies.set(ref, b);
    }
    b.owner = owner;
    b.scope.setActive(true);
    return b.el;
  }

  /** The frame `owner` showing it is paused or resumed (a folded group, a hidden column): its body with it. */
  setActive(ref: ViewRef, owner: object, active: boolean): void {
    const b = this.#bodies.get(ref);
    if (b && b.owner === owner) b.scope.setActive(active);
  }

  /** `owner` no longer shows it: paused (unless another frame took it meanwhile), disposed when it left for good. */
  release(ref: ViewRef, owner: object): void {
    const b = this.#bodies.get(ref);
    if (!b || b.owner !== owner) return;
    b.owner = undefined;
    b.scope.setActive(false);
    b.el.remove();
    // The sweep that followed the change ran while this frame still held it.
    if (this.#gone(ref)) this.#drop(ref);
  }

  /** Whether `ref` left the layout and every layer, or is no longer registered (or registered anew). */
  #gone(ref: ViewRef): boolean {
    const b = this.#bodies.get(ref);
    if (b && this.shell.view(ref) !== b.def) return true;
    const layered = [this.shell.card.value, this.shell.page.value, this.shell.modal.value].some((x) => x?.ref === ref);
    return !layered && !findView(this.shell.layout.value, ref);
  }

  #drop(ref: ViewRef): void {
    const b = this.#bodies.get(ref);
    if (!b) return;
    b.scope.dispose();
    b.el.remove();
    this.#bodies.delete(ref);
    this.#placements.delete(ref);
  }

  #sweep(): void {
    for (const [ref, b] of [...this.#bodies]) {
      if (!b.owner && this.#gone(ref)) this.#drop(ref);
    }
  }

  dispose(): void {
    for (const b of this.#bodies.values()) b.scope.dispose();
    this.#bodies.clear();
  }
}

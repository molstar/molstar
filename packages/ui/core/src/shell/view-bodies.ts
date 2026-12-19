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
    {
      el: HTMLElement;
      scope: ViewScope;
      owner: object | undefined;
      /** What the owner does with the body's activity (its frame's and its fold's). */
      sync: (() => void) | undefined;
      /**
       * The frames the body was taken from while they live on (a paused group's: its fold keeps it from following the
       * layout, and its frame is not rebuilt when it shows what it showed before), each with the mark left in its
       * place, the latest last. The body goes back to the latest when its taker lets go.
       */
      displaced: Map<object, { mark: Comment; sync: (() => void) | undefined }>;
      def: ShellViewDef;
    }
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
        [
          shell.layout,
          shell.views,
          shell.card,
          shell.page,
          shell.modal,
          shell.placements.over,
          shell.placements.inPlace,
        ],
        (l, v, c, p, m, o, i) => ({ l, v, c: c?.ref, p: p?.ref, m: m?.ref, o, i }),
        (a, b) =>
          a.v === b.v &&
          a.c === b.c &&
          a.p === b.p &&
          a.m === b.m &&
          a.o === b.o &&
          a.i === b.i &&
          samePlaced(a.l, b.l),
      ),
      () => this.#sweep(),
    );
  }

  /**
   * The body of `ref`, now shown by `owner` (a frame): active, `placement` where it shows. `sync` is the frame's: it
   * sets the body's activity (`setActive`), called when the body comes back to a frame it was taken from.
   */
  take(ref: ViewRef, owner: object, placement: ViewPlacement, sync: () => void): HTMLElement | undefined {
    const def = this.shell.view(ref);
    if (!def) return undefined;
    this.#placements.set(ref, placement);
    let b = this.#bodies.get(ref);
    // Registered anew (an extension reloaded): the old body was rendered by the old definition.
    if (b && b.def !== def) {
      this.#drop(ref);
      b = undefined;
    }
    const made = !b;
    if (!b) {
      const scope = this.owner.child();
      const ctx = viewContext(this.shell, ref, () => this.#placements.get(ref) ?? placement);
      const el = runInScope(scope, () => viewBody(def, ctx));
      b = { el, scope, owner: undefined, sync: undefined, displaced: new Map(), def };
      this.#bodies.set(ref, b);
    }
    // The frame it is taken from stays in the DOM with a mark where the body was.
    if (b.owner && b.owner !== owner && b.el.parentNode) {
      const mark = document.createComment('');
      b.el.replaceWith(mark);
      b.displaced.set(b.owner, { mark, sync: b.sync });
    }
    b.displaced.get(owner)?.mark.remove();
    b.displaced.delete(owner);
    b.owner = owner;
    b.sync = sync;
    // Its activity the frame's at once (a frame in a paused group never shows it, even for a moment: shell §3.2, a mark).
    sync();
    // Whether it shows, told to the marks (shell §3.2): its activity, after the frame's first.
    if (made) b.scope.onActive((active) => this.#shown(ref, active));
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
    if (!b) return;
    if (b.owner !== owner) {
      b.displaced.get(owner)?.mark.remove();
      b.displaced.delete(owner);
      return;
    }
    b.owner = undefined;
    b.sync = undefined;
    b.scope.setActive(false);
    // Back to the latest frame it was taken from that is still there (a paused group's, not rebuilt: shell §3.1).
    for (const [from, d] of [...b.displaced].reverse()) {
      b.displaced.delete(from);
      if (!d.mark.isConnected) continue;
      d.mark.replaceWith(b.el);
      b.owner = from;
      b.sync = d.sync;
      d.sync?.();
      return;
    }
    b.el.remove();
    // The sweep that followed the change ran while this frame still held it.
    if (this.#gone(ref)) this.#drop(ref);
  }

  /** Whether `ref` left the layout, every layer and the `over` placement, or is no longer registered (or anew). */
  #gone(ref: ViewRef): boolean {
    const b = this.#bodies.get(ref);
    if (b && this.shell.view(ref) !== b.def) return true;
    const layered = [this.shell.card.value, this.shell.page.value, this.shell.modal.value].some((x) => x?.ref === ref);
    // over the content or in its place (shell §2.1, Placements): in no place of the layout, its body kept
    if (layered || this.shell.placements.holds(ref)) return false;
    return !findView(this.shell.layout.value, ref);
  }

  #drop(ref: ViewRef): void {
    const b = this.#bodies.get(ref);
    if (!b) return;
    b.scope.dispose();
    this.#shown(ref, false);
    b.el.remove();
    for (const d of b.displaced.values()) d.mark.remove();
    this.#bodies.delete(ref);
    this.#placements.delete(ref);
  }

  #sweep(): void {
    for (const [ref, b] of [...this.#bodies]) {
      if (!b.owner && this.#gone(ref)) this.#drop(ref);
    }
  }

  /** Whether `ref`'s body shows, told to the marks (shell §3.2). */
  #shown(ref: ViewRef, shown: boolean): void {
    this.shell.changedViews.shown(ref, shown);
  }

  dispose(): void {
    for (const [ref, b] of this.#bodies) {
      b.scope.dispose();
      this.#shown(ref, false);
    }
    this.#bodies.clear();
  }
}

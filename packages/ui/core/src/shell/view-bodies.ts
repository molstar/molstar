/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

import { derive } from '@molstar/core/reactive';
import { effect, runInScope, type ViewScope } from '../dom/index.js';
import { onceInserted } from '../dom/watch.js';
import { findView, type ViewRef } from './layout.js';
import { type ShellModel, type ShellViewDef, type ViewPlacement } from './shell-model.js';
import { chainBody, viewBody, viewContext } from './view-frame.js';
import { samePlaced } from './view-helpers.js';

/**
 * Where a body's parts were scrolled to: an element taken out of the document loses its scroll, so it is put back as the
 * body shows again; a part hidden in it (no box, no scroll) as it gets a box. Kept as they scroll (no walk of the body,
 * no layout read as it leaves).
 */
class Scrolls {
  readonly #at = new Map<Element, { readonly top: number; readonly left: number }>();
  #boxes: ResizeObserver | undefined;

  constructor(private readonly el: HTMLElement) {
    el.addEventListener(
      'scroll',
      ({ target }) => {
        if (!(target instanceof Element) || !target.isConnected) return;
        const { scrollTop: top, scrollLeft: left } = target;
        if (top || left) this.#at.set(target, { top, left });
        else this.#at.delete(target);
      },
      { capture: true, passive: true },
    );
  }

  /** Back in the document: at once, so what the view then scrolls to (a section it is opened at) stands. */
  restore(): void {
    if (!this.el.isConnected) return;
    for (const [e, { top, left }] of [...this.#at]) {
      if (!this.el.contains(e)) this.#at.delete(e);
      else if (!put(e, top, left)) this.#onceBoxed(e);
    }
  }

  #onceBoxed(e: Element): void {
    this.#boxes ??= new ResizeObserver((entries) => {
      for (const { target, contentRect } of entries) {
        if (!contentRect.width && !contentRect.height) continue;
        this.#boxes!.unobserve(target);
        const at = this.#at.get(target);
        // scrolled by its view meanwhile: that stands
        if (at && !target.scrollTop && !target.scrollLeft) put(target, at.top, at.left);
      }
    });
    this.#boxes.observe(e);
  }

  dispose(): void {
    this.#boxes?.disconnect();
  }
}

/** Scrolls `e` there; whether it is. */
function put(e: Element, top: number, left: number): boolean {
  if (e.scrollTop !== top) e.scrollTop = top;
  if (e.scrollLeft !== left) e.scrollLeft = left;
  return e.scrollTop === top && e.scrollLeft === left;
}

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
      scrolls: Scrolls;
      scope: ViewScope;
      owner: object | undefined;
      /** What the owner does with the body's activity (its frame's and its fold's). */
      sync: (() => void) | undefined;
      /**
       * The frames the body was taken from while they live on (a paused group's: its fold keeps it from following the
       * layout, and its frame is not rebuilt when it shows what it showed before), each with the mark left in its
       * place, the latest last. The body goes back to the latest when its taker lets go.
       */
      displaced: Map<object, { mark: Comment; sync: (() => void) | undefined; placement: ViewPlacement }>;
      /** Where its owner shows it. */
      placement: ViewPlacement;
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
    // A view that leaves the layout and every part, or is unregistered: its body goes. Followed by what is placed,
    // registered and drawn by a part (compared, not keyed by a string: not every layout write, a drag's sizes, sweeps).
    effect(
      derive(
        [shell.layout, shell.views, ...shell.drawnByParts],
        (l, v, ...drawn) => ({ l, v, drawn }),
        (a, b) => a.v === b.v && a.drawn.every((d, i) => d === b.drawn[i]) && samePlaced(a.l, b.l),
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
      b = {
        el,
        scrolls: new Scrolls(el),
        scope,
        owner: undefined,
        sync: undefined,
        displaced: new Map(),
        placement,
        def,
      };
      this.#bodies.set(ref, b);
    }
    // The frame it is taken from stays in the DOM with a mark where the body was.
    if (b.owner && b.owner !== owner && b.el.parentNode) {
      const mark = document.createComment('');
      b.el.replaceWith(mark);
      b.displaced.set(b.owner, { mark, sync: b.sync, placement: b.placement });
    }
    b.displaced.get(owner)?.mark.remove();
    b.displaced.delete(owner);
    b.owner = owner;
    b.sync = sync;
    b.placement = placement;
    chainBody(b.el, placement);
    // Its activity the frame's at once (a frame in a paused group never shows it, even for a moment: shell §3.2, a mark).
    sync();
    // Whether it shows, told to the marks (shell §3.2): its activity, after the frame's first.
    if (made) b.scope.onActive((active) => this.#shown(ref, active));
    else {
      const { scrolls } = b;
      onceInserted(() => scrolls.restore());
    }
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
      b.scrolls.restore();
      b.owner = from;
      b.sync = d.sync;
      b.placement = d.placement;
      chainBody(b.el, d.placement);
      d.sync?.();
      return;
    }
    b.el.remove();
    // The sweep that followed the change ran while this frame still held it.
    if (this.#gone(ref)) this.#drop(ref);
  }

  /** Whether `ref` left the layout and every part that drew it, or is no longer registered (or anew). */
  #gone(ref: ViewRef): boolean {
    const b = this.#bodies.get(ref);
    if (b && this.shell.view(ref) !== b.def) return true;
    // drawn outside the layout by a part (shell §2.2: a card, over the content): in no place of it, its body kept
    return !this.shell.partDraws(ref) && !findView(this.shell.layout.value, ref);
  }

  #drop(ref: ViewRef): void {
    const b = this.#bodies.get(ref);
    if (!b) return;
    b.scope.dispose();
    b.scrolls.dispose();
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
      b.scrolls.dispose();
      this.#shown(ref, false);
    }
    this.#bodies.clear();
  }
}

/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

// The focus around what comes and goes in the status line (status §2): a press that opens something elsewhere gives it
// the focus and gets it back; what goes with the focus in it hands it on.

import { deepActiveElement, DomHost, focusables, on, onCleanup } from '../dom/index.js';

/**
 * Gives the focus back to `el`, or to the first in it that takes it (a pill's button), for `LogModel.read` and
 * `StatusModel.showTask`: false when it is gone.
 */
export function focusBack(el: HTMLElement | null | undefined): () => boolean {
  return () => {
    if (!el?.isConnected) return false;
    for (const to of [el, focusables(el)[0]]) {
      to?.focus({ preventScroll: true });
      if (to && deepActiveElement(el.ownerDocument) === to) return true;
    }
    return false;
  };
}

/**
 * When `el` goes with the focus in it, `next` says what takes it (`was`: what had it), never the page's body; a focus
 * moved elsewhere already stays.
 */
export function keepFocus(
  el: HTMLElement,
  next: (was: HTMLElement | undefined) => HTMLElement | null | undefined,
): void {
  let held = false;
  let focused: HTMLElement | undefined;
  on<FocusEvent>(el, 'focusin', (e) => {
    held = true;
    focused = e.target as HTMLElement;
  });
  on<FocusEvent>(el, 'focusout', (e) => {
    if (e.relatedTarget instanceof Node) {
      if (!el.contains(e.relatedTarget)) held = false;
      return;
    }
    // to nothing: a press outside (its button still there) lets it go; a button removed under it does not
    const from = e.target as HTMLElement;
    DomHost.queueMicrotask(() => {
      if (from.isConnected && !el.contains(deepActiveElement(el.ownerDocument) ?? null)) held = false;
    });
  });
  onCleanup(() => {
    if (!held && !el.contains(deepActiveElement(el.ownerDocument) ?? null)) return;
    DomHost.queueMicrotask(() => {
      const active = deepActiveElement(el.ownerDocument);
      if (active && !el.contains(active)) return;
      next(focused)?.focus({ preventScroll: true });
    });
  });
}

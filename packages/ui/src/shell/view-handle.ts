/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

// A view's handle (shell §2.1, A view's handle): an element the app draws (a grip in a body, a chip on the line) that
// moves its view as one the shell frames. Only marks: the shell's drag listener (`dock-drag.tsx`) reads the mark, so a
// handle needs no shell and nothing of the drag's chunk; its name, its role and its keys are here, in the first load.

import type { ViewRef } from './layout.js';

/** The mark of a view's handle: its value the view's ref. */
export const ViewHandleAttr = 'data-msui-view-handle';

/** What takes the keys already (a handle on one keeps its own role and focus). */
const Focusable = 'button, a[href], input, select, textarea, [tabindex]';

/**
 * Makes `el` the handle of `ref` (shell §2.1, A view's handle): a drag from it past the slop starts the shell's drag of
 * the view; a press without a drag (a click, Enter or Space, Shift+F10) opens the view's places as a menu, unless the
 * element's press is its own (`data-own-press`: a toolbar button whose menu is the places already). An element that
 * takes no focus becomes a button in the tab order. Returns what undoes it.
 */
export function viewHandle(el: HTMLElement, ref: ViewRef): () => void {
  const set: string[] = [];
  const mark = (name: string, value: string) => {
    if (el.hasAttribute(name)) return;
    el.setAttribute(name, value);
    set.push(name);
  };
  el.setAttribute(ViewHandleAttr, ref);
  mark('aria-haspopup', 'menu');
  if (!el.matches(Focusable)) {
    mark('role', 'button');
    mark('tabindex', '0');
  }
  return () => {
    if (el.getAttribute(ViewHandleAttr) === ref) el.removeAttribute(ViewHandleAttr);
    for (const name of set) el.removeAttribute(name);
  };
}

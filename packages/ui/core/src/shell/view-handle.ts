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
  // no native button: a button's role, its place in the tab order and its keys (Enter and Space press it)
  const own = !el.matches(Focusable);
  const marks: [string, string][] = [
    [ViewHandleAttr, ref],
    ['aria-haspopup', 'menu'],
  ];
  if (own) marks.push(['role', 'button'], ['tabindex', '0']);
  const set = marks.filter(([name]) => name === ViewHandleAttr || !el.hasAttribute(name));
  for (const [name, value] of set) el.setAttribute(name, value);
  const keys = (e: KeyboardEvent) => {
    if (e.key === 'Enter' || e.key === ' ') {
      e.preventDefault();
      el.click();
    }
  };
  if (own) el.addEventListener('keydown', keys);
  return () => {
    for (const [name] of set) el.removeAttribute(name);
    el.removeEventListener('keydown', keys);
  };
}

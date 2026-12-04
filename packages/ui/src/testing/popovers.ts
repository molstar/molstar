/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

// jsdom has no popover API: a manual popover (`Floating`) stays `display: none`, and nothing in it takes the focus. The
// stand-in shows every popover that is not `hidden`, and leaves with the file: test files share a worker's document,
// and a style left behind showed the hidden popovers of the files after it (an empty tooltip, flagged by axe).

/** Shows jsdom's popovers that are not `hidden`; returns the removal (call it in `afterAll`). */
export function showPopovers(): () => void {
  const style = document.createElement('style');
  style.textContent = '[popover]:not([hidden]) { display: block !important; }';
  document.head.append(style);
  return () => style.remove();
}

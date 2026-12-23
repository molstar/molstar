/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

/**
 * Which way `el`'s text runs, as its sideways places are counted: 1 left to right, −1 right to left, where a scroller's
 * `scrollLeft` is 0 at its right edge and negative leftward. So `sign * scrollLeft` is the way scrolled from the start,
 * and `sign * dx` a move of the pointer towards the end.
 */
export function inlineSign(el: Element): 1 | -1 {
  return typeof getComputedStyle === 'function' && getComputedStyle(el).direction === 'rtl' ? -1 : 1;
}

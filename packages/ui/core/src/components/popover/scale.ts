/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

/**
 * The scale a transformed ancestor puts on `el` (a root shown scaled to fit a frame): its box's width over its layout
 * width. 1 where it has no box (not laid out), no scale (a translate only) or a scale within a thousandth of 1. A menu or
 * a popover opened from the root is drawn at it (styles §10, Menus under a scaled root).
 */
export function scaleOf(el: HTMLElement): number {
  const layout = el.offsetWidth;
  const box = el.getBoundingClientRect().width;
  const s = layout > 0 && box > 0 ? box / layout : 1;
  return Math.abs(s - 1) < 0.001 ? 1 : s;
}

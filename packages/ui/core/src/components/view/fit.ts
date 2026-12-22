/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

// A resize bar's double-click (shell §3.3, Splitters): the size at which a pane's content fits.

/**
 * The least size along `axis` at which nothing in `pane` is cut: the pane put at `least` for one layout read, then
 * `least` plus the most any element in it overflows along the axis (a scroll area's hidden rows, a label's cut text).
 * `setSize` writes a size (px) or, with undefined, puts back what it was. Undefined where nothing lays out (a pane with
 * no box: headless, hidden).
 */
export function fitSize(
  pane: HTMLElement,
  axis: 'width' | 'height',
  least: number,
  setSize: (px: number | undefined) => void,
): number | undefined {
  const box = pane.getBoundingClientRect();
  if (!(axis === 'width' ? box.width : box.height)) return undefined;
  setSize(least);
  try {
    let over = 0;
    for (const el of pane.querySelectorAll<HTMLElement>('*')) {
      const cut = axis === 'width' ? el.scrollWidth - el.clientWidth : el.scrollHeight - el.clientHeight;
      // an element with no box of its own (inline text, an svg's parts) says nothing
      if (cut > over && (axis === 'width' ? el.clientWidth : el.clientHeight) > 0) over = cut;
    }
    return Math.ceil(least + over);
  } finally {
    setSize(undefined);
  }
}

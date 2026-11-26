/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

import { observeResize, on, setStyle } from '../../dom/index.js';

/**
 * A row of equal choices as an even grid (styles §5, strips that wrap): the widest button's content (its first child,
 * at its own width) plus the button's side padding, written to `property` on `row`, whose CSS makes it the grid's
 * minimum column (`repeat(auto-fit, minmax(min(<it>, 100%), 1fr))`): every choice one width, as many on a line as fit,
 * a wrapped last line left on the columns, never stretched. Measured when the row is first laid out, at each resize after,
 * and when a font finishes loading (`document.fonts`' `loadingdone`: a late font widens the content, not the row); `then`
 * runs after each measure. Shared by `Choices` and `Segmented`.
 */
export function evenColumns(
  row: HTMLElement,
  buttons: readonly HTMLElement[],
  property: string,
  then?: (row: HTMLElement) => void,
): void {
  const measure = () => {
    let widest = 0;
    for (const b of buttons) {
      const content = b.firstElementChild as HTMLElement | null;
      if (!content) continue;
      const style = getComputedStyle(b);
      const pad = Number.parseFloat(style.paddingInlineStart) + Number.parseFloat(style.paddingInlineEnd);
      widest = Math.max(widest, Math.ceil(content.getBoundingClientRect().width + (pad || 0)));
    }
    if (widest > 0) setStyle(row, property, `${widest}px`);
    then?.(row);
  };
  observeResize(row, measure);
  const fonts = typeof document !== 'undefined' ? document.fonts : undefined;
  if (fonts) on(fonts, 'loadingdone', measure);
}

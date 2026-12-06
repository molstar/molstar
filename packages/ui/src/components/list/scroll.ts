/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

// A grouped list's scroll (list §2): `listWindow`'s lane (the scroll position once a frame, the view's height, the
// rest) over the list's own column of two heights (`ListLayout`): a scroll frame places the window and returns, a move
// past it is told (`onMove`). The whole of a scroll frame's work (list §4, `_test/grouped-list.quick.ts`).

import { State } from '@molstar/core/reactive';
import { bind } from '../../dom/index.js';
import { type ListWindow, listWindow, viewHeight } from '../virtual-list/list-window.js';
import type { ListLayout } from './list-layout.js';

/** `listWindow`'s own rows: none (its uniform window is not this list's: the column's heights differ). */
const NoItems = new State<readonly unknown[]>([]);

/** What `listScroll` follows and tells. */
export interface ListScrollOptions {
  readonly layout: ListLayout;
  /** Past what shows, kept made each way before the window moves (px). */
  readonly ahead: number;
  /** Told at each scroll frame, before the window is placed (a fold that plays ends). */
  onScroll?(): void;
  /** The window moved: lay it out. */
  onMove(): void;
}

/** The list's scroll lane: a `listWindow` whose frames, rests and resizes place the column's window (list §2). */
export function listScroll(o: ListScrollOptions): ListWindow {
  // Unset while `listWindow` binds (its first frame is told before it returns): nothing to place yet.
  let win: ListWindow | undefined;
  const place = (rest: boolean) => {
    if (win && o.layout.place(win.top.value, viewHeight(win.height.value), o.ahead, rest)) o.onMove();
  };
  win = listWindow({
    items: NoItems,
    onScroll: () => {
      o.onScroll?.();
      place(false);
    },
    onRest: () => place(true),
  });
  bind(win.height, () => place(true));
  return win;
}

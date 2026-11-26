/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

import { derive, type ReadonlyState } from '@molstar/core/reactive';
import { bind, setStyle } from '../dom/index.js';
import { DefaultColumnSize, rightColumn } from './layout.js';
import type { ShellModel, ShellViewDef } from './shell-model.js';

// A card's width (shell §3.6): the right column's, or its own (`cardWidth`) at least the column's and at most half the
// shell's measured width. Computed from the model, so it holds without a container query and headless.

/** The right column's width: the card's place (its default width). */
export function columnWidth(shell: ShellModel): ReadonlyState<number> {
  return derive(shell.layout, (l) => {
    const col = rightColumn(l);
    return col && l.rail && (col.kind === 'group' || col.kind === 'split')
      ? (col.size ?? DefaultColumnSize)
      : DefaultColumnSize;
  });
}

/** A card's own width: at least the column's, at most half the shell (unmeasured: its own). */
export function ownCardWidth(own: number, column: number, shellWidth: number): number {
  const most = shellWidth > 0 ? Math.floor(shellWidth / 2) : own;
  return Math.max(column, Math.min(own, most));
}

/** Writes a card's own width on its element while it shows (nothing for a card without one: the column's, by CSS). */
export function bindCardWidth(el: HTMLElement, shell: ShellModel, def: ShellViewDef, column: ReadonlyState<number>) {
  const own = def.cardWidth;
  if (!own) return;
  bind(
    derive([column, shell.width], (c, w) => ownCardWidth(own, c, w)),
    (px) => setStyle(el, 'width', `${px}px`),
  );
}

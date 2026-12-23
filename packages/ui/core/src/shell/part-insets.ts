/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

// What the parts along the content's edges take of it (shell §2.2): insets of its box, those that push it and those over it.

import type { Rect } from './layout.js';
import type { Insets } from './shell-types.js';

/** What a part takes of the content's box (`PartModel.insets`): `push`, the content ends there; `over`, it lies under. */
export interface PartInsets {
  readonly push: Insets;
  readonly over: Insets;
}

/** No inset. */
export const NoInsets: Insets = Object.freeze({ top: 0, right: 0, bottom: 0, left: 0 });

/** Nothing taken (the same object, so what is computed of it stays). */
export const NoPartInsets: PartInsets = Object.freeze({ push: NoInsets, over: NoInsets });

/** `r` less `i` from each edge, never negative; `r` itself when nothing is taken. */
export function insetRect(r: Rect, i: Insets): Rect {
  if (i === NoInsets || (!i.top && !i.right && !i.bottom && !i.left)) return r;
  const x = r.x + Math.min(i.left, r.width);
  const y = r.y + Math.min(i.top, r.height);
  return {
    x,
    y,
    width: Math.max(0, r.width - (x - r.x) - i.right),
    height: Math.max(0, r.height - (y - r.y) - i.bottom),
  };
}

/** Insets added edge by edge. */
export function sumInsets(...list: readonly Insets[]): Insets {
  let top = 0;
  let right = 0;
  let bottom = 0;
  let left = 0;
  for (const i of list) {
    top += i.top;
    right += i.right;
    bottom += i.bottom;
    left += i.left;
  }
  return top || right || bottom || left ? { top, right, bottom, left } : NoInsets;
}

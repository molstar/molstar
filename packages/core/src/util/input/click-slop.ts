/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

/**
 * How far a press may move before its release and still be a click, in screen px (it is how steady a hand is, whatever
 * scale the element is shown at): a mouse or pen, a single touch (the length of the path it moved), a tracked XR pointer
 * (on its screen projection). See `isClickMove` for the rule.
 */
export interface ClickSlop {
  readonly pointer: number;
  readonly touch: number;
  readonly xr: number;
}

/** Mol* 5.x's values. */
export const DefaultClickSlop: ClickSlop = { pointer: 4, touch: 4, xr: 20 };

export type ClickMoveKind = keyof ClickSlop;

/**
 * Whether a press that moved `distance` px before its release is a click: under the slop for a pointer and XR, at most
 * the slop for a touch, whose `distance` is the length of its path, not the straight line (Mol* 5.x's rule). The one
 * rule for the canvas's input and for a host's forwarded gestures.
 */
export function isClickMove<K extends ClickMoveKind>(
  kind: K,
  distance: number,
  slop: { readonly [k in K]: number },
): boolean {
  const max = slop[kind];
  return kind === 'touch' ? distance <= max : distance < max;
}

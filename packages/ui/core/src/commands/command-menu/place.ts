/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

// Where a centred menu sits (commands §5.1), pure: on the rect of what it commands (a stage), not the viewport nor the
// scrim's container; full width of it below its narrow width.

export interface MenuRect {
  readonly left: number;
  readonly top: number;
  readonly width: number;
  readonly height: number;
}

export interface CentreOptions {
  /** The menu's width when there is room (560). */
  readonly width?: number;
  /** Below this width of the target, the menu takes all of it (the target's own narrow rule). */
  readonly narrowBelow?: number;
  /** The gutter either side when wide (16). */
  readonly gutter?: number;
  /** How far down the target the menu starts, as a share of its height (0.12); none when narrow. */
  readonly topShare?: number;
}

/**
 * The menu's box in the scrim's coordinates: centred on `target`'s rect (both rects in the same, viewport, space); none
 * while the target has no size (not laid out).
 */
export function centreOn(
  scrim: MenuRect,
  target: MenuRect,
  o: CentreOptions = {},
): { left: number; top: number; width: number } | undefined {
  // not laid out yet (a rect read before layout): never placed from it
  if (target.width <= 0 || target.height <= 0) return undefined;
  const narrow = target.width < (o.narrowBelow ?? 0);
  const gutter = o.gutter ?? 16;
  const width = narrow ? target.width : Math.max(0, Math.min(o.width ?? 560, target.width - 2 * gutter));
  return {
    left: Math.round(target.left - scrim.left + (target.width - width) / 2),
    top: Math.round(target.top - scrim.top + (narrow ? 0 : target.height * (o.topShare ?? 0.12))),
    width: Math.round(width),
  };
}

/**
 * Places a centred menu once its target is laid out: reads the rects, applies the box, else tries again at the next
 * frame (`later`), at most `tries` times. Why: a rect read before layout is zero, and a menu placed from it sat at 0,0.
 */
export function placeWhenLaid(
  read: () => { readonly scrim: MenuRect; readonly target: MenuRect },
  apply: (box: { left: number; top: number; width: number }) => void,
  later: (retry: () => void) => void,
  o: CentreOptions = {},
  tries = 30,
): void {
  const { scrim, target } = read();
  const box = centreOn(scrim, target, o);
  if (box) apply(box);
  else if (tries > 0) later(() => placeWhenLaid(read, apply, later, o, tries - 1));
}

/** The fewest rows the list keeps, whatever else the menu holds (then what is below it scrolls). */
const FewestRows = 3;

/**
 * The most the list may be, px, so that its last row is whole (commands §5.1): as many rows as fit in what the menu may
 * be (`most`) beside its other parts (`others`), and the list's own padding.
 */
export function listRoom(most: number, others: number, row: number, padding: number): number {
  return Math.max(FewestRows, Math.floor((most - others - padding) / row)) * row + padding;
}

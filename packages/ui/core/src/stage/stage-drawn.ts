/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

// What the canvas itself draws at its bottom edge, and how far it goes up to be clear of the stage's bottom row (stage
// §2, What the canvas draws at the bottom).

/** A size on the canvas's bottom edge (px): in a corner, from the canvas's side; at the middle, centred. */
export interface DrawnSize {
  readonly width: number;
  readonly height: number;
}

/** What the canvas draws at its bottom edge (a camera's axes at the left, a scale line at the middle), by its place. */
export interface StageDrawn {
  readonly left?: DrawnSize;
  readonly middle?: DrawnSize;
  readonly right?: DrawnSize;
}

/** How far up (px) each of them goes. */
export interface DrawnRaise {
  readonly left: number;
  readonly middle: number;
  readonly right: number;
}

export const NoRaise: DrawnRaise = Object.freeze({ left: 0, middle: 0, right: 0 });

/** A part of the row: its sides from the canvas's left, its top and bottom up from the canvas's bottom edge (px). */
export interface RowBox {
  readonly left: number;
  readonly right: number;
  readonly bottom: number;
  readonly top: number;
  /** The status: it starts beside what is drawn at the left, never over it. */
  readonly status?: boolean;
}

/** The lowest place where nothing of the row lies over what is drawn from `left` to `right`, `height` high. */
function above(left: number, right: number, height: number, row: readonly RowBox[]): number {
  let at = 0;
  for (let moved = true; moved; ) {
    moved = false;
    for (const b of row)
      if (b.left < right && b.right > left && b.bottom < at + height && b.top > at) {
        at = Math.ceil(b.top);
        moved = true;
      }
  }
  return at;
}

/** How far up each thing drawn goes, `width` the canvas's (stage §2): 0 where the row leaves it alone. Pure. */
export function raiseDrawn(drawn: StageDrawn, width: number, row: readonly RowBox[]): DrawnRaise {
  const { left, middle, right } = drawn;
  const beside = row.filter((b) => !b.status);
  return {
    left: left ? above(0, left.width, left.height, beside) : 0,
    middle: middle ? above((width - middle.width) / 2, (width + middle.width) / 2, middle.height, row) : 0,
    right: right ? above(width - right.width, width, right.height, row) : 0,
  };
}

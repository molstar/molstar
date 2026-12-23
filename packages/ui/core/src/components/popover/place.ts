/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

// Where a floating part goes (popover §2): arithmetic alone, one rule for a menu, a flyout, a tip, a popover, a list.

/** A box in the window's px. */
export interface FloatBox {
  readonly left: number;
  readonly top: number;
  readonly right: number;
  readonly bottom: number;
}

export type FloatSide = 'below' | 'above' | 'left' | 'right';
/** Which edges line up with the anchor's: its first (left; top beside it), its middle, its last. */
export type FloatAlign = 'start' | 'center' | 'end';

/** The room kept between a floating part and the window's edges, px (a unit, styles §3). */
export const EdgeRoom = 4;

export interface FloatAsk {
  readonly anchor: FloatBox;
  /** Its size as drawn. */
  readonly width: number;
  readonly height: number;
  /** What it stays in: the window. */
  readonly bounds: FloatBox;
  readonly side: FloatSide;
  readonly align: FloatAlign;
  /** Its distance from the anchor. */
  readonly gap: number;
  /** How far its aligned edge lies past the anchor's, outward. */
  readonly shift: number;
}

export interface FloatPlace {
  readonly x: number;
  readonly y: number;
  readonly side: FloatSide;
  /** What is free on that side, from the gap to the bounds' room: under its size, it lies over the anchor or narrows. */
  readonly room: number;
}

const Opposite = { below: 'above', above: 'below', left: 'right', right: 'left' } as const;

/** What is free on a side of the anchor, past the gap, clear of the bounds' edge. */
export function roomOn(side: FloatSide, a: FloatBox, b: FloatBox, gap: number): number {
  const free =
    side === 'below'
      ? b.bottom - a.bottom
      : side === 'above'
        ? a.top - b.top
        : side === 'right'
          ? b.right - a.right
          : a.left - b.left;
  return free - gap - EdgeRoom;
}

/** The side taken: the one asked where it fits, else the other where it fits, else the roomier (the one asked on a tie). */
export function sideWithRoom(side: FloatSide, size: number, a: FloatBox, b: FloatBox, gap: number): FloatSide {
  const here = roomOn(side, a, b, gap);
  if (size <= here) return side;
  const there = roomOn(Opposite[side], a, b, gap);
  return size <= there || there > here ? Opposite[side] : side;
}

/** `at` moved so that `size` from it stays between the edges, their room clear; too long for both, at the first. */
const within = (at: number, size: number, from: number, to: number) =>
  Math.max(from + EdgeRoom, Math.min(at, to - EdgeRoom - size));

/**
 * Along the anchor's edge: aligned as asked, by the other edge where that leaves the bounds and the other does not, else
 * moved inside.
 */
function along(align: FloatAlign, size: number, a0: number, a1: number, b0: number, b1: number, shift: number): number {
  if (align === 'center') return within(a0 + (a1 - a0 - size) / 2, size, b0, b1);
  const start = a0 - shift;
  const end = a1 + shift - size;
  const fits = (at: number) => at >= b0 + EdgeRoom && at + size <= b1 - EdgeRoom;
  const [asked, other] = align === 'start' ? [start, end] : [end, start];
  return fits(asked) || !fits(other) ? within(asked, size, b0, b1) : other;
}

/** Where a floating part goes by its anchor (popover §2), `side` already settled where the caller keeps one. */
export function placeFloat(ask: FloatAsk, side?: FloatSide): FloatPlace {
  const { anchor: a, bounds: b, width, height, gap } = ask;
  const across = ask.side === 'below' || ask.side === 'above';
  const taken = side ?? sideWithRoom(ask.side, across ? height : width, a, b, gap);
  const room = roomOn(taken, a, b, gap);
  if (across) {
    const y = taken === 'below' ? a.bottom + gap : a.top - gap - height;
    return {
      x: along(ask.align, width, a.left, a.right, b.left, b.right, ask.shift),
      y: within(y, height, b.top, b.bottom),
      side: taken,
      room,
    };
  }
  const x = taken === 'right' ? a.right + gap : a.left - gap - width;
  return {
    x: within(x, width, b.left, b.right),
    y: along(ask.align, height, a.top, a.bottom, b.top, b.bottom, ask.shift),
    side: taken,
    room,
  };
}

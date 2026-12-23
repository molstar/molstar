/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

// Window geometry (shell §2): a rectangle kept inside the area, placing a new window. Split from `layout.ts`, which re-exports it all.

import { MinWindow, type Rect } from './layout-types.js';

// ---------------------------------------------------------------------------------------------------------------------
// Window placement

/**
 * A window's rectangle kept inside the area it floats over (shell §2): at least `MinWindow`, no larger than the area
 * (unless the area is smaller than `MinWindow`), and placed so that all of it is in (its top-left at least, when the
 * area is smaller): its header stays reachable.
 */
export function clampRect(rect: Rect, area: { width: number; height: number }): Rect {
  const width = Math.min(Math.max(MinWindow.width, rect.width), Math.max(MinWindow.width, area.width));
  const height = Math.min(Math.max(MinWindow.height, rect.height), Math.max(MinWindow.height, area.height));
  const x = Math.min(Math.max(0, rect.x), Math.max(0, area.width - width));
  const y = Math.min(Math.max(0, rect.y), Math.max(0, area.height - height));
  return { x: Math.round(x), y: Math.round(y), width: Math.round(width), height: Math.round(height) };
}

/** A corner of the main area (`cornerRect`). */
export type AreaCorner = 'top-left' | 'top-right' | 'bottom-left' | 'bottom-right';

/**
 * A window's rectangle at a corner of the main area, `inset` px in (shell §2, window geometry): what an app asks for
 * a pane it floats beside its content (a plot at the stage's top right), clamped as every window is. Before the area is
 * measured, 1200 × 800 (as `UnmeasuredArea`). Why here: the rectangle is relative to the main area, which only the shell measures.
 */
export function cornerRect(
  area: { width: number; height: number },
  size: { width: number; height: number },
  corner: AreaCorner,
  inset = 0,
): Rect {
  const a = area.width > 0 ? area : { width: 1200, height: 800 };
  const right = corner.endsWith('right');
  const bottom = corner.startsWith('bottom');
  return clampRect(
    {
      x: right ? a.width - size.width - inset : inset,
      y: bottom ? a.height - size.height - inset : inset,
      width: size.width,
      height: size.height,
    },
    a,
  );
}

/** Px a new window is offset from the one before it (the cascade). */
export const CascadeStep = 24;

/** Px a window keeps from the area's edge when it is placed. */
export const WindowMargin = 16;

/**
 * Where a new window opens (shell §2): beside `anchor` (a button's rectangle, relative to the area: to its left, its top
 * level with the anchor's, else below it), else cascaded from the top-left of `within` (its free rectangle; default all
 * of it) past the windows already there, inside it while it has the room; clamped into the area.
 */
export function placeWindow(
  size: { width: number; height: number },
  area: { width: number; height: number },
  existing: readonly Rect[],
  anchor?: Rect,
  within: Rect = { x: 0, y: 0, ...area },
): Rect {
  if (anchor) {
    const left = anchor.x - size.width - WindowMargin / 2;
    const x = left >= 0 ? left : anchor.x;
    const y = left >= 0 ? anchor.y : anchor.y + anchor.height + WindowMargin / 2;
    return clampRect({ x, y, ...size }, area);
  }
  const right = within.x + within.width - size.width;
  const bottom = within.y + within.height - size.height;
  let x = within.x + WindowMargin;
  let y = within.y + WindowMargin;
  for (let i = 0; i < 64 && existing.some((r) => Math.abs(r.x - x) < 4 && Math.abs(r.y - y) < 4); i++) {
    x += CascadeStep;
    y += CascadeStep;
    if (x > right || y > bottom) {
      x = within.x + WindowMargin + ((i + 1) % 4) * 8;
      y = within.y + WindowMargin;
    }
  }
  x = Math.max(within.x, Math.min(x, right));
  y = Math.max(within.y, Math.min(y, bottom));
  return clampRect({ x, y, ...size }, area);
}

/** What the app says of the main area's corners (`ShellOptions.windowCorners`, `freeCorner`). */
export interface FreeCornerOptions {
  /** Px a window keeps from the edges (default `WindowMargin`). */
  readonly inset?: number;
  /** The part of the area the corners are of (its free rectangle); default all of it. */
  readonly within?: Rect;
}

const overlaps = (a: Rect, b: Rect) =>
  a.x < b.x + b.width && b.x < a.x + a.width && a.y < b.y + b.height && b.y < a.y + a.height;

/**
 * A window's rectangle at the first corner of the main area that nothing in `occupied` (a corner by name, or rectangles
 * relative to the area) takes: top right, top left, bottom left, bottom right (shell §2, Window geometry). Undefined
 * when all four are taken. Clamped as every window is; before the area is measured, 1200 × 800.
 */
export function freeCorner(
  area: { width: number; height: number },
  size: { width: number; height: number },
  occupied: readonly (Rect | AreaCorner)[],
  options: FreeCornerOptions = {},
): Rect | undefined {
  const inset = options.inset ?? WindowMargin;
  const a = area.width > 0 ? area : { width: 1200, height: 800 };
  const box = options.within ?? { x: 0, y: 0, ...a };
  for (const corner of ['top-right', 'top-left', 'bottom-left', 'bottom-right'] as const) {
    const x = corner.endsWith('right') ? box.x + box.width - size.width - inset : box.x + inset;
    const y = corner.startsWith('bottom') ? box.y + box.height - size.height - inset : box.y + inset;
    const placed = clampRect({ x, y, ...size }, a);
    if (!occupied.some((o) => (typeof o === 'string' ? o === corner : overlaps(placed, o)))) return placed;
  }
  return undefined;
}

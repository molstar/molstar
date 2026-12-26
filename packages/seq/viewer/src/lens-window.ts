/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

import type { Want } from '@molstar/seq-core/data';

// A lens's arithmetic (_spec/models.md "Lenses"): how many positions its window holds, where it is, and what it asks the
// store for. Pure: no viewer, no DOM.

/** The positions a popover holds by default. */
const AutoPositions = 31;
/** Fewer cells than this in the room there is read as nothing: no lens. */
const MinCells = 12;
/** A popover's padding, and what it keeps from the page's edges, both sides, px. */
export const BesidePx = 16;

export interface LensRoom {
  readonly kind: 'pointer' | 'page';
  readonly positions: number | 'auto';
  /** px a position has, and the px a letter needs. */
  readonly cellPx: number;
  readonly letterPx: number;
  /** The insets either side of the data, px. */
  readonly around: number;
  /** What stands beside the view in its popover (the values' column, its padding and margins), px. */
  readonly beside: number;
}

/**
 * The px a pointer's lens takes over a view `width` px wide: its positions at their cell, at most 80 % of the view,
 * and no wider than it with what stands beside. */
export function lensWidth(o: LensRoom, width: number): number | undefined {
  const n = o.positions === 'auto' ? AutoPositions : o.positions;
  const w = Math.floor(Math.min(n * o.cellPx + o.around, width * 0.8, width - o.beside));
  return w - o.around < Math.min(n, MinCells) * o.cellPx ? undefined : w;
}

/**
 * The positions its window holds in `data` px: those asked for, never so many that no letter fits; at least `steady`
 * (the positions `lens.steadyPx` of the view stand for).
 */
export function lensPositions(o: LensRoom, data: number, steady: number): number {
  const fit = data / o.cellPx;
  const own = o.positions === 'auto' ? (o.kind === 'page' ? fit : Math.min(AutoPositions, fit)) : o.positions;
  return Math.max(Math.min(own, data / o.letterPx), steady);
}

/**
 * The window of `n` units centred on `middle` of an axis of `total`, into `out`: kept on the axis (what it is centred on
 * then leaves the middle); over the origin of an axis that wraps, its end past `total`.
 */
export function lensWindow(
  out: { start: number; end: number },
  total: number,
  middle: number,
  n: number,
  wraps: boolean,
) {
  if (n >= total) {
    out.start = 0;
    out.end = total;
    return;
  }
  const s = middle - n / 2;
  out.start = wraps ? (s + total) % total : Math.min(Math.max(0, s), total - n);
  out.end = out.start + n;
}

/** A layout's wants in view, each three windows wide: the next moves read nothing. No margin, no overview of its own. */
export function lensWants(wants: readonly Want[]): Want[] {
  const out: Want[] = [];
  for (const w of wants) {
    if ((w.priority ?? 'view') !== 'view') continue;
    const n = w.end - w.start;
    out.push({ ...w, start: Math.max(0, w.start - n), end: w.end + n });
  }
  return out;
}

/** Whether what was asked for holds what a layout wants in view: nothing to ask. */
export function holdsWants(asked: readonly Want[], wants: readonly Want[]): boolean {
  for (const w of wants) {
    if ((w.priority ?? 'view') !== 'view') continue;
    let held = false;
    for (let i = 0; i < asked.length && !held; i++) {
      const a = asked[i];
      held =
        a.source === w.source &&
        a.system === w.system &&
        a.layer === w.layer &&
        a.level === w.level &&
        a.side === w.side &&
        a.items === w.items &&
        a.start <= w.start &&
        a.end >= w.end &&
        (a.y === w.y || (!!a.y && !!w.y && a.y.system === w.y.system && a.y.start <= w.y.start && a.y.end >= w.y.end));
    }
    if (!held) return false;
  }
  return true;
}

/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

import type { RangesLay, RowsLay, ViewLayout } from '@molstar/seq-core/render';
import type { ViewModel } from '@molstar/seq-viewer/models';

// A rows band's moves the `rows` and `cursor` behaviors share (_spec/behaviors.md "Behaviors", Rows and Cursor): its
// folds, kept with the row at its top, and its pages. Internal: not in the behaviors' entry.

/** New folds on a band, the row at the band's top kept there (a fold above it moves it up, never off). */
export function setBandFolds(view: ViewModel, l: RowsLay | undefined, track: string, names: readonly string[]): void {
  const at = l?.keyAt(l.top);
  const top = l && at ? l.topOf(at.key, at.offset, names) : undefined;
  view.setBand(track, top === undefined ? { folds: names } : { folds: names, bandTop: top });
}

/** The folds a band shows: the session's, else its layer's `collapsed` as laid out. */
export function bandFolds(view: ViewModel, track: string, l: RowsLay): readonly string[] {
  return view.band(track)?.folds ?? l.folds;
}

/** The scrolled rows a page moves (PageDown, PageUp): the rows the band's window shows less one, at least one. */
export function pageRows(l: RowsLay): number {
  return Math.max(1, Math.floor((l.box.height - l.display.pinned * l.rowScale) / l.rowScale) - 1);
}

/**
 * The band's top (display rows) a page on: the scrolled rows in its window (the pinned band's rows are not scrolled)
 * less one, clamped to the band's ends.
 */
export function pagedTop(l: RowsLay, top: number, dir: 1 | -1): number {
  return Math.max(0, Math.min(l.maxTop(l.rowScale, l.display.count), top + dir * pageRows(l)));
}

/**
 * The band's top that shows display row `i` whole from `top` by the least move (a pinned row is always shown): `top`
 * when it is in view already, clamped to the band's ends.
 */
export function revealedTop(l: RowsLay, top: number, i: number): number {
  const P = l.display.pinned;
  if (i < P) return top;
  const area = Math.max(0, l.box.height - P * l.rowScale) / l.rowScale;
  const r = i - P;
  let next = top;
  if (r < top) next = r;
  else if (r + 1 > top + area) next = r + 1 - area;
  return Math.max(0, Math.min(next, l.maxTop(l.rowScale, l.display.count)));
}

/**
 * The lanes band a key names, by its layer's key or its track's address (a hit on the lanes rail names the track), with
 * its last layout and its track.
 */
export function lanesBand(
  layout: ViewLayout | undefined,
  key: string,
): { readonly lay: RangesLay; readonly track: string } | undefined {
  for (const s of layout?.sections ?? [])
    for (const band of s.lays)
      for (const l of band ?? []) {
        if (l.type.name !== 'ranges') continue;
        const track = l.key.slice(0, l.key.lastIndexOf('/'));
        if (l.key === key || track === key) return { lay: l.lay as RangesLay, track };
      }
  return undefined;
}

/** The lanes a page moves (Page Up, Page Down): the lanes the band shows less one, at least one. */
export function pageLanes(l: RangesLay): number {
  return Math.max(1, Math.floor(l.room) - 1);
}

/** The lanes band's top (lanes) moved by `by` lanes, within its lanes. */
export function lanesTop(l: RangesLay, top: number, by: number): number {
  return Math.max(0, Math.min(l.scrollMax, top + by));
}

/**
 * The item at a lanes band's top and the fraction into its lane (the history keeps the band by it, `BandRows`): the
 * first item of the lane at `top` in the band's last layout; undefined when the band does not scroll or its top lane
 * holds no item in view.
 */
export function lanesKeyAt(l: RangesLay, top: number): { readonly key: string; readonly offset: number } | undefined {
  if (!l.scrolls) return undefined;
  const t = Math.max(0, Math.min(l.scrollMax, top));
  const lane = Math.floor(t);
  for (let i = 0; i < l.items; i++) if (l.lanes[i] === lane) return { key: l.ids[i], offset: t - lane };
  return undefined;
}

/**
 * The band's top (lanes) that puts the item `key` at its top, `offset` of a lane past it, clamped to the lanes; the
 * lane is the one the layer holds the item in (its sticky lanes, in view or not). Undefined when the layer holds no
 * lane for the item (it left the data or the view).
 */
export function lanesTopOf(l: RangesLay, key: string, offset: number): number | undefined {
  const lane = l.sticky.laneOf(key);
  if (lane === undefined || !l.scrolls) return undefined;
  return Math.max(0, Math.min(l.scrollMax, lane + offset));
}

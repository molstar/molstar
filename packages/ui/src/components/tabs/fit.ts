/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

/** A strip's room within which a line of tabs still fits (px): a rounding never flips it at the edge. */
const Slop = 0.5;

/**
 * Which tabs of a strip go behind its "More tabs" button (tabs §1, Overflow): `widths` the shown tabs' widths in their
 * order (a hidden tab is not among them: it takes no place), `room` the strip's width, `selected` the index of the
 * selected tab (-1: none), `more` the button's width. All fit: none goes. Else the button takes its room, the selected
 * tab keeps its own, and the others stay in their order while they fit; the first that does not, and every one after
 * it, go (the strip stays a run of the tabs from the first, the selected one after it). Returns, per tab, whether it
 * goes. Pure: fed widths, so it is tested where nothing is laid out.
 */
export function overflowTabs(widths: readonly number[], room: number, selected: number, more: number): boolean[] {
  let line = 0;
  for (const w of widths) line += w;
  const out = widths.map(() => false);
  if (line <= room + Slop) return out;
  let left = room - more - (selected >= 0 ? (widths[selected] ?? 0) : 0);
  let cut = false;
  for (let i = 0; i < widths.length; i++) {
    if (i === selected) continue;
    if (!cut && widths[i] <= left + Slop) left -= widths[i];
    else cut = true;
    out[i] = cut;
  }
  return out;
}

/** Whether a line of tabs fits a strip's width (`select` overflow: below it the strip is one select). */
export function tabsFit(widths: readonly number[], room: number): boolean {
  let line = 0;
  for (const w of widths) line += w;
  return line <= room + Slop;
}

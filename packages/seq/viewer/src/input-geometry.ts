/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

// The input's geometry (_spec/behaviors.md "Input"): where a point is against a section's box, its scrolling bands and
// rails, and the arc a cyclic axis's pieces cover; plain functions the input calls, apart from its gestures.

import {
  floorExtent,
  type Placement,
  panOnly,
  type Rail,
  RowsRail,
  railUnitAt,
  type SectionLayout,
} from '@molstar/seq-core/render';
import { type Axis } from '@molstar/seq-core/view';
import { axisTotal, offsetOf } from '@molstar/seq-viewer/models';
import type { SeqViewer } from './viewer.js';

/** How far a point is past a box's top (negative) or bottom (positive), px; 0 within it. */
export function pastEdge(p: Placement, y: number): number {
  const b = p.box;
  return y < b.y ? y - b.y : y > b.y + b.height ? y - (b.y + b.height) : 0;
}

/**
 * The arc of a cyclic axis that pieces cover (positions `[start, end, …]`): from the end of the widest gap between them
 * round to its start (past the total over the origin); undefined when a piece is not shown.
 */
export function coveringArc(axis: Axis, ranges: ArrayLike<number>): { start: number; end: number } | undefined {
  const t = axisTotal(axis);
  if (!t) return undefined;
  const spans: [number, number][] = [];
  for (let i = 0; i + 1 < ranges.length; i += 2) {
    const a = offsetOf(axis, ranges[i]);
    const b = offsetOf(axis, ranges[i + 1]);
    if (a === undefined || b === undefined) return undefined;
    spans.push([Math.min(a, b), Math.max(a, b)]);
  }
  spans.sort((x, y) => x[0] - y[0]);
  let gap = -1;
  let at = 0;
  for (let k = 0; k < spans.length; k++) {
    const next = k + 1 < spans.length ? spans[k + 1][0] : spans[0][0] + t;
    const g = next - spans[k][1];
    if (g > gap) [gap, at] = [g, k];
  }
  const start = at + 1 < spans.length ? spans[at + 1][0] : spans[0][0];
  const end = spans[at][1];
  return { start, end: end > start ? end : end + t };
}

/** Whether a point is over a band of a section that scrolls on its own (a lanes or a rows band with its rail). */
export function overBand(s: SectionLayout, x: number, y: number): boolean {
  return overRails(s.lanesRails, x, y) || overRails(s.rowsRails, x, y);
}

/** Whether a point is beside one of upright rails along it, left of its right side (its band's rows). */
export function overRails(list: readonly Rail[] | undefined, x: number, y: number): boolean {
  if (list)
    for (let i = 0; i < list.length; i++) {
      const r = list[i];
      if (y >= r.x - r.inset && y < r.x + r.width + r.inset && x < r.bottom) return true;
    }
  return false;
}

/** An upright rail's navigator: a rows band's, or a pan-only one (a lanes band's, a section's): the one gesture. */
export function upright(n: string | undefined): boolean {
  return n === RowsRail || panOnly(n);
}

/** A rail's window as drawn, in display units, when the floor drew it wider than the truth (else undefined). */
export function railDrawn(rail: Rail, viewer: SeqViewer): readonly [number, number] | undefined {
  const k = rail.width / Math.max(1e-9, rail.total);
  const a = rail.x + rail.start * k;
  const b = rail.x + Math.min(rail.end, rail.total) * k;
  const out = RailEnds;
  out[0] = a;
  out[1] = b;
  out[2] = rail.x;
  out[3] = rail.x + rail.width;
  floorExtent(out, 0, viewer.context.renderConfig.navigator.window);
  if (out[1] - out[0] <= b - a + 1e-9) return undefined;
  return [railUnitAt(rail, out[0]), railUnitAt(rail, out[1])];
}

const RailEnds = new Float64Array(4);

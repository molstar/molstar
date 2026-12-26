/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

import { BlockPlacement, type Placement } from '@molstar/seq-core/render';
import { type Location, rangesLocation } from '@molstar/seq-core/query';
import { type Axis, blockSpan } from '@molstar/seq-core/view';
import { coveringArc } from './input-geometry.js';
import { type Hit, nearestOffsetOf, cellOffset, offsetOf } from '@molstar/seq-viewer/models';
import type { SeqViewer } from './viewer.js';
import type { FrameProbe } from './input-probe.js';

// What a double-click focuses: a hit's hull, its extent or its cell in the section's offsets, or a block.

/**
 * What to focus for a hit: the element's hull on the section (its extent carried along the layer's path: a domain on
 * the gene it is coded by spans its exons), else its extent where it is on the section's system, else the position's
 * cell, in the section's offsets (the cells' offsets, so a reversed axis keeps the whole hull).
 */
export function focusOf(viewer: SeqViewer, section: string, hit: Hit): { start: number; end: number } | undefined {
  const s = viewer.view.resolved.value?.sections.find((x) => x.address === section);
  if (!s) return undefined;
  // a section of blocks on several systems (its axis its own units): the block's axis, from the block's offset
  const block = hit.block !== undefined && s.axis.system !== hit.system ? s.blocks?.[hit.block] : undefined;
  const at = block ? (block.offset ?? 0) : 0;
  const r = focusOn(viewer, block ? block.axis : s.axis, hit, !block && viewer.view.arcs(section));
  return r && at ? { start: r.start + at, end: r.end + at } : r;
}

/**
 * The units of the block under a point of a row of blocks (its strip, or a run's block), `whole` when the window
 * shows it already (then a fit of the whole); undefined elsewhere.
 */
export function blockFit(
  viewer: SeqViewer,
  probe: FrameProbe,
  section: string,
  p: Placement | undefined,
  x: number,
  y: number,
): { start: number; end: number } | 'whole' | undefined {
  const s = viewer.view.resolved.value?.sections.find((v) => v.address === section);
  if (!s?.blocks || !(p instanceof BlockPlacement) || p.stacked) return undefined;
  const pt = probe.placed(p, x, y);
  if (!pt) return undefined;
  const b = pt.strip >= 0 ? p.strips.block[pt.strip] : p.row.blockAt(x);
  const block = b >= 0 ? s.blocks[b] : undefined;
  if (!block || block.offset === undefined) return undefined;
  const start = block.offset;
  const end = start + blockSpan(block);
  const r = p.row;
  // already this block (within a unit either side): the whole, as a fit
  if (Math.abs(r.u0 - start) <= 1 && Math.abs(r.u1 - end) <= 1) return 'whole';
  return { start, end };
}

/** What a focused hit names: the element's whole extent, else its position (the view's last jump says it). */
export function locationOf(viewer: SeqViewer, hit: Hit): Location | undefined {
  const extent = (hit.element && viewer.selection.extentOfHit(hit)) || hit.extent;
  if (extent) return extent;
  const p = hit.position;
  return p === undefined ? undefined : rangesLocation(hit.system, [Math.floor(p), Math.floor(p) + 1]);
}

function focusOn(viewer: SeqViewer, axis: Axis, hit: Hit, arc: boolean): { start: number; end: number } | undefined {
  // an item's whole extent (a layer's hit is the piece hit: one row of an item over a cyclic origin)
  const extent = (hit.element && viewer.selection.extentOfHit(hit)) || hit.extent;
  const part = extent?.parts.find((p) => p.system === hit.system);
  // round a ring: the arc its pieces cover, the circle less the widest gap between them (over the origin)
  if ((arc || axis.cyclic) && part && part.ranges.length >= 4) {
    const r = coveringArc(axis, part.ranges);
    if (r) return r;
  }
  // the edges' offsets, in display order whatever the axis's direction
  if (hit.hull && hit.hull[1] > hit.hull[0]) {
    const a = nearestOffsetOf(axis, hit.hull[0]);
    const b = nearestOffsetOf(axis, hit.hull[1]);
    if (a !== undefined && b !== undefined && a !== b) return { start: Math.min(a, b), end: Math.max(a, b) };
  }
  if (part && part.ranges.length >= 2) {
    const a = offsetOf(axis, part.ranges[0]);
    const b = offsetOf(axis, part.ranges[part.ranges.length - 1]);
    return a !== undefined && b !== undefined ? { start: Math.min(a, b), end: Math.max(a, b) } : undefined;
  }
  if (hit.position === undefined) return undefined;
  const start = cellOffset(axis, Math.floor(hit.position));
  return start === undefined ? undefined : { start, end: start + 1 };
}
